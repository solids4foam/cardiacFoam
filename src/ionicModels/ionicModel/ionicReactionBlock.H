/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.

    cardiacFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    cardiacFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with cardiacFoam.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#ifndef ionicReactionBlock_H
#define ionicReactionBlock_H

#include "cellOdeModel.H"
#include "ionicModelFamilyInfo.H"
#include "ionicVariableCompatibility.H"
#include "stimulusIO.H"

namespace Foam
{

// Full-state adapter for configured families. Trial time is in ms and
// signals use mV and mM, independently of native state normalization.
template<class Model>
class ionicReactionBlock : public cellOdeModel
{
protected:

    Model& model_;

private:

    label calcium() const
    {
        return model_.familyInfo().calciumStateI;
    }

    template<class Read>
    void publish(Read read, cellSignals& stage) const
    {
        const auto& u = model_.familyInfo();
        stage[CouplingSignal::VM] = read(u.voltageStateI)*u.spanMv - u.offsetMv;
        if (calcium() >= 0) stage[CouplingSignal::CAI] = read(calcium());
    }

public:
    explicit ionicReactionBlock(Model& model) : model_(model) {}

    label cellSize(unsigned) const override { return model_.familyInfo().nStates; }
    // A model takes a signal of another model only where its own
    // equations have the switch for it.
    couplingSignalSet requiredSignals(unsigned) const override { return 0; }
    unsigned stateSignals() const override
    {
        return couplingSignalBit(CouplingSignal::VM)
             | (calcium() >= 0 ? couplingSignalBit(CouplingSignal::CAI) : 0u);
    }
    void publishCell(const scalar* y, cellSignals& stage) const override
    {
        publish([&](label j) { return y[j]; }, stage);
    }
    void publishBatch(const cellBatch& batch) const override
    {
        const cellStateView& view = *batch.view;
        for (label k=0; k<batch.count; ++k)
        {
            publish
            (
                [&](label j) { return view.value(batch.first+k, j); },
                batch.signals[k]
            );
        }
    }

    //- How the cell takes its voltage and stimulus
    void flags(cellOdeInputs& input) const
    {
        input.prescribedVoltage = !model_.solveVmWithinODESolver();
        input.useProtocol = !input.prescribedVoltage;
    }

    void prepare(label i, scalar volts, cellOdeInputs& input) const
    {
        flags(input);
        if (input.prescribedVoltage)
        {
            const auto& u = model_.familyInfo();
            model_.nativeState(i, u.voltageStateI) = u.prescribedVm(volts);
        }
    }

    void cellRates
    (
        label i, scalar t, const scalar* y, scalar* rates,
        const cellOdeInputs& input, cellSignals&, unsigned
    ) const override
    {
        const auto& u = model_.familyInfo();
        const scalar nativeTime =
            Model::trialTime(model_.stimulusProtocol(), input, t/u.timeDivisor, t);
        model_.trialRates(i, nativeTime, y, rates);
        if (u.timeDivisor != 1)
        {
            for (label j=0; j<u.nStates; ++j)
            {
                rates[j] /= u.timeDivisor;
            }
        }
        if (input.prescribedVoltage)
        {
            rates[u.voltageStateI] = input.voltageRate/u.spanMv;
        }
    }
};

// A batched model integrates its block on fixed steps itself, with the
// update and time arithmetic of its own step (batchedIonicModel).
template<class Model>
class batchedIonicReactionBlock final : public ionicReactionBlock<Model>
{
    using ionicReactionBlock<Model>::model_;

public:
    using ionicReactionBlock<Model>::ionicReactionBlock;

    void publishBatch(const cellBatch& batch) const override
    {
        model_.reactionVoltage(batch);
        ionicReactionBlock<Model>::publishBatch(batch);
    }
    //- Evaluated with the update: the block provides state signals only
    void batchRates(const cellBatch&) const override
    {}
    void advanceBatch
    (
        const cellBatch& batch, scalar, cellOdeMethods::method
    ) const override
    {
        model_.reactionAdvance(batch);
    }
    bool supportsDevice(cellOdeMethods::method m, unsigned exchanges) const override
    {
        return model_.supportsReactionDevice(m, exchanges);
    }
    void publishDevice(const cellDeviceBatch& batch) const override
    {
        model_.reactionPublishDevice(batch);
    }
    void advanceDevice
    (
        const cellDeviceBatch& batch, scalar, cellOdeMethods::method
    ) const override
    {
        model_.reactionAdvanceDevice(batch);
    }
    //- RL2 evaluates the model at the midpoint, where the signals of the
    //  other models are not available
    bool supports(cellOdeMethods::method m, unsigned exchanges) const override
    {
        return m != cellOdeMethods::rushLarsen2 || !this->requiredSignals(exchanges);
    }
};

}
#endif
