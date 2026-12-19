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
    mutable scalarField y_, rates_;
    mutable List<cellGate> gates_;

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
    bool hasGates() const override { return model_.isBatched(); }

    void initialiseCell(label i, scalar* y, unsigned) const override
    {
        const auto view = model_.cellStorage(0);
        for (label j=0; j<view.width; ++j) y[j] = view.value(i, j);
    }

    void publishCell(const scalar* y, cellSignals& stage) const override
    {
        publish([&](label j) { return y[j]; }, stage);
    }

    void publishBatch(const cellBatch& batch) const override
    {
        const auto view = model_.cellStorage(0);
        for (label k=0; k<batch.count; ++k)
        {
            const label i = batch.point(k);
            publish([&](label j) { return view.value(i, j); }, batch.signals[k]);
        }
    }

    void prepare(label i, scalar volts, cellOdeInputs& input) const
    {
        const auto& u = model_.familyInfo();
        input.prescribedVoltage = !model_.solveVmWithinODESolver();
        input.useProtocol = !input.prescribedVoltage;
        if (input.prescribedVoltage)
        {
            model_.nativeState(i, u.voltageStateI) = u.prescribedVm(volts);
        }
    }

    void cellRates
    (
        label i, scalar t, const scalar* y, scalar* rates,
        const cellOdeInputs& input, cellSignals&, unsigned, cellGate* gates
    ) const override
    {
        const auto& u = model_.familyInfo();
        scalar nativeTime = t/u.timeDivisor;
        if (!input.prescribedVoltage && !input.useProtocol)
        {
            nativeTime = stimulusIO::localPulseTime
            (
                model_.stimulusProtocol(), input.stimulated
            );
        }
        model_.trialRates(i, nativeTime, y, rates, gates);
        if (u.timeDivisor != 1)
        {
            for (label j=0; j<u.nStates; ++j)
            {
                rates[j] /= u.timeDivisor;
                if (gates) gates[j].tau *= u.timeDivisor;
            }
        }
        if (input.prescribedVoltage)
        {
            rates[u.voltageStateI] = input.voltageRate/u.spanMv;
            if (gates) gates[u.voltageStateI] = {};
        }
    }

    void batchRates(const cellBatch& batch) const override
    {
        const auto view = model_.cellStorage(0);
        scalarField& y = y_;
        scalarField& rates = rates_;
        List<cellGate>& gates = gates_;
        y.setSize(view.width);
        rates.setSize(view.width);
        gates.setSize(batch.gates ? view.width : 0);
        for (label k=0; k<batch.count; ++k)
        {
            const label i = batch.point(k);
            forAll(y, j) y[j] = view.value(i, j);
            cellRates
            (
                i, batch.time, y.cdata(), rates.data(), batch.inputs[k],
                batch.signals[k], batch.exchanges, batch.gates ? gates.data() : nullptr
            );
            forAll(y, j)
            {
                view.rates[view.offset(i,j)] = rates[j];
                if (batch.gates) batch.gates[j*batch.count+k] = gates[j];
            }
        }
    }
};

}
#endif
