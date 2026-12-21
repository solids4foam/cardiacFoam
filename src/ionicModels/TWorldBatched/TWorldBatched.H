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

Class
    Foam::TWorldBatched

Description
    Batched / GPU-portable wrapper for the TWorld 2025 ionic model.

Author
    Simao Nieto de Castro, UCD.

SourceFiles
    TWorldBatched.C
\*---------------------------------------------------------------------------*/

#ifndef TWorldBatched_H
#define TWorldBatched_H

#include "TWorldCell.H"
#include "configuredBatchedIonicModel.H"
#include "TWorld_2025Batch.H"
#include "StimulusProtocolPOD.H"
#include "OFstream.H"
#include "volFields.H"
#include "TWorld_2025Names.H"
#include "overrideTypeName.H"

#ifdef HAS_CUDA
#include "batchedIonicCoreCUDA.H"
#endif

namespace Foam
{

class TWorldBatched final
:
    public TWorldCell,
    public configuredBatchedIonicModel
{
    scalarField& ionicConstants(label i) const override { return constants(i); }
    const StimulusProtocol& cellPulse() const override { return stimulusProtocol(); }

    template<class Model, class FieldBuffer>
    friend class BatchedKernelModelPolicy;

    TWorldBatched(const TWorldBatched&) = delete;
    void operator=(const TWorldBatched&) = delete;

protected:

    virtual scalar ionicCurrentFromEvaluation
    (
        const scalarUList& algebraicValues
    ) const final
    {
        return algebraicValues[Iion_cm];
    }

    virtual scalarField initialStatesForTissue(const label tissueFlag) const
        override final;

    virtual void evaluateState
    (
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& algebraicValues
    ) const override final;

    virtual void evaluateState
    (
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& algebraicValues
    ) const override final;

    virtual void evaluateHotPathState
    (
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues
    ) const override final;

    //- With troponin feedback the binding rate is the tension model's
    virtual void evaluateHotPathStateWithSignals
    (
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues,
        const cellSignals& lane,
        const unsigned exchanges
    ) const override final;

public:
    //- Evaluated with the update: the block provides state signals only
    void batchRates(const cellBatch&) const override;
    void advanceBatch(const cellBatch&, scalar, cellOdeMethods::method) const override;
    bool supports(cellOdeMethods::method, unsigned) const override;
    void publishBatch(const cellBatch&) const override;
    bool supportsDevice(cellOdeMethods::method m, unsigned exchanges) const override
    {
        return supportsReactionDevice(m, exchanges);
    }
    void publishDevice(const cellDeviceBatch& batch) const override
    {
        reactionPublishDevice(batch);
    }
    void advanceDevice
    (
        const cellDeviceBatch& batch, scalar, cellOdeMethods::method
    ) const override
    {
        reactionAdvanceDevice(batch);
    }
    void prepareReaction(label, scalar, cellOdeInputs&) override;
    scalar reactionCurrent(label, scalar, const cellSignals&, unsigned) override;
    cellStateView cellStorage(unsigned exchanges) override
    {
        cellStateView view;
        view.width = NUM_STATES;
        view.points = nCells();
        view.stateStride = view.points;
        view.changed = [this]() { markIODirty(); };
        view.states = statesSoAData();
        view.rates = ratesSoAData();
        view.active.setSize(cellSize(exchanges));
        forAll(view.active, j) view.active[j] = j;
        return view;
    }
    const cellOdeModel* cellOde() const override { return this; }

    OverrideTypeName("TWorldcompactBatched");

    virtual List<word> supportedTissueTypes() const override final;
    virtual List<word> supportedSexTypes() const override final;
    virtual List<word> supportedDimensions() const override final
    {
        return {};
    }

    TWorldBatched
    (
        const dictionary& dict,
        const label nIntegrationPoints,
        const scalar initialDeltaT,
        const Switch solveVmWithinODESolver = false
    );

    virtual ~TWorldBatched();

    virtual void solveOnHost
    (
        const scalar stepStartTime,
        const scalar deltaT,
        const scalarField& Vm,
        scalarField& Im
    ) override;

    virtual void reactionAdvance(const cellBatch&) const override;

    virtual scalar endReaction
    (
        label i,
        const cellOdeInputs& input,
        const cellSignals& stage,
        unsigned exchanges
    ) override;

    virtual void derivatives
    (
        const scalar t,
        const scalarField& y,
        scalarField& dydt
    ) const override final;
};


} // End namespace Foam

#endif

// ************************************************************************* //
