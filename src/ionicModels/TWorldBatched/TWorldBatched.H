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

class TWorldBatched
:
    public TWorldCell,
    public configuredBatchedIonicModel
{
    scalar ionicInitial(label i, label j) const override { return state(i, j); }
    scalarField& ionicConstants(label i) const override { return constants(i); }
    const StimulusProtocol& cellPulse() const override { return stimulusProtocol(); }

    template<class Model>
    friend class BatchedKernelModelHooksView;

    TWorldBatched(const TWorldBatched&) = delete;
    void operator=(const TWorldBatched&) = delete;

protected:

    mutable StimulusProtocolPOD stimulusPOD_;
    mutable scalarField bindingRates_;

#ifdef HAS_CUDA
    // Keep the separate path as the default until workload-specific validation.
    bool useRushLarsenFusion_;
    bool profileCudaPhases_;
#endif

    virtual scalar ionicCurrentFromEvaluation
    (
        const scalarUList& algebraicValues
    ) const final
    {
        return algebraicValues[Iion_cm];
    }

    virtual scalar ionicCurrentFromHotPathSupport
    (
        const scalarUList& supportValues
    ) const override final;

    virtual scalarField constantsForTissue(const label tissueFlag) const
        override final;

    virtual scalarField initialStatesForTissue(const label tissueFlag) const
        override final;

    virtual bool usesCompactSupport() const override final
    {
        return true;
    }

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
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues
    ) const override final;

    virtual void evaluateHotPathState
    (
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues
    ) const override final;

    virtual bool rushLarsenParametersFromHotPathSupport
    (
        const label stateI,
        const scalarUList& stateValues,
        const scalarUList& rateValues,
        const scalarUList& supportValues,
        scalar& steadyState,
        scalar& tau
    ) const override final;

    virtual bool selfDerivativeFromHotPathSupport
    (
        const label stateI,
        const scalarUList& supportValues,
        scalar& selfDerivative
    ) const override final;

    virtual bool coupledPairSupport
    (
        const label pairI,
        label& stateA,
        label& stateB,
        label& slotAA,
        label& slotAB,
        label& slotBA,
        label& slotBB
    ) const override final;

    virtual bool rushLarsenParametersFromHotPathSupport
    (
        const label cellI,
        const label stateI,
        const scalarUList& stateValues,
        const scalarUList& rateValues,
        const scalarUList& supportValues,
        scalar& steadyState,
        scalar& tau
    ) const override final;

    //- Slots of the coupled ionic block: every ionic state, and T-World's
    //  own troponin when the tension model gives no binding rate
    labelList sharedSlots(unsigned exchanges) const
    {
        labelList slots(cellSize(exchanges));
        forAll(slots, j) slots[j] = j;
        if (!requiredSignals(exchanges)) slots.last() = contraction_Ca_TRPN;
        return slots;
    }

#ifdef HAS_CUDA
    virtual sharedDeviceKernels sharedDevice() const override;
#endif

public:
    void batchRates(const cellBatch&) const override;
    void publishBatch(const cellBatch&) const override;
    void prepareReaction(label, scalar, cellOdeInputs&) override;
    scalar reactionCurrent(label, scalar, const cellSignals&, unsigned) override;
    bool advancesOwnCells() const override { return true; }
    void advanceBatch(const cellBatch& batch, scalar dt, bool rl) const override
    {
        advanceBatchCells(batch, dt, rl, sharedSlots(batch.exchanges));
    }
    void beginDevice(const cellDeviceBatch& batch) const override
    {
        beginSharedDevice(batch);
    }
    void publishDevice(const cellDeviceBatch& batch) const override
    {
        publishSharedDevice(batch);
    }
    void ratesDevice(const cellDeviceBatch& batch) const override
    {
        ratesSharedDevice
        (
            batch,
            requiredSignals(batch.exchanges)
          ? batch.signal(CouplingSignal::TROPONIN_BINDING_RATE) : nullptr
        );
    }
    void advanceDevice(const cellDeviceBatch& batch, scalar dt, bool rl) const override
    {
        advanceSharedDevice(batch, dt, rl, sharedSlots(batch.exchanges));
    }
    void endDevice(const cellDeviceBatch& batch) const override
    {
        endSharedDevice(batch);
    }
    cellStateView cellStorage(unsigned exchanges) override
    {
        cellStateView view;
        view.width = NUM_STATES;
        view.points = nCells();
        view.stateStride = view.points;
        view.changed = [this]() { markIODirty(); hostStatesModified(); };
#ifdef HAS_CUDA
        view.fetch = [this]() { synchronizeCudaStatesAndSupport(); };
#endif
        view.states = statesSoAData();
        view.rates = ratesSoAData();
        view.active = sharedSlots(exchanges);
        return view;
    }
    const cellOdeModel* cellOde() const override { return this; }

    OverrideTypeName("TWorldBatched");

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

    virtual void solveODE
    (
        const scalar stepStartTime,
        const scalar deltaT,
        const scalarField& Vm,
        scalarField& Im
    ) override;

    virtual void prepareIOAccess
    (
        const wordList& requestedNames,
        const bool needsAlgebraics
    ) const override final;

    virtual void derivatives
    (
        const scalar t,
        const scalarField& y,
        scalarField& dydt
    ) const override final;
};


class TWorldcompactBatched final
:
    public TWorldBatched
{
    TWorldcompactBatched(const TWorldcompactBatched&) = delete;
    void operator=(const TWorldcompactBatched&) = delete;

public:

    OverrideTypeName("TWorldcompactBatched");

    TWorldcompactBatched
    (
        const dictionary& dict,
        const label nIntegrationPoints,
        const scalar initialDeltaT,
        const Switch solveVmWithinODESolver = false
    );

    virtual ~TWorldcompactBatched() = default;

    virtual void solveODE
    (
        const scalar stepStartTime,
        const scalar deltaT,
        const scalarField& Vm,
        scalarField& Im
    ) override;

protected:

#ifdef HAS_CUDA
    void solveOnDevice
    (
        const scalar stepStartTime,
        const scalar deltaT,
        const scalarField& Vm,
        scalarField& Im
    );
#endif
};

} // End namespace Foam

#endif

// ************************************************************************* //
