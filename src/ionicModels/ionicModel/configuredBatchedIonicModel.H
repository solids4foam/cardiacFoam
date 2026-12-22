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
    Foam::configuredBatchedIonicModel

Description
    Shared metadata/configuration layer for batched GPU-oriented ionic models.
    It keeps the per-model class focused on model math by centralizing
    constants storage, metadata hooks, and affine Vm-state mapping.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef configuredBatchedIonicModel_H
#define configuredBatchedIonicModel_H

#include "batchedIonicModel.H"
#include "ionicModelFamilyInfo.H"
#include "ionicReactionBlock.H"
#include "ionicConstantOverrides.H"
#include "ionicHeterogeneityOrchestrator.H"
#include "error.H"
#ifdef HAS_CUDA
#include "batchedIonicCoreCUDA.H"
#endif

namespace Foam
{

class configuredBatchedIonicModel
:
    public batchedIonicModel
{
    friend class ionicSignalBlock<configuredBatchedIonicModel>;
    friend class batchedIonicReactionBlock<configuredBatchedIonicModel>;
    batchedIonicReactionBlock<configuredBatchedIonicModel> reaction_{*this};

    const ionicModelFamilyInfo& familyInfo() const { return metadata_; }

    template<class Model, class FieldBuffer>
    friend class BatchedKernelModelPolicy;

protected:

    mutable scalarField CONSTANTS_;
    mutable PtrList<scalarField> HETEROGENEOUS_CONSTANTS_;
    mutable PtrList<scalarField> HETEROGENEOUS_INITIAL_STATES_;
    ionicModelFamilyInfo metadata_;

    //- Per state: its gate entry (none for other states), the support slot
    //  of its self-derivative (fast states and coupled-pair members) or -1
    List<batchedRushLarsenEntry> gateOfState_;
    labelList selfDerivativeSlot_;

    //- Stimulus protocol of the current step, for the device kernels. The
    //  host hot path does not read it: evaluateHotPathKernel builds it per
    //  call, because a rates evaluation can precede the step setup.
    mutable StimulusProtocolPOD stimulusPOD_;

#ifdef HAS_CUDA
    mutable scalarField flattenedCellConstants_;
    std::uint64_t cellConstantsRevision_ = 0;
    mutable bool cellConstantsNeedFlattening_ = true;

    BatchedFastStateMap deviceMidpointStates_;
    bool deviceFusedEuler_ = false;
    bool deviceFusedRushLarsen_ = false;
    //- Profiling scopes around the phases of a device step
    bool profileCudaPhases_ = false;

    //- Interval of a device step, alone or mounted
    struct deviceInterval
    {
        label N = 0;
        label nSub = 1;
        label vmStateI = 0;
        scalar tStart = 0;
        scalar dtModel = 0;
        scalar dtSubstep = 0;
        bool solveVm = false;
        bool useVmExtrapolant = false;
        bool reuseVoltageSupport = false;
        bool euler = false;
        batchedDeviceArgs args;
        batchedDeviceKernel ratesKernel = batchedDeviceKernel::rates;
    };
    mutable deviceInterval interval_;
    //- A mounted interval with points on this rank is open
    bool deviceActive_ = false;

    //- Set up the interval on the device: false without points
    bool beginDeviceInterval
    (
        scalar stepStartTime, scalar deltaT, const scalarField* Vm
    );
    //- Voltage of the points at model time t, from the extrapolant
    void deviceVoltage(scalar t) const;
    //- Update of substep sub, the voltage of its start already applied
    void deviceSubstep(label sub) const;
    //- Current at the end of the interval
    void endDeviceInterval(scalarField& Im) const;
#endif

    configuredBatchedIonicModel
    (
        const dictionary& dict,
        const label nIntegrationPoints,
        const scalar initialDeltaT,
        const Switch solveVmWithinODESolver,
        const label nStates,
        const label nAlgebraics,
        const ionicModelFamilyInfo& metadata
    )
    :
        batchedIonicModel
        (
            dict,
            nIntegrationPoints,
            initialDeltaT,
            solveVmWithinODESolver,
            nStates,
            nAlgebraics
        ),
        CONSTANTS_(metadata.nConstants, 0.0),
        HETEROGENEOUS_CONSTANTS_(),
        HETEROGENEOUS_INITIAL_STATES_(),
        metadata_(metadata)
    {
        describeStateUpdates();
    }

    //- Per-state tables of the host and device updates from the description
    void describeStateUpdates();

    //- Whether the model's inputs to the voltage-only gate support stay
    //  fixed over a step with fixed voltage
    virtual bool voltageGateSupportReusable() const
    {
        return true;
    }

    virtual scalar ionicCurrentFromHotPathSupport
    (
        const scalarUList& supportValues
    ) const override
    {
        return metadata_.IionScale*supportValues[metadata_.IionSlot];
    }

    virtual bool rushLarsenParametersFromHotPathSupport
    (
        const label stateI,
        const scalarUList&,
        const scalarUList&,
        const scalarUList& supportValues,
        scalar& steadyState,
        scalar& tau
    ) const override
    {
        if (stateI < 0 || stateI >= gateOfState_.size()) return false;

        return resolveSupportRushLarsenEntry
        (
            gateOfState_[stateI], CONSTANTS_, supportValues,
            steadyState, tau
        );
    }

    __attribute__((always_inline))
    virtual bool rushLarsenParametersFromHotPathSupport
    (
        const label,
        const label stateI,
        const scalarUList& stateValues,
        const scalarUList& rateValues,
        const scalarUList& supportValues,
        scalar& steadyState,
        scalar& tau
    ) const override
    {
        return configuredBatchedIonicModel::rushLarsenParametersFromHotPathSupport
        (
            stateI, stateValues, rateValues, supportValues, steadyState, tau
        );
    }

    virtual bool selfDerivativeFromHotPathSupport
    (
        const label stateI,
        const scalarUList& supportValues,
        scalar& selfDerivative
    ) const override
    {
        if (stateI < 0 || stateI >= selfDerivativeSlot_.size()) return false;
        const label slot = selfDerivativeSlot_[stateI];
        if (slot < 0) return false;
        selfDerivative = supportValues[slot];
        return true;
    }

    virtual bool coupledPairSupport
    (
        const label pairI,
        label& stateA,
        label& stateB,
        label& slotAA,
        label& slotAB,
        label& slotBA,
        label& slotBB
    ) const override
    {
        if (pairI < 0 || pairI >= metadata_.nCoupledPairs) return false;
        const ionicCoupledPair& p = metadata_.coupledPairs[pairI];
        stateA = p.a;
        stateB = p.b;
        slotAA = p.slotAA;
        slotAB = p.slotAB;
        slotBA = p.slotBA;
        slotBB = p.slotBB;
        return true;
    }

#ifdef HAS_CUDA
    virtual void solveOnDevice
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
    ) const override;
#endif

    //- Constants, initial rates and initial states of the model for a
    //  tissue
    virtual void initConsts
    (
        double* constants,
        double* rates,
        double* states,
        const label tissueFlag
    ) const
    {
        metadata_.initConsts(constants, rates, states, tissueFlag, sex(), dict());
    }

    //- Last step of a model constructor: tissue and sex, the constants and
    //  initial states of every cell, the stimulus and the IO rows
    void initialise()
    {
        initialise(metadata_.nSupport);
    }

    void initialise(const label nHotPathSupport)
    {
        setTissueFromDict();
        setSexFromDict();
        setHotPathSupportSize(nHotPathSupport);

        scalarField initialRates(metadata_.nStates, 0.0);
        scalarField initialStates(metadata_.nStates, 0.0);

        initConsts
        (
            CONSTANTS_.data(),
            initialRates.data(),
            initialStates.data(),
            tissue()
        );

        applyIonicConstantOverrides();

        for (label cellI = 0; cellI < nCells(); ++cellI)
        {
            for (label stateI = 0; stateI < metadata_.nStates; ++stateI)
            {
                state(cellI, stateI) = initialStates[stateI];
                rate(cellI, stateI) = initialRates[stateI];
            }
        }

        configurePersistentAlgebraics();
        syncAllToIO();

        if (!utilitiesMode())
        {
            setStimulusProtocolFromDict(dict());
        }
    }

    virtual scalarField constantsForTissue
    (
        const label tissueFlag
    ) const override
    {
        scalarField constants(metadata_.nConstants, 0.0);
        scalarField rates(metadata_.nStates, 0.0);
        scalarField states(metadata_.nStates, 0.0);

        initConsts(constants.data(), rates.data(), states.data(), tissueFlag);

        ionicConstantOverrides::apply
        (
            constants,
            metadata_.constantNames,
            metadata_.nConstants,
            dict(),
            type(),
            tissueFlag
        );

        return constants;
    }

    virtual scalarField initialStatesForTissue
    (
        const label tissueFlag
    ) const override
    {
        scalarField constants(metadata_.nConstants, 0.0);
        scalarField rates(metadata_.nStates, 0.0);
        scalarField states(metadata_.nStates, 0.0);

        initConsts(constants.data(), rates.data(), states.data(), tissueFlag);

        return states;
    }

    bool hasHeterogeneousConstants() const
    {
        return !HETEROGENEOUS_CONSTANTS_.empty();
    }

    scalarField& constants(const label integrationPtI) const
    {
        if (hasHeterogeneousConstants())
        {
            if
            (
                integrationPtI < 0
             || integrationPtI >= HETEROGENEOUS_CONSTANTS_.size()
            )
            {
                FatalErrorInFunction
                    << "Invalid heterogeneous constants integration point "
                    << integrationPtI << " for ionic model " << type()
                    << ". Valid range is [0, "
                    << HETEROGENEOUS_CONSTANTS_.size() - 1 << "]."
                    << exit(FatalError);
            }

            return HETEROGENEOUS_CONSTANTS_[integrationPtI];
        }

        return CONSTANTS_;
    }

    void flattenHeterogeneousConstants(scalarField& flattened) const
    {
        if (!hasHeterogeneousConstants())
        {
            flattened.clear();
            return;
        }

        flattened.setSize
        (
            HETEROGENEOUS_CONSTANTS_.size()*metadata_.nConstants
        );

        forAll(HETEROGENEOUS_CONSTANTS_, cellI)
        {
            const scalarField& cellConstants = HETEROGENEOUS_CONSTANTS_[cellI];

            if (cellConstants.size() != metadata_.nConstants)
            {
                FatalErrorInFunction
                    << "Invalid heterogeneous constants size "
                    << cellConstants.size() << " for ionic model " << type()
                    << " at integration point " << cellI
                    << ". Expected " << metadata_.nConstants << "."
                    << exit(FatalError);
            }

            for (label constantI = 0; constantI < metadata_.nConstants; ++constantI)
            {
                flattened[cellI*metadata_.nConstants + constantI] =
                    cellConstants[constantI];
            }
        }
    }

#ifdef HAS_CUDA
    // Tissue, sex and gradient parameters are fixed during a run. Only an
    // explicit configuration call rebuilds this table; ordinary solves do no
    // per-cell comparisons or packing. The CUDA owner tracks residency.
    bool uploadHeterogeneousConstants(batchedIonicCoreCUDA& device) const
    {
        if (!hasHeterogeneousConstants()) return false;

        if (cellConstantsNeedFlattening_)
        {
            if (HETEROGENEOUS_CONSTANTS_.size() != nCells())
            {
                FatalErrorInFunction
                    << "Heterogeneous constants do not match the cell count"
                    << exit(FatalError);
            }
            flattenHeterogeneousConstants(flattenedCellConstants_);
            cellConstantsNeedFlattening_ = false;
        }
        return device.uploadCellConstants
        (
            flattenedCellConstants_.cdata(), nCells(), metadata_.nConstants,
            cellConstantsRevision_
        );
    }

    void invalidateHeterogeneousConstants()
    {
        cellConstantsNeedFlattening_ = true;
        ++cellConstantsRevision_;
    }
#endif

public:
    label calciumStateIndex() const override
    {
        return familyInfo().calciumStateI;
    }
    scalar protocolTimeUnit() const override
    {
        return familyInfo().timeDivisor;
    }
    const cellOdeModel* cellOde() const override { return &reaction_; }
    //- The voltage is set by beginReaction
    void prepareReaction(label, scalar, cellOdeInputs& input) override
    {
        reaction_.flags(input);
    }
    bool onDevice() const override;
    using batchedIonicModel::useHost;
    void beginReaction(scalar start, scalar dt, const scalarField* Vm) override;
    void endReactions(scalarField& current) override;
    void finishReaction() override;
    //- Device stages of the mounted block: the voltage and the published
    //  signals of a substep or of the end, and the update of a substep. The
    //  block covers all points of the model, unmapped (lane = point).
    bool supportsReactionDevice(cellOdeMethods::method, unsigned exchanges) const;
    void reactionPublishDevice(const cellDeviceBatch&) const;
    void reactionAdvanceDevice(const cellDeviceBatch&) const;
    cellStateView cellStorage(unsigned) override
    {
        cellStateView view;
        view.width = familyInfo().nStates;
        view.points = nCells();
        view.stateStride = view.points;
        view.states = statesSoAData();
        view.rates = ratesSoAData();
        view.changed = [this]() { markIODirty(); };
        return view;
    }


    virtual void configureIonicHeterogeneity
    (
        const scalarField& transmuralDistance,
        const dictionary& heterogeneityDict
    ) override
    {
        ionicHeterogeneityOrchestrator::configureRegionHeterogeneity
        (
            *this,
            transmuralDistance,
            heterogeneityDict,
            HETEROGENEOUS_CONSTANTS_,
            &HETEROGENEOUS_INITIAL_STATES_
        );

#ifdef HAS_CUDA
        invalidateHeterogeneousConstants();
#endif

        if (!HETEROGENEOUS_INITIAL_STATES_.empty())
        {
            for (label cellI = 0; cellI < nCells(); ++cellI)
            {
                const scalarField& st = HETEROGENEOUS_INITIAL_STATES_[cellI];
                for (label stateI = 0; stateI < metadata_.nStates; ++stateI)
                {
                    state(cellI, stateI) = st[stateI];
                }
            }
            // The region mapper inspected the old IO rows before assigning
            // native states. Rebuild them before VmFromState or output.
            hostStatesModified();
            clearTransientIOData();
            markIODirty();
        }
    }

    virtual void configureGradientAxisHeterogeneity
    (
        const scalarField& fieldValues,
        const dictionary& dict
    ) override
    {
        ionicHeterogeneityOrchestrator::configureGradientAxisHeterogeneity
        (
            *this, fieldValues, dict, HETEROGENEOUS_CONSTANTS_
        );
#ifdef HAS_CUDA
        invalidateHeterogeneousConstants();
#endif
    }

protected:

    //- Evaluate the rates and support slots of one cell with the Batch
    //  kernel of the model, as a batch of one. kernel forwards its arguments
    //  to <Model>ComputeVariablesBatch, which fixes the model; it is the call
    //  the device makes, so host and device evaluate the same expressions.
    //- Hot path with the values of the cell system's signals (indexed by
    //  CouplingSignal). A model with takesSignals overrides it and passes
    //  the values its equations read to its kernel.
    virtual void evaluateHotPathWithSignals
    (
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues,
        const scalar* signals
    ) const
    {
        evaluateHotPathState
        (
            cellI, modelTime, stateValues, rateValues, supportValues
        );
    }

    void evaluateHotPathStateWithSignals
    (
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues,
        const cellSignals& lane,
        const unsigned exchanges
    ) const override
    {
        const scalar* signals = reaction_.signals(lane, exchanges);
        if (signals)
        {
            evaluateHotPathWithSignals
            (
                cellI, modelTime, stateValues, rateValues, supportValues,
                signals
            );
            return;
        }
        evaluateHotPathState
        (
            cellI, modelTime, stateValues, rateValues, supportValues
        );
    }

    template<class Kernel>
    void evaluateHotPathKernel
    (
        const Kernel& kernel,
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues
    ) const
    {
        kernel
        (
            modelTime,
            constants(cellI).data(),
            1,
            0,
            1,
            stateValues.cdata(),
            rateValues.data(),
            supportValues.data(),
            solveVmWithinODESolver(),
            stimulusIO::toPOD(stimulusProtocol())
        );
    }

    virtual ionicModelIO::VmTransform ioVmTransform() const override
    {
        return metadata_.vmTransform;
    }

    virtual const scalarField* ioConstantsPtr() const override
    {
        return &CONSTANTS_;
    }

    virtual scalarField* ioMutableConstantsPtr() const override
    {
        return &CONSTANTS_;
    }

    virtual label ioNumConstants() const override
    {
        return metadata_.nConstants;
    }

    virtual const char* const* ioConstantNames() const override
    {
        return metadata_.constantNames;
    }

    virtual const char* const* ioStateNames() const override
    {
        return metadata_.stateNames;
    }

    virtual const char* const* ioAlgebraicNames() const override
    {
        return metadata_.algebraicNames;
    }

    virtual label voltageStateIndex() const override
    {
        return metadata_.voltageStateI;
    }

    virtual scalar timeScaleFactor() const override
    {
        return metadata_.timeScale();
    }

    virtual scalar vmToState(const scalar vm) const override
    {
        return metadata_.vmInputScale()*vm + metadata_.vmInputOffset();
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
