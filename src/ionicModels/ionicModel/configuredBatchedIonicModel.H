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
    friend class ionicReactionBlock<configuredBatchedIonicModel>;

    // The full-state block of a batched model in a fixed-step shared
    // system: the model's own update on the host and on the device
    class sharedBlock final
    :
        public ionicReactionBlock<configuredBatchedIonicModel>
    {
    public:
        explicit sharedBlock(configuredBatchedIonicModel& model)
        :
            ionicReactionBlock<configuredBatchedIonicModel>(model)
        {}
        bool advancesOwnCells() const override { return true; }
        void batchRates(const cellBatch& batch) const override
        {
            model_.storeBatchRates(batch);
        }
        void advanceBatch(const cellBatch& batch, scalar dt, bool rl) const override
        {
            model_.advanceBatchCells(batch, dt, rl, labelList());
        }
        void beginDevice(const cellDeviceBatch& batch) const override
        {
            model_.beginSharedDevice(batch);
        }
        void publishDevice(const cellDeviceBatch& batch) const override
        {
            model_.publishSharedDevice(batch);
        }
        void ratesDevice(const cellDeviceBatch& batch) const override
        {
            model_.ratesSharedDevice(batch, nullptr);
        }
        void advanceDevice(const cellDeviceBatch& batch, scalar dt, bool rl) const override
        {
            model_.advanceSharedDevice(batch, dt, rl, labelList());
        }
        void endDevice(const cellDeviceBatch& batch) const override
        {
            model_.endSharedDevice(batch);
        }
    };
    sharedBlock reaction_{*this};

    mutable scalarField trialSupport_;
    scalarField reactionStates_, reactionRates_, reactionAlgebraics_;

    const ionicModelFamilyInfo& familyInfo() const { return metadata_; }
    void trialRates(label, scalar, const scalar*, scalar*, cellGate*) const;
    scalar& nativeState(label i, label j) { return state(i, j); }

    template<class Model>
    friend class BatchedKernelModelHooksView;

protected:

    mutable scalarField CONSTANTS_;
    mutable PtrList<scalarField> HETEROGENEOUS_CONSTANTS_;
    mutable PtrList<scalarField> HETEROGENEOUS_INITIAL_STATES_;
    ionicModelFamilyInfo metadata_;

#ifdef HAS_CUDA
    mutable scalarField flattenedCellConstants_;
    std::uint64_t cellConstantsRevision_ = 0;
    mutable bool cellConstantsNeedFlattening_ = true;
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
    {}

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

    // Shared cell system (cellOdeModels), fixed steps. Time is in ms; the
    // model's arrays hold its own units.

        //- Rate of a prescribed voltage state, in model units
        scalar nativeVoltageRate(const cellOdeInputs& input) const
        {
            return input.voltageRate*metadata_.timeDivisor/metadata_.spanMv;
        }

        //- Model time of a stage: the protocol or prescribed voltage run
        //  on the stage time; a local pulse on its own clock
        scalar stageTime(const cellOdeInputs& input, scalar t) const
        {
            if (!input.prescribedVoltage && !input.useProtocol)
            {
                return stimulusIO::localPulseTime
                (
                    stimulusProtocol(), input.stimulated
                );
            }
            return t/metadata_.timeDivisor;
        }

        //- Rates and support of every cell of the batch, stored in the
        //  model's arrays in model units
        void storeBatchRates(const cellBatch& batch) const;

        //- Advance the cells of the batch over dt (ms) from the stored
        //  rates and support, with the model's own update
        void advanceBatchCells
        (
            const cellBatch& batch, scalar dt, bool rushLarsen,
            const labelList& active
        ) const;

        // Device stages; active as for advanceBatchCells (a prefix of
        // the states plus slots advanced by Euler)
        void beginSharedDevice(const cellDeviceBatch&) const;
        void publishSharedDevice(const cellDeviceBatch&) const;
        void ratesSharedDevice(const cellDeviceBatch&, const double* bindingRates) const;
        void advanceSharedDevice
        (
            const cellDeviceBatch&, scalar dt, bool rushLarsen,
            const labelList& active
        ) const;
        void endSharedDevice(const cellDeviceBatch&) const;

#ifdef HAS_CUDA
        //- Device kernels of a shared cell system. A model without them
        //  returns none (no rates) and its shared system runs on the host.
        struct sharedDeviceKernels
        {
            //- Rates and support of every cell at model time t, with the
            //  device row of troponin binding rates or null
            std::function<void(double, const double*)> rates;
            //- The model's step kernel of rushLarsen (gates, fast states,
            //  coupled pairs, Euler for the others) over states [0, n)
            void (*rushLarsenStep)
            (
                double*, const double*, const double*, double, int, int,
                bool, int
            ) = nullptr;
            //- Im = scale*support[slot]
            void (*current)(const double*, double*, double, int, int) = nullptr;
            double currentScale = 1;
            int currentSlot = 0;
        };
        virtual sharedDeviceKernels sharedDevice() const
        {
            return sharedDeviceKernels();
        }
        mutable sharedDeviceKernels sharedKernels_;
#endif

public:
    bool cellDevice() const override
    {
#ifdef HAS_CUDA
        return useDevice_ && bool(sharedDevice().rates);
#else
        return false;
#endif
    }
    void releaseCellDevice(const std::string& reason) override
    {
        releaseDeviceForSharedCellSystem(reason);
    }
    void deviceReactionCurrent
    (
        scalar t, unsigned exchanges, const double* signals, label count,
        scalarField& Im
    ) override;

    label calciumStateIndex() const override
    {
        return familyInfo().calciumStateI;
    }
    const cellOdeModel* cellOde() const override { return &reaction_; }
    void prepareReaction(label i, scalar volts, cellOdeInputs& input) override
    {
        reaction_.prepare(i, volts, input);
    }
    cellStateView cellStorage(unsigned) override
    {
        cellStateView view;
        view.width = familyInfo().nStates;
        view.points = nCells();
        view.stateStride = view.points;
        view.states = statesSoAData();
        view.rates = ratesSoAData();
        view.changed = [this]() { markIODirty(); hostStatesModified(); };
#ifdef HAS_CUDA
        view.fetch = [this]() { synchronizeCudaStatesAndSupport(); };
#endif
        return view;
    }
    scalar reactionCurrent(label, scalar, const cellSignals&, unsigned) override;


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
