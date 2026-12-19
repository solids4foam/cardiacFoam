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
    ionicReactionBlock<configuredBatchedIonicModel> reaction_{*this};

    mutable scalarField trialSupport_;
    scalarField reactionStates_, reactionRates_, reactionAlgebraics_;
    mutable const scalar* troponinRate_ = nullptr;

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

    //- Troponin binding rate of the tension model for the per-cell rate
    //  call in progress (fraction per native time unit), or null without
    //  feedback. A model with two calcium regions gets one rate per region.
    //  Whole-batch and device kernels run without it.
    const scalar* troponinBindingRate() const { return troponinRate_; }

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

public:
    label calciumStateIndex() const override
    {
        return familyInfo().calciumStateI;
    }
    label calcium2StateIndex() const override
    {
        return familyInfo().calcium2StateI;
    }
    scalar calcium1Fraction(const label i) const override
    {
        const label k = familyInfo().calcium1FractionI;
        if (k < 0)
        {
            FatalErrorInFunction
                << type() << " names a second calcium state but no volume"
                << " fraction constant" << exit(FatalError);
        }
        return constants(i)[k];
    }
    const cellOdeModel* cellOde() const override { return &reaction_; }
    void prepareReaction(label i, scalar volts, cellOdeInputs& input) override
    {
        reaction_.prepare(i, volts, input);
    }
    cellStateView cellStorage(unsigned) override
    {
        releaseDeviceForSharedCellSystem();
        cellStateView view;
        view.width = familyInfo().nStates;
        view.points = nCells();
        view.stateStride = view.points;
        view.states = statesSoAData();
        view.rates = ratesSoAData();
        view.changed = [this]() { markIODirty(); };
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
