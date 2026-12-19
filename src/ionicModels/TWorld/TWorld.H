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
    Foam::TWorld

Description
    Wrapper class for calling from the cellML ionic model for the TWorld model.

SourceFiles
    TWorld.C

Author
    Philip Cardiff, UCD.
    Simão Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef TWorld_H
#define TWorld_H

#include "TWorldCell.H"
#include "configuredIonicModel.H"
#include "OFstream.H"
#include "volFields.H"
#include "TWorld_2025Names.H"
#include "overrideTypeName.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class TWorld Declaration
\*---------------------------------------------------------------------------*/

class TWorld
:
    public TWorldCell,
    public configuredIonicModel
{
    scalar ionicInitial(label i, label j) const override { return STATES_[i][j]; }
    scalarField& ionicConstants(label i) const override { return constants(i); }
    const StimulusProtocol& cellPulse() const override { return stimulusProtocol(); }

    const ionicModelFamilyInfo& familyInfo() const override;
    void nativeRates(label, scalar, const scalar*, scalar*) const override;
    scalar finishPoint(label, scalar) override;

    // Private Data

        //- Constants
        mutable scalarField CONSTANTS_;

        //- Algebraic
        mutable PtrList<scalarField> ALGEBRAIC_;

        //- Rates
        mutable PtrList<scalarField> RATES_;

    // Private Member Functions

        //- No copy construct
        TWorld(const TWorld&) = delete;

        //- No copy assignment
        void operator=(const TWorld&) = delete;

    protected:

        virtual const PtrList<scalarField>* ioAlgebraicPtr() const override
        {
            return &ALGEBRAIC_;
        }

        virtual const PtrList<scalarField>* ioRatesPtr() const override
        {
            return &RATES_;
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
            return NUM_CONSTANTS;
        }

        virtual const char* const* ioConstantNames() const override;

        virtual const char* const* ioStateNames() const override;

        virtual label ioNumStates() const override
        {
            return NUM_STATES;
        }

        virtual const char* const* ioAlgebraicNames() const override;

        virtual label ioNumAlgebraic() const override
        {
            return NUM_ALGEBRAIC;
        }

public:
    void prepareReaction(label, scalar, cellOdeInputs&) override;
    scalar reactionCurrent(label, scalar, const cellSignals&, unsigned) override;
    cellStateView cellStorage(unsigned exchanges) override
    {
        cellStateView view;
        view.width = NUM_STATES;
        view.rows = &STATES_;
        view.points = STATES_.size();
        view.active.setSize(cellSize(exchanges));
        forAll(view.active, j) view.active[j] = j;
        if (!requiredSignals(exchanges)) view.active.last() = contraction_Ca_TRPN;
        return view;
    }
    const cellOdeModel* cellOde() const override { return this; }

    //- Runtime type information
    OverrideTypeName("TWorld");

    //- Tissue types supported by this model (endo / M / epi)
    virtual List<word> supportedTissueTypes() const override;

    //- Sex types supported by this model (neutral / male / female)
    virtual List<word> supportedSexTypes() const override;

    //- Per-point constants accessor (heterogeneous when configured)
    scalarField& constants(const label integrationPtI) const override;

    //- Full constants array for a tissue flag (endo 3, M 2, epi 1)
    virtual scalarField constantsForTissue
    (
        const label tissueFlag
    ) const override;

    scalarField initialStatesForTissue(label tissueFlag) const override
    {
        return tissueStates(tissueFlag, sex(), dict());
    }

    void configureIonicHeterogeneity
    (
        const scalarField& field, const dictionary& regions
    ) override
    {
        ionicHeterogeneityOrchestrator::configureRegionHeterogeneity
        (
            *this, field, regions, HETEROGENEOUS_CONSTANTS_, &STATES_
        );
    }

    virtual List<word> supportedDimensions() const override
    {
        return {}; //No dimensions flag
    }

    // Constructors

        //- Construct given a dictionary, the number of integration points and a
        TWorld
        (
            const dictionary& dict,
            const label nIntegrationPoints,
            const scalar initialDeltaT,
            const Switch solveVmWithinODESolver = false
        );

    //- Destructor
    virtual ~TWorld();

    // Member Functions

    //- Vm is advanced linearly across the step from the supplied rate
    virtual bool supportsVmRateCoupling() const override
    {
        return true;
    }

    //- Iion can be recomputed at any Vm from the stored state
    virtual bool supportsIonicCurrentEvaluation() const override
    {
        return true;
    }

    virtual void evaluateIonicCurrent
    (
        const scalar t,
        const scalarField& Vm,
        scalarField& Im
    ) override;

    virtual label nEqns() const override
        {
            return NUM_STATES;
        }

        virtual void sweepCurrent
        (
            const word& currentName,
            scalar Vmin,
            scalar Vmax,
            label nPts,
            const fileName& outputFile
        ) const override;

        virtual wordList availableSweepCurrents() const override;

};

}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
