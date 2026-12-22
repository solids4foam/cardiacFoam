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

#include "TTP06.H"
#include "ionicConstantOverrides.H"
#include "TTP06_2006.H"
#include "HashTable.H"
#include "addToRunTimeSelectionTable.H"
#include "ionicModel.H"
#include "ionicHeterogeneityOrchestrator.H"
#include "ionicModelIO.H"
#include "stimulusIO.H"
#include "volFields.H"

#include <math.h>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(TTP06, 0);
    addToRunTimeSelectionTable
    (
        ionicModel, TTP06, dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

namespace Foam
{
    const ionicModelFamilyInfo& TTP06FamilyInfo()
    {
        static const ionicModelFamilyInfo info = []()
        {
            ionicModelFamilyInfo i
            {
                NUM_CONSTANTS,
                NUM_STATES,
                NUM_ALGEBRAIC,
                TTP06CONSTANTS_NAMES,
                TTP06STATES_NAMES,
                TTP06ALGEBRAIC_NAMES,
                V,
                Ca_i
            };
            i.takesSignals = couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE);
            return i;
        }();
        return info;
    }
}

Foam::TTP06::TTP06
(
    const dictionary& dict,
    const label num,
    const scalar initialDeltaT,
    const Switch solveVmWithinODESolver
)
:
    configuredIonicModel(dict, num, initialDeltaT, solveVmWithinODESolver),
    CONSTANTS_(NUM_CONSTANTS, 0.0),
    ALGEBRAIC_(num),
    RATES_(num)
{

    // First, set tissue using base logic and overrides
    ionicModel::setTissueFromDict();
    forAll(STATES_, i)
    {
        STATES_.set(i,      new scalarField(NUM_STATES,     0.0));
        ALGEBRAIC_.set(i,   new scalarField(NUM_ALGEBRAIC,  0.0));
        RATES_.set(i,       new scalarField(NUM_STATES,     0.0));

        TTP06initConsts
        (
            CONSTANTS_.data(),
            RATES_[i].data(),
            STATES_[i].data(),
            tissue(),dict
        );
        if (!utilitiesMode())
        {
            setStimulusProtocolFromDict(dict);
        }
    }

    applyIonicConstantOverrides();

}



// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::TTP06::~TTP06()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::List<Foam::word> Foam::TTP06::supportedTissueTypes() const
{
    return {"endocardialCells", "mCells", "epicardialCells"};
}


// ------------------------------------------------------------------------- //
//  Native voltage units and end-of-step current
// ------------------------------------------------------------------------- //
Foam::scalarField& Foam::TTP06::constants
(
    const label integrationPtI
) const
{
    if (!HETEROGENEOUS_CONSTANTS_.empty())
    {
        return HETEROGENEOUS_CONSTANTS_[integrationPtI];
    }
    return CONSTANTS_;
}

void Foam::TTP06::configureIonicHeterogeneity
(
    const scalarField& transmuralDistance,
    const dictionary& heterogeneityDict
)
{
    ionicHeterogeneityOrchestrator::configureRegionHeterogeneity
    (
        *this, transmuralDistance, heterogeneityDict, HETEROGENEOUS_CONSTANTS_,
        &HETEROGENEOUS_INITIAL_STATES_
    );

    if (!HETEROGENEOUS_INITIAL_STATES_.empty())
    {
        for (label cellI = 0; cellI < STATES_.size(); ++cellI)
        {
            const scalarField& st = HETEROGENEOUS_INITIAL_STATES_[cellI];
            for (label stateI = 0; stateI < NUM_STATES; ++stateI)
            {
                STATES_[cellI][stateI] = st[stateI];
            }
        }
    }
}


Foam::scalarField Foam::TTP06::constantsForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    TTP06initConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, dict()
    );

    ionicConstantOverrides::apply
    (
        constants,
        TTP06CONSTANTS_NAMES,
        NUM_CONSTANTS,
        dict(),
        type(),
        tissueFlag
    );

    return constants;
}


Foam::scalarField Foam::TTP06::initialStatesForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    TTP06initConsts
    (
        constants.data(),
        rates.data(),
        states.data(),
        tissueFlag,
        dict()
    );

    return states;
}




const Foam::ionicModelFamilyInfo& Foam::TTP06::familyInfo() const
{
    return TTP06FamilyInfo();
}

Foam::scalar Foam::TTP06::finishPoint
(
    label i, scalar tEnd, const scalar* signals
)
{
    scalarField& STATESI = STATES_[i];
    scalarField& ALGEBRAICI = ALGEBRAIC_[i];
    scalarField& RATESI = RATES_[i];

    ::TTP06computeVariables
    (
        tEnd,
        constants(i).data(),
        RATESI.data(),
        STATESI.data(),
        ALGEBRAICI.data(),
        solveVmWithinODESolver(),
        stimulusProtocol(),
        signals ? &signals[int(CouplingSignal::TROPONIN_BINDING_RATE)] : nullptr
    );
    return ALGEBRAICI[Iion_cm];
}


void Foam::TTP06::evaluateIonicCurrent
(
    const scalar t,
    const scalarField& Vm,
    scalarField& Im
)
{
    scalarField S(NUM_STATES, 0.0);
    scalarField A(NUM_ALGEBRAIC, 0.0);
    scalarField R(NUM_STATES, 0.0);

    forAll(STATES_, integrationPtI)
    {
        S = STATES_[integrationPtI];
        const auto& units = familyInfo();
        S[units.voltageStateI] = units.prescribedVm(Vm[integrationPtI]);
        A = 0.0;
        R = 0.0;

        ::TTP06computeVariables
        (
            t,
            constants(integrationPtI).data(),
            R.data(),
            S.data(),
            A.data(),
            solveVmWithinODESolver()
        ,
            stimulusProtocol()
        );

        Im[integrationPtI] = A[Iion_cm];
    }
}

void Foam::TTP06::nativeRates
(
    label i, scalar t, const scalar* y, scalar* dydt,
    const scalar* signals
) const
{
    scalarField ALGEBRAIC_TMP(NUM_ALGEBRAIC, 0.0);

    ::TTP06computeVariables
    (
        t,
        constants(i).data(),
        dydt,
        const_cast<scalar*>(y),
        ALGEBRAIC_TMP.data(),
        solveVmWithinODESolver(),
        stimulusProtocol(),
        signals ? &signals[int(CouplingSignal::TROPONIN_BINDING_RATE)] : nullptr
    );

    if (!solveVmWithinODESolver())
    {
        dydt[V] = activeVmRate();
    }
}

// ------------------------------------------------------------------------- //
//  Writing logic in singleCell and 3D simulations

const char* const* Foam::TTP06::ioStateNames() const
{
    return TTP06STATES_NAMES;
}

const char* const* Foam::TTP06::ioConstantNames() const
{
    return TTP06CONSTANTS_NAMES;
}

const char* const* Foam::TTP06::ioAlgebraicNames() const
{
    return TTP06ALGEBRAIC_NAMES;
}

void Foam::TTP06::sweepCurrent
(
    const word& currentName,
    scalar Vmin,
    scalar Vmax,
    label nPts,
    const fileName& outputFile
) const
{
    const auto& depMap = TTP06DependencyMap();

    if (!depMap.found(currentName))
    {
        FatalErrorInFunction
            << "Unknown current: " << currentName << nl
            << "Available currents: " << depMap.toc() << nl
            << exit(FatalError);
    }

    const wordList& deps = depMap[currentName];
    OFstream os(outputFile);
    ionicModelIO::writeSweepHeader(os, deps);

    scalarField STATESI = STATES_[0];
    scalarField RATESI(NUM_STATES, 0.0);
    scalarField ALGI(NUM_ALGEBRAIC, 0.0);
    ionicModelIO::SelectedMapCache sweepPlanCache;

    for (label i = 0; i < nPts; ++i)
    {
        scalar V = Vmin + (Vmax - Vmin) * scalar(i) / (nPts - 1);

        STATESI = STATES_[0];

        STATESI[0] = V;

        ::TTP06computeVariables
        (
            0.0,                       // VOI
            CONSTANTS_.data(),
            RATESI.data(),
            STATESI.data(),
            ALGI.data(),
            solveVmWithinODESolver()
        ,
            stimulusProtocol()
        );

        ionicModelIO::writeOneSweepRow
        (
            os, V, deps,STATESI,ALGI,
            TTP06STATES_NAMES, NUM_STATES,
            TTP06ALGEBRAIC_NAMES, NUM_ALGEBRAIC,
            RATESI,
            sweepPlanCache
        );
    }
}

Foam::wordList Foam::TTP06::availableSweepCurrents() const
{
    return TTP06DependencyMap().toc();
}
