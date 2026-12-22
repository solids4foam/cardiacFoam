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

#include "BuenoOrovio.H"
#include "ionicConstantOverrides.H"
#include "BuenoOrovio_2008.H"
#include "HashTable.H"
#include "addToRunTimeSelectionTable.H"
#include "ionicHeterogeneity.H"
#include "ionicModel.H"
#include "ionicModelIO.H"
#include "stimulusIO.H"
#include "volFields.H"

#include <math.h>


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(BuenoOrovio, 0);
    addToRunTimeSelectionTable
    (
        ionicModel, BuenoOrovio, dictionary
    );
}


namespace
{

Foam::scalarField constantsForTissue
(
    const Foam::label tissueFlag,
    const Foam::dictionary& dict
)
{
    Foam::scalarField constants(NUM_CONSTANTS, 0.0);
    Foam::scalarField rates(NUM_STATES, 0.0);
    Foam::scalarField states(NUM_STATES, 0.0);

    BuenoOrovioinitConsts
    (
        constants.data(),
        rates.data(),
        states.data(),
        tissueFlag,
        dict
    );

    Foam::ionicConstantOverrides::apply
    (
        constants,
        BuenoOrovioCONSTANTS_NAMES,
        NUM_CONSTANTS,
        dict,
        "BuenoOrovio",
        tissueFlag
    );

    return constants;
}

} // End anonymous namespace

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

namespace Foam
{
    const ionicModelFamilyInfo& BuenoOrovioFamilyInfo()
    {
        static const ionicModelFamilyInfo info
        {
            NUM_CONSTANTS,
            NUM_STATES,
            NUM_ALGEBRAIC,
            BuenoOrovioCONSTANTS_NAMES,
            BuenoOrovioSTATES_NAMES,
            BuenoOrovioALGEBRAIC_NAMES,
            u,
            -1,
            1, 85.7, 84,
            [](const scalarField& state)
            {
                return BuenoOrovioFamilyInfo().voltageMv(state);
            }
        };
        return info;
    }
}

Foam::BuenoOrovio::BuenoOrovio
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
    ionicModel::setTissueFromDict();
    forAll(STATES_, i)
    {
        STATES_.set(i,      new scalarField(NUM_STATES,     0.0));
        ALGEBRAIC_.set(i,   new scalarField(NUM_ALGEBRAIC,  0.0));
        RATES_.set(i,       new scalarField(NUM_STATES,     0.0));

        BuenoOrovioinitConsts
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

Foam::BuenoOrovio::~BuenoOrovio()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalarField& Foam::BuenoOrovio::constants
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


Foam::List<Foam::word> Foam::BuenoOrovio::supportedTissueTypes() const
{
    return {"endocardialCells", "mCells", "epicardialCells"};
}


Foam::scalarField Foam::BuenoOrovio::constantsForTissue
(
    const label tissueFlag
) const
{
    return ::constantsForTissue(tissueFlag, dict());
}


Foam::scalarField Foam::BuenoOrovio::initialStatesForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    BuenoOrovioinitConsts
    (
        constants.data(),
        rates.data(),
        states.data(),
        tissueFlag,
        dict()
    );

    return states;
}


const Foam::ionicModelFamilyInfo& Foam::BuenoOrovio::familyInfo() const
{
    return BuenoOrovioFamilyInfo();
}

Foam::scalar Foam::BuenoOrovio::finishPoint
(
    label i, scalar tEnd, const scalar*
)
{
    scalarField& STATESI = STATES_[i];
    scalarField& ALGEBRAICI = ALGEBRAIC_[i];
    scalarField& RATESI = RATES_[i];

    ::BuenoOroviocomputeVariables
    (
        tEnd,
        constants(i).data(),
        RATESI.data(),
        STATESI.data(),
        ALGEBRAICI.data(),
        tissue(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );
    return ALGEBRAICI[Jion] * 85.7;
}


void Foam::BuenoOrovio::evaluateIonicCurrent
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

        ::BuenoOroviocomputeVariables
        (
            t,
            constants(integrationPtI).data(),
            R.data(),
            S.data(),
            A.data(),
            tissue(),
            solveVmWithinODESolver()
        ,
            stimulusProtocol()
        );

        Im[integrationPtI] = A[Jion] * 85.7;
    }
}


void Foam::BuenoOrovio::nativeRates
(
    label i, scalar t, const scalar* y, scalar* dydt,
    const scalar*
) const
{
    scalarField ALGEBRAIC_TMP(NUM_ALGEBRAIC, 0.0);

    ::BuenoOroviocomputeVariables
    (
        t,
        constants(i).data(),
        dydt,
        const_cast<scalar*>(y),
        ALGEBRAIC_TMP.data(),
        tissue(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );

    if (!solveVmWithinODESolver())
    {
        dydt[0] = activeVmRate();
    }
}

// ------------------------------------------------------------------------- //
//  Writing logic in singleCell and 3D simulations

const char* const* Foam::BuenoOrovio::ioStateNames() const
{
    return BuenoOrovioSTATES_NAMES;
}

const char* const* Foam::BuenoOrovio::ioConstantNames() const
{
    return BuenoOrovioCONSTANTS_NAMES;
}

const char* const* Foam::BuenoOrovio::ioAlgebraicNames() const
{
    return BuenoOrovioALGEBRAIC_NAMES;
}

void Foam::BuenoOrovio::sweepCurrent
(
    const word& currentName,
    scalar Vmin,
    scalar Vmax,
    label nPts,
    const fileName& outputFile
) const
{
    const auto& depMap = BuenoOrovioDependencyMap();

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

        STATESI[u] = V;

        ::BuenoOroviocomputeVariables
        (
            0.0,                       // VOI
            CONSTANTS_.data(),
            RATESI.data(),
            STATESI.data(),
            ALGI.data(),
            tissue(),
            solveVmWithinODESolver()
        ,
            stimulusProtocol()
        );

        ionicModelIO::writeOneSweepRow
        (
            os, V, deps,STATESI,ALGI,
            BuenoOrovioSTATES_NAMES, NUM_STATES,
            BuenoOrovioALGEBRAIC_NAMES, NUM_ALGEBRAIC,
            RATESI,
            sweepPlanCache
        );
    }

}

Foam::wordList Foam::BuenoOrovio::availableSweepCurrents() const
{
    return BuenoOrovioDependencyMap().toc();
}



// Coupling signals

bool Foam::BuenoOrovio::hasSignal(const CouplingSignal s) const
{
    return ionicModel::hasSignal(s);
}

Foam::scalar Foam::BuenoOrovio::signal
(
    const label i,
    const CouplingSignal s
) const
{
    return ionicModel::signal(i, s);
}
