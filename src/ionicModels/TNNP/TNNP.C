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

#include "TNNP.H"
#include "ionicConstantOverrides.H"
#include "TNNP_2004.H"
#include "HashTable.H"
#include "addToRunTimeSelectionTable.H"
#include "ionicModel.H"
#include "ionicModelIO.H"
#include "stimulusIO.H"
#include "volFields.H"
#include "restartStateIO.H"

#include <math.h>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(TNNP, 0);
    addToRunTimeSelectionTable
    (
        ionicModel, TNNP, dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

namespace Foam
{
    const ionicModelFamilyInfo& TNNPFamilyInfo()
    {
        static const ionicModelFamilyInfo info = []()
        {
            ionicModelFamilyInfo i
            {
                NUM_CONSTANTS,
                NUM_STATES,
                NUM_ALGEBRAIC,
                TNNP_CONSTANTS_NAMES,
                TNNP_STATES_NAMES,
                TNNP_ALGEBRAIC_NAMES,
                V,
                Ca_i
            };
            i.takesSignals = couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE);
            return i;
        }();
        return info;
    }
}

Foam::TNNP::TNNP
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

        TNNPinitConsts
        (
            CONSTANTS_.data(),
            RATES_[i].data(),
            STATES_[i].data(),
            tissue(), dict
        );

        if (!utilitiesMode())
        {
            setStimulusProtocolFromDict(dict);
        }
    }

    applyIonicConstantOverrides();
}



// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::TNNP::~TNNP()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::List<Foam::word> Foam::TNNP::supportedTissueTypes() const
{
    return {"endocardialCells", "mCells", "epicardialCells"};
}

const char* const* Foam::TNNP::ioStateNames() const
{
    return TNNP_STATES_NAMES;
}

const char* const* Foam::TNNP::ioConstantNames() const
{
    return TNNP_CONSTANTS_NAMES;
}

const char* const* Foam::TNNP::ioAlgebraicNames() const
{
    return TNNP_ALGEBRAIC_NAMES;
}


bool Foam::TNNP::readRestartState(const fvMesh& mesh)
{
    if
    (
        !restartStateIO::readStates
        (
            mesh,
            "TNNP",
            restartStateName(),
            NUM_STATES,
            STATES_,
            restartStateBlock()
        )
    )
    {
        return false;
    }

    const scalar t = mesh.time().value()*1000.0;

    forAll(STATES_, integrationPtI)
    {
        ::TNNPcomputeVariables
        (
            t,
            constants(integrationPtI).data(),
            RATES_[integrationPtI].data(),
            STATES_[integrationPtI].data(),
            ALGEBRAIC_[integrationPtI].data(),
            solveVmWithinODESolver(),
            stimulusProtocol()
        );
        ::TNNPcomputeRates
        (
            t,
            constants(integrationPtI).data(),
            RATES_[integrationPtI].data(),
            STATES_[integrationPtI].data(),
            ALGEBRAIC_[integrationPtI].data(),
            solveVmWithinODESolver(),
            stimulusProtocol()
        );
    }

    return true;
}


void Foam::TNNP::writeRestartState(const fvMesh& mesh) const
{
    restartStateIO::writeStates
    (
        mesh,
        "TNNP",
        restartStateName(),
        NUM_STATES,
        STATES_,
        restartStateBlock()
    );
}



Foam::scalarField& Foam::TNNP::constants(const label integrationPtI) const
{
    if (!HETEROGENEOUS_CONSTANTS_.empty())
    {
        return HETEROGENEOUS_CONSTANTS_[integrationPtI];
    }
    return CONSTANTS_;
}


Foam::scalarField Foam::TNNP::constantsForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    TNNPinitConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, dict()
    );

    ionicConstantOverrides::apply
    (
        constants,
        TNNP_CONSTANTS_NAMES,
        NUM_CONSTANTS,
        dict(),
        type(),
        tissueFlag
    );

    return constants;
}


//  Native voltage units and end-of-step current
const Foam::ionicModelFamilyInfo& Foam::TNNP::familyInfo() const
{
    return TNNPFamilyInfo();
}

Foam::scalar Foam::TNNP::finishPoint
(
    label i, scalar tEnd, const scalar* signals
)
{
    scalarField& STATESI = STATES_[i];
    scalarField& ALGEBRAICI = ALGEBRAIC_[i];
    scalarField& RATESI = RATES_[i];

    ::TNNPcomputeVariables
    (
        tEnd,
        constants(i).data(),
        RATESI.data(),
        STATESI.data(),
        ALGEBRAICI.data(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );
    ::TNNPcomputeRates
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


void Foam::TNNP::evaluateIonicCurrent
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

        ::TNNPcomputeVariables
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

void Foam::TNNP::nativeRates
(
    label i, scalar t, const scalar* y, scalar* dydt,
    const scalar* signals
) const
{
    scalarField ALGEBRAIC_TMP(NUM_ALGEBRAIC, 0.0);

    ::TNNPcomputeRates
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
        dydt[0] = activeVmRate();
    }
}

// ------------------------------------------------------------------------- //
//  Writing logic in singleCell and 3D simulations

void Foam::TNNP::sweepCurrent
(
    const word& currentName,
    scalar Vmin,
    scalar Vmax,
    label nPts,
    const fileName& outputFile
) const
{
    const auto& depMap = TNNPDependencyMap();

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

        ::TNNPcomputeVariables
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
            TNNP_STATES_NAMES, NUM_STATES,
            TNNP_ALGEBRAIC_NAMES, NUM_ALGEBRAIC,
            RATESI,
            sweepPlanCache
        );
    }
}

Foam::wordList Foam::TNNP::availableSweepCurrents() const
{
    return TNNPDependencyMap().toc();
}
