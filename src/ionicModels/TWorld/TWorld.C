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

#include "TWorld.H"
#include "TWorld_2025.H"
#include "addToRunTimeSelectionTable.H"
#include "ionicModel.H"
#include "ionicModelIO.H"
#include "stimulusIO.H"
#include "volFields.H"
#include "HashTable.H"

#include <math.h>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(TWorld, 0);
    addToRunTimeSelectionTable
    (
        ionicModel, TWorld, dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

namespace Foam
{
    const ionicModelFamilyInfo& TWorldFamilyInfo()
    {
        static const ionicModelFamilyInfo info
        {
            NUM_CONSTANTS,
            NUM_STATES,
            NUM_ALGEBRAIC,
            TWorldCONSTANTS_NAMES,
            TWorldSTATES_NAMES,
            TWorldALGEBRAIC_NAMES,
            v,
            cai
        };
        return info;
    }
}

Foam::TWorld::TWorld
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

    // First, set tissue using base logic and model overrides
    ionicModel::setTissueFromDict();
    ionicModel::setSexFromDict();
    forAll(STATES_, i)
    {
        STATES_.set(i,      new scalarField(NUM_STATES,     0.0));
        ALGEBRAIC_.set(i,   new scalarField(NUM_ALGEBRAIC,  0.0));
        RATES_.set(i,       new scalarField(NUM_STATES,     0.0));

        TWorldinitConsts
        (
            CONSTANTS_.data(),
            RATES_[i].data(),
            STATES_[i].data(),
            tissue(),
            sex(),
            dict
        );

        if (!utilitiesMode())
        {
            setStimulusProtocolFromDict(dict);
        }
    }

    applyIonicConstantOverrides();

}



// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::TWorld::~TWorld()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::List<Foam::word> Foam::TWorld::supportedTissueTypes() const
{
    return {"epicardialCells", "mCells", "endocardialCells"};
}

Foam::List<Foam::word> Foam::TWorld::supportedSexTypes() const
{
    return {"neutral", "male", "female"};
}


// ------------------------------------------------------------------------- //
Foam::scalarField& Foam::TWorld::constants(const label integrationPtI) const
{
    if (!HETEROGENEOUS_CONSTANTS_.empty())
    {
        return HETEROGENEOUS_CONSTANTS_[integrationPtI];
    }
    return CONSTANTS_;
}


Foam::scalarField Foam::TWorldCell::tissueStates
(
    label tissueFlag, label sex, const dictionary& dict
)
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    TWorldinitConsts
    (
        constants.data(),
        rates.data(),
        states.data(),
        tissueFlag,
        sex,
        dict
    );

    return states;
}


Foam::scalarField Foam::TWorld::constantsForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    TWorldinitConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, sex(), dict()
    );

    ionicModelIO::applyConstantOverrides
    (
        constants,
        TWorldCONSTANTS_NAMES,
        NUM_CONSTANTS,
        dict(),
        type(),
        tissueFlag
    );

    return constants;
}


//  Native voltage units and end-of-step current
// ------------------------------------------------------------------------- //
const Foam::ionicModelFamilyInfo& Foam::TWorld::familyInfo() const
{
    return TWorldFamilyInfo();
}

Foam::scalar Foam::TWorld::finishPoint(label i, scalar tEnd)
{
    scalarField& STATESI = STATES_[i];
    scalarField& ALGEBRAICI = ALGEBRAIC_[i];
    scalarField& RATESI = RATES_[i];

    ::TWorldcomputeVariables
    (
        tEnd,
        constants(i).data(),
        RATESI.data(),
        STATESI.data(),
        ALGEBRAICI.data(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );
    return ALGEBRAICI[Iion_cm];
}


void Foam::TWorld::evaluateIonicCurrent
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

        ::TWorldcomputeVariables
        (
            t,
            constants(integrationPtI).data(),
            R.data(),
            S.data(),
            A.data(),
            solveVmWithinODESolver(),
            stimulusProtocol()
        );

        Im[integrationPtI] = A[Iion_cm];
    }
}

void Foam::TWorld::nativeRates
(
    label i, scalar t, const scalar* y, scalar* dydt
) const
{
    scalarField ALGEBRAIC_TMP(NUM_ALGEBRAIC, 0.0);

    ::TWorldcomputeVariables
    (
        t,
        constants(i).data(),
        dydt,
        const_cast<scalar*>(y),
        ALGEBRAIC_TMP.data(),
        solveVmWithinODESolver(),
        stimulusProtocol()
    );

    if (!solveVmWithinODESolver())
    {
        dydt[v] = activeVmRate();
    }
}

// ------------------------------------------------------------------------- //
//  Writing logic in singleCell and 3D simulations

const char* const* Foam::TWorld::ioStateNames() const
{
    return TWorldSTATES_NAMES;
}

const char* const* Foam::TWorld::ioConstantNames() const
{
    return TWorldCONSTANTS_NAMES;
}

const char* const* Foam::TWorld::ioAlgebraicNames() const
{
    return TWorldALGEBRAIC_NAMES;
}

void Foam::TWorld::sweepCurrent
(
    const word& currentName,
    scalar Vmin,
    scalar Vmax,
    label nPts,
    const fileName& outputFile
) const
{
    const auto& depMap = TWorldDependencyMap();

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

        STATESI[v] = V;

        ::TWorldcomputeVariables
        (
            0.0,                       // VOI
            CONSTANTS_.data(),
            RATESI.data(),
            STATESI.data(),
            ALGI.data(),
            solveVmWithinODESolver(),
            stimulusProtocol()
        );

        ionicModelIO::writeOneSweepRow
        (
            os, V, deps, STATESI, ALGI,
            TWorldSTATES_NAMES, NUM_STATES,
            TWorldALGEBRAIC_NAMES, NUM_ALGEBRAIC,
            RATESI,
            sweepPlanCache
        );
    }
}

Foam::wordList Foam::TWorld::availableSweepCurrents() const
{
    return TWorldDependencyMap().toc();
}

Foam::label Foam::TWorldCell::cellSize(unsigned exchanges) const
{
    static_assert(contraction_TmBlocked + 6 == NUM_STATES, "TWorld layout");
    return contraction_TmBlocked + (requiredSignals(exchanges) ? 0 : 1);
}

void Foam::TWorldCell::initialiseCell(label point, scalar* y, unsigned exchanges) const
{
    for (label j=0; j<contraction_TmBlocked; ++j) y[j] = ionicInitial(point, j);
    if (!requiredSignals(exchanges))
    {
        y[contraction_TmBlocked] = ionicInitial(point, contraction_Ca_TRPN);
    }
}

void Foam::TWorldCell::publishCell
(
    label, const scalar* y, cellSignals& stage
) const
{
    stage[CouplingSignal::CAI] = y[cai];
    stage[CouplingSignal::VM] = y[v];
}

void Foam::TWorldCell::cellRates
(
    label point, scalar t, const scalar* y, scalar* rates,
    const cellOdeInputs& input, cellSignals& stage, unsigned exchanges, cellGate* gates
) const
{
    scalar a[NUM_ALGEBRAIC];
    const bool feedback = requiredSignals(exchanges);
    const scalar native = feedback ? 0 : y[contraction_TmBlocked];
    TWorldcomputeVariables
    (
        (input.useProtocol || input.prescribedVoltage)
      ? t : stimulusIO::localPulseTime(cellPulse(), input.stimulated),
        ionicConstants(point).data(), rates,
        const_cast<scalar*>(y), a, !input.prescribedVoltage, cellPulse(),
        &native, feedback ? &stage.value[int(CouplingSignal::TROPONIN_BINDING_RATE)] : nullptr
    );
    if (input.prescribedVoltage) rates[v] = input.voltageRate;
    if (gates)
    {
        gateCoefficients(cellSize(exchanges), ionicConstants(point).data(), a, gates);
        if (input.prescribedVoltage) gates[v] = {};
    }
    if (!feedback) rates[contraction_TmBlocked] = a[AV_d_contraction_Ca_TRPN];
}

void Foam::TWorld::prepareReaction(label i, scalar volts, cellOdeInputs& input)
{
    input.prescribedVoltage = !solveVmWithinODESolver();
    input.useProtocol = !input.prescribedVoltage;
    if (input.prescribedVoltage)
    {
        STATES_[i][v] = familyInfo().prescribedVm(volts);
    }
}

Foam::scalar Foam::TWorld::reactionCurrent
(
    label i, scalar t, const cellSignals& stage, unsigned exchanges
)
{
    auto* y = STATES_[i].data();
    auto* rates = RATES_[i].data();
    auto* a = ALGEBRAIC_[i].data();
    ::TWorldcomputeVariables
    (
        t, constants(i).data(), rates, y, a, solveVmWithinODESolver(),
        stimulusProtocol(), &y[contraction_Ca_TRPN],
        requiredSignals(exchanges) ? &stage.value[int(CouplingSignal::TROPONIN_BINDING_RATE)] : nullptr
    );
    return a[Iion_cm];
}
