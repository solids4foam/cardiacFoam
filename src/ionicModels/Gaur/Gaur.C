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

#include "Gaur.H"
#include "Gaur_2021.H"
#include "HashTable.H"
#include "addToRunTimeSelectionTable.H"
#include "ionicModel.H"
#include "ionicModelIO.H"
#include "stimulusIO.H"
#include "volFields.H"

#include <math.h>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(Gaur, 0);
    addToRunTimeSelectionTable
    (
        ionicModel, Gaur, dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

namespace Foam
{
    const ionicModelFamilyInfo& GaurFamilyInfo()
    {
        static const ionicModelFamilyInfo info = []()
        {
            ionicModelFamilyInfo i
            {
                NUM_CONSTANTS,
                NUM_STATES,
                NUM_ALGEBRAIC,
                GaurCONSTANTS_NAMES,
                GaurSTATES_NAMES,
                GaurALGEBRAIC_NAMES,
                cell_v,
                cai
            };
            // Calcium signal: volume average of the t-tubular (cai) and
            // non-t-tubular (cai2) regions
            i.calcium2StateI = cai2;
            i.calcium1FractionI = AC_vmyo1frac;
            // Troponin capacity of each region, for troponin feedback
            i.troponinCapacityI = AC_trpnmax;
            return i;
        }();
        return info;
    }
}

Foam::Gaur::Gaur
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

        GaurinitConsts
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

Foam::Gaur::~Gaur()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::List<Foam::word> Foam::Gaur::supportedTissueTypes() const
{
    return {"myocyte"};
}


Foam::scalarField& Foam::Gaur::constants(const label integrationPtI) const
{
    if (!HETEROGENEOUS_CONSTANTS_.empty())
    {
        return HETEROGENEOUS_CONSTANTS_[integrationPtI];
    }
    return CONSTANTS_;
}


Foam::scalarField Foam::Gaur::constantsForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    // Note: unlike ToRORd_dynCl, Gaur's CellML core (GaurinitConsts) does
    // not branch on tissueFlag at all -- it always returns the same bulk
    // porcine-fitted baseline. All endo/M/epi (or any namedRegions) tissue
    // differentiation for Gaur comes entirely from ionicConstantOverrides,
    // applied below.
    GaurinitConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, dict()
    );

    ionicModelIO::applyConstantOverrides
    (
        constants, GaurCONSTANTS_NAMES, NUM_CONSTANTS, dict(), type(),
        tissueFlag
    );

    return constants;
}


Foam::scalarField Foam::Gaur::initialStatesForTissue
(
    const label tissueFlag
) const
{
    scalarField constants(NUM_CONSTANTS, 0.0);
    scalarField rates(NUM_STATES, 0.0);
    scalarField states(NUM_STATES, 0.0);

    // See the note in constantsForTissue() above: tissueFlag is unused by
    // GaurinitConsts, so these initial states are identical regardless of
    // tissueFlag.
    GaurinitConsts
    (
        constants.data(), rates.data(), states.data(), tissueFlag, dict()
    );

    return states;
}


// ------------------------------------------------------------------------- //
//  Native voltage units and end-of-step current
// ------------------------------------------------------------------------- //
const Foam::ionicModelFamilyInfo& Foam::Gaur::familyInfo() const
{
    return GaurFamilyInfo();
}

Foam::scalar Foam::Gaur::finishPoint(label i, scalar tEnd)
{
    scalarField& STATESI = STATES_[i];
    scalarField& ALGEBRAICI = ALGEBRAIC_[i];
    scalarField& RATESI = RATES_[i];

    ::GaurcomputeVariables
    (
        tEnd,
        constants(i).data(),
        RATESI.data(),
        STATESI.data(),
        ALGEBRAICI.data(),
        solveVmWithinODESolver(),
        stimulusProtocol(),
        troponinBindingRate()
    );
    return ALGEBRAICI[Iion_cm];
}


void Foam::Gaur::evaluateIonicCurrent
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

        ::GaurcomputeVariables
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

void Foam::Gaur::nativeRates
(
    label i, scalar t, const scalar* y, scalar* dydt
) const
{
    scalarField ALGEBRAIC_TMP(NUM_ALGEBRAIC, 0.0);

    ::GaurcomputeVariables
    (
        t,
        constants(i).data(),
        dydt,
        const_cast<scalar*>(y),
        ALGEBRAIC_TMP.data(),
        solveVmWithinODESolver(),
        stimulusProtocol(),
        troponinBindingRate()
    );

    if (!solveVmWithinODESolver())
    {
        dydt[cell_v] = activeVmRate();
    }
}

// ------------------------------------------------------------------------- //
//  Writing logic in singleCell and 3D simulations

const char* const* Foam::Gaur::ioStateNames() const
{
    return GaurSTATES_NAMES;
}

const char* const* Foam::Gaur::ioConstantNames() const
{
    return GaurCONSTANTS_NAMES;
}

const char* const* Foam::Gaur::ioAlgebraicNames() const
{
    return GaurALGEBRAIC_NAMES;
}

void Foam::Gaur::sweepCurrent
(
    const word& currentName,
    scalar Vmin,
    scalar Vmax,
    label nPts,
    const fileName& outputFile
) const
{
    const auto& depMap = GaurDependencyMap();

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

        ::GaurcomputeVariables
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
            GaurSTATES_NAMES, NUM_STATES,
            GaurALGEBRAIC_NAMES, NUM_ALGEBRAIC,
            RATESI,
            sweepPlanCache
        );
    }
}

Foam::wordList Foam::Gaur::availableSweepCurrents() const
{
    return GaurDependencyMap().toc();
}
