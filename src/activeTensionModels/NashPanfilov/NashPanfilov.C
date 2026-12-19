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

#include "NashPanfilov.H"
#include "NashPanfilov_2004.H"
#include "addToRunTimeSelectionTable.H"
#include "word.H"

#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(NashPanfilov, 0);
    addToRunTimeSelectionTable(activeTensionModel, NashPanfilov, dictionary);
}


// * * * * * * * * * * * * * * * * io* hooks  * * * * * * * * * * * * * * * //

const char* const* Foam::NashPanfilov::ioStateNames() const
{
    return NashPanfilovSTATES_NAMES;
}

const char* const* Foam::NashPanfilov::ioConstantNames() const
{
    return NashPanfilovCONSTANTS_NAMES;
}

const char* const* Foam::NashPanfilov::ioAlgebraicNames() const
{
    return NashPanfilovALGEBRAIC_NAMES;
}

void Foam::NashPanfilov::refreshRestartState(const fvMesh& mesh)
{
    forAll(STATES_, i)
    {
        scalarField& rates = RATES_[i];
        scalarField& algebraic = ALGEBRAIC_[i];
        const scalar drive = coupledDriveSignal(i);
        scalar u =
            (drive - CONSTANTS_[AC_Vr])
          / (CONSTANTS_[AC_Vp] - CONSTANTS_[AC_Vr]);
        u = max(scalar(0.0), min(u, scalar(1.0)));
        algebraic[AV_u] = u;
        NashPanfilovcomputeVariables
        (
            scaledTime(mesh.time().value()),
            CONSTANTS_.data(),
            rates.data(),
            STATES_[i].data(),
            algebraic.data()
        );
    }
}

bool Foam::NashPanfilov::restartTension(scalarField& Ta) const
{
    if (Ta.size() != STATES_.size())
    {
        return false;
    }
    forAll(Ta, i)
    {
        Ta[i] = STATES_[i][::Ta];
    }
    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::NashPanfilov::NashPanfilov
(
    const dictionary& dict,
    const label num
)
:
    activeTensionModel(dict, num),
    ODESystem(),
    STATES_(num),
    ALGEBRAIC_(num),
    RATES_(num),
    CONSTANTS_(NUM_CONSTANTS, 0.0)
{
    const word requestedSignal =
        dict_.lookupOrDefault<word>("couplingSignal", "Vm");

    if (!(requestedSignal == "Vm" || requestedSignal == "vm"))
    {
        FatalErrorInFunction
            << "Unknown NashPanfilov 'couplingSignal' value: "
            << requestedSignal << nl
            << "Valid option is: Vm."
            << abort(FatalError);
    }

    Info<< nl << "Initialize NashPanfilov constants:" << nl;
    Info<< "NashPanfilov couplingSignal: Vm" << nl;

    scalarField protoStates(NUM_STATES, 0.0);
    scalarField protoRates(NUM_STATES, 0.0);

    NashPanfilovinitConsts
    (
        CONSTANTS_.data(),
        protoRates.data(),
        protoStates.data()
    );

    if (dict.found("constants"))
    {
        const dictionary& cDict = dict.subDict("constants");
        for (label k = 0; k < NUM_CONSTANTS; ++k)
        {
            const word name(NashPanfilovCONSTANTS_NAMES[k]);
            if (cDict.found(name))
            {
                CONSTANTS_[k] = cDict.get<scalar>(name);
            }
        }
    }

    if (dict.found("initialStates"))
    {
        const dictionary& sDict = dict.subDict("initialStates");
        for (label k = 0; k < NUM_STATES; ++k)
        {
            const word name(NashPanfilovSTATES_NAMES[k]);
            if (sDict.found(name))
            {
                protoStates[k] = sDict.get<scalar>(name);
            }
        }
    }

    forAll(STATES_, integrationPtI)
    {
        STATES_.set(integrationPtI,    new scalarField(protoStates));
        ALGEBRAIC_.set(integrationPtI, new scalarField(NUM_ALGEBRAIC, 0.0));
        RATES_.set(integrationPtI,     new scalarField(NUM_STATES,    0.0));
    }
    Info<< CONSTANTS_ << nl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::NashPanfilov::solveAtPoint
(
    const label i,
    const scalar driveVal,
    const scalar /*lambda*/,
    scalar& Ta
)
{
    scalarField& STATESI    = STATES_[i];
    scalarField& ALGEBRAICI = ALGEBRAIC_[i];
    scalarField& RATESI     = RATES_[i];

    scalar& Ta_i = STATESI[::Ta];

    // Map Vm (mV) to normalized activation variable u in [0,1].
    scalar uSignal =
        (driveVal - CONSTANTS_[AC_Vr])
      / (CONSTANTS_[AC_Vp] - CONSTANTS_[AC_Vr]);

    uSignal = max(scalar(0.0), min(uSignal, scalar(1.0)));

    ALGEBRAICI[::AV_u] = uSignal;

    // Nash-Panfilov ODE was derived in the same normalized time used by
    // Aliev-Panfilov (t* = t_ms / 12.9), so convert OpenFOAM seconds first.
    const scalar tStart = scaledTime(currentT_);
    const scalar tEnd   = scaledTime(currentT_ + currentDt_);
    scalar step         = scaledTime(currentDt_);

    if (!odeSolver_)
    {
        odeSolver_ = cellIntegrator::New
        (
            *this, cellIntegrationPlan::adaptiveSettings(dict_)
        );
    }
    odeSolver_->solve(tStart, tEnd, STATESI, step);

    NashPanfilovcomputeVariables
    (
        tEnd,
        CONSTANTS_.data(),
        RATESI.data(),
        STATESI.data(),
        ALGEBRAICI.data()
    );

    Ta = Ta_i;

    if (!debugPrintedNames().empty() && i == 0)
    {
        debugPrintFields(i, tStart, tEnd, step);
    }
}


void Foam::NashPanfilov::derivatives
(
    const scalar t,
    const scalarField& y,
    scalarField& dydt
) const
{
    scalarField ALGEBRAIC_TMP(NUM_ALGEBRAIC, 0.0);
    scalar uSignal =
        (currentDriveSignal_ - CONSTANTS_[AC_Vr])
      / (CONSTANTS_[AC_Vp] - CONSTANTS_[AC_Vr]);

    uSignal = max(scalar(0.0), min(uSignal, scalar(1.0)));
    ALGEBRAIC_TMP[::AV_u] = uSignal;

    NashPanfilovcomputeVariables
    (
        t,
        CONSTANTS_.data(),
        dydt.data(),
        const_cast<scalarField&>(y).data(),
        ALGEBRAIC_TMP.data()
    );
}


void Foam::NashPanfilov::cellRates
(
    label, scalar t, const scalar* y, scalar* rates, const cellOdeInputs&,
    cellSignals& stage, unsigned, cellGate*
) const
{
    scalar algebraic[NUM_ALGEBRAIC] = {};
    algebraic[::AV_u] = clamp
    (
        (stage[CouplingSignal::VM]-CONSTANTS_[AC_Vr])/(CONSTANTS_[AC_Vp]-CONSTANTS_[AC_Vr]),
        scalar(0), scalar(1)
    );
    const scalar nativePerMs = timeScaleFactor()/1000;
    NashPanfilovcomputeVariables
    (
        t*nativePerMs, CONSTANTS_.data(), rates, const_cast<scalar*>(y), algebraic
    );
    rates[::Ta] *= nativePerMs;
}


void Foam::NashPanfilov::jacobian
(
    const scalar,
    const scalarField&,
    scalarField&,
    scalarSquareMatrix&
) const
{
    notImplemented("Foam::NashPanfilov::jacobian(...)");
}

// ************************************************************************* //

void Foam::NashPanfilov::acceptReaction
(
    label i, scalar t, const cellOdeInputs&, const cellSignals& stage
)
{
    auto& a = ALGEBRAIC_[i];
    a[::AV_u] = clamp
    (
        (stage[CouplingSignal::VM]-CONSTANTS_[AC_Vr])/(CONSTANTS_[AC_Vp]-CONSTANTS_[AC_Vr]),
        scalar(0), scalar(1)
    );
    NashPanfilovcomputeVariables
    (
        t*timeScaleFactor()/1000, CONSTANTS_.data(), RATES_[i].data(),
        STATES_[i].data(), a.data()
    );
}
