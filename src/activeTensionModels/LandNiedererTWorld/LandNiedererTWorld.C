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

#include "LandNiedererTWorld.H"
#include "addToRunTimeSelectionTable.H"
#include "error.H"

#include "LandNiedererTWorld_2025.H"

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * //

defineTypeNameAndDebug(LandNiedererTWorld, 0);

addToRunTimeSelectionTable
(
    activeTensionModel,
    LandNiedererTWorld,
    dictionary
);

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

const char* const* LandNiedererTWorld::ioConstantNames() const
{
    return LandNiedererTWorldCONSTANTS_NAMES;
}

const char* const* LandNiedererTWorld::ioStateNames() const
{
    return LandNiedererTWorldSTATES_NAMES;
}

const char* const* LandNiedererTWorld::ioAlgebraicNames() const
{
    return LandNiedererTWorldALGEBRAIC_NAMES;
}


bool LandNiedererTWorld::readRestartState(const fvMesh& mesh)
{
    return readStateFile(mesh, STATES_);
}


void LandNiedererTWorld::refreshRestartState
(
    const fvMesh& mesh,
    const scalarField& lambda
)
{
    const scalar t = scaledTime(mesh.time().value());

    forAll(STATES_, integrationPtI)
    {
        const scalar driveVal = coupledDriveSignal(integrationPtI);

        currentDriveSignal_ = driveVal;
        currentLambda_ = lambda[integrationPtI];
        currentLambdaRate_ = 0.0;
        ALGEBRAIC_[integrationPtI][AV_Cai] = driveVal;
        ALGEBRAIC_[integrationPtI][AV_lambda] = lambda[integrationPtI];
        ALGEBRAIC_[integrationPtI][AV_lambda_rate] = 0.0;

        LandNiedererTWorld2025computeVariables
        (
            t,
            CONSTANTS_.data(),
            RATES_[integrationPtI].data(),
            STATES_[integrationPtI].data(),
            ALGEBRAIC_[integrationPtI].data()
        );
    }
}


void LandNiedererTWorld::writeRestartState(const fvMesh& mesh) const
{
    writeStateFile(mesh, STATES_);
}


bool LandNiedererTWorld::restartTension(scalarField& Ta) const
{
    if (Ta.size() != ALGEBRAIC_.size())
    {
        FatalErrorInFunction
            << "Restart tension size mismatch"
            << exit(FatalError);
    }

    forAll(Ta, integrationPtI)
    {
        Ta[integrationPtI] = ALGEBRAIC_[integrationPtI][AV_Ta];
    }

    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * //

LandNiedererTWorld::LandNiedererTWorld
(
    const dictionary& dict,
    const label nIntegrationPoints
)
:
    activeTensionModel(dict, nIntegrationPoints),
    STATES_(nIntegrationPoints),
    ALGEBRAIC_(nIntegrationPoints),
    RATES_(nIntegrationPoints),
    CONSTANTS_(NUM_CONSTANTS, 0.0),
    maxLambdaRate_(readMaxLambdaRate(dict, "LandNiedererTWorld")),
    currentLambda_(1.0),
    currentLambdaRate_(0.0)
{
    // Initialise shared constants and prototype state values
    scalarField protoStates(NUM_STATES, 0.0);
    scalarField protoRates(NUM_STATES, 0.0);

    LandNiedererTWorld2025initConsts
    (
        CONSTANTS_.data(),
        protoRates.data(),
        protoStates.data()
    );

    if
    (
        readOverrides
        (
            dict, "constants", LandNiedererTWorldCONSTANTS_NAMES,
            NUM_CONSTANTS, CONSTANTS_.data()
        )
    )
    {
        LandNiedererTWorld2025deriveConstants(CONSTANTS_.data());
    }
    readOverrides
    (
        dict, "initialStates", LandNiedererTWorldSTATES_NAMES, NUM_STATES,
        protoStates.data()
    );

    // Allocate and initialise per-integration-point storage
    forAll(STATES_, i)
    {
        STATES_.set(i, new scalarField(protoStates));
        ALGEBRAIC_.set(i, new scalarField(NUM_ALGEBRAIC, 0.0));
        RATES_.set(i, new scalarField(NUM_STATES, 0.0));
    }

}

// Joint integration constructs only the assembled solver.
cellIntegrator& LandNiedererTWorld::standaloneSolver()
{
    if (!odeSolver_)
    {
        odeSolver_ = cellIntegrator::New
        (
            *this, cellIntegrationPlan::adaptiveSettings(dict_)
        );
    }
    return odeSolver_();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

activeTensionModel::Requirements LandNiedererTWorld::requirements() const
{
    Requirements req;
    req.needCai     = true;
    req.needVm      = false;
    req.needsLambda = true;
    return req;
}


label LandNiedererTWorld::nEqns() const
{
    return NUM_STATES;
}


void LandNiedererTWorld::derivatives
(
    const scalar /*t*/,
    const scalarField& y,
    scalarField& dydt
) const
{
    // Temporary algebraic storage for this sub-step
    scalarField ALGEBRAIC_TMP(NUM_ALGEBRAIC, 0.0);

    // Inject drive signal and stretch into temporary algebraics
    ALGEBRAIC_TMP[AV_Cai]         = currentDriveSignal_;  // [Ca2+]_i, mM
    ALGEBRAIC_TMP[AV_lambda]      = currentLambda_;
    ALGEBRAIC_TMP[AV_lambda_rate] = currentLambdaRate_ * 1e-3; // convert s^-1 to ms^-1

    // Compute algebraics and rates (writes into dydt via RATES argument)
    LandNiedererTWorld2025computeVariables
    (
        0.0,
        CONSTANTS_.data(),
        dydt.data(),
        const_cast<double*>(y.cdata()),  // y is read-only within computeVariables
        ALGEBRAIC_TMP.data()
    );
}

void LandNiedererTWorld::jacobian
(
    const scalar,
    const scalarField&,
    scalarField&,
    scalarSquareMatrix&
) const
{
    notImplemented
    (
        "LandNiedererTWorld::jacobian — use an explicit ODE solver (e.g. RK45)"
    );
}


void LandNiedererTWorld::solveAtPoint
(
    label i,
    scalar driveVal,
    scalar lambda,
    scalar& Ta
)
{
    scalar lambda_rate = 0.0;

    if (currentDt_ > SMALL)
    {
        lambda_rate = limitStretchRate
        (
            (lambda - prevLambda_[i]) / currentDt_, maxLambdaRate_
        );
    }

    prevLambda_[i] = lambda;

    currentDriveSignal_ = driveVal;   // [Ca2+]_i in mM
    currentLambda_      = lambda;
    currentLambdaRate_  = lambda_rate;

    scalarField& ALGEBRAIC_i = ALGEBRAIC_[i];
    ALGEBRAIC_i[AV_Cai]         = driveVal;
    ALGEBRAIC_i[AV_lambda]      = lambda;
    ALGEBRAIC_i[AV_lambda_rate] = lambda_rate * 1e-3; // s^-1 to ms^-1

    scalarField& STATES_i = STATES_[i];

    // The contraction subsystem is formulated in ms
    const scalar tStart = scaledTime(currentT_);
    const scalar tEnd   = scaledTime(currentT_ + currentDt_);
    scalar step         = scaledTime(currentDt_);

    standaloneSolver().solve(tStart, tEnd, STATES_i, step);

    LandNiedererTWorld2025computeVariables
    (
        tEnd,
        CONSTANTS_.data(),
        RATES_[i].data(),
        STATES_i.data(),
        ALGEBRAIC_i.data()
    );

    Ta = ALGEBRAIC_i[AV_Ta];
}

} // End namespace Foam

// ************************************************************************* //

Foam::label Foam::LandTWorldCell::cellSize(unsigned) const
{
    return NUM_STATES;
}

void Foam::LandTWorldCell::initialiseCell(label point, scalar* y, unsigned) const
{
    for (label j=0; j<NUM_STATES; ++j) y[j] = tensionInitial(point, j);
}

void Foam::LandTWorldCell::cellRates
(
    label, scalar t, const scalar* y, scalar* rates,
    const cellOdeInputs& input, cellSignals& stage, unsigned, cellGate*
) const
{
    scalar a[NUM_ALGEBRAIC] = {};
    a[AV_Cai] = stage[CouplingSignal::CAI];
    a[AV_lambda] = stage[CouplingSignal::STRETCH];
    a[AV_lambda_rate] = limitedStretchRate(stage);
    LandNiedererTWorld2025computeVariables
    (
        t, tensionConstants().data(), rates, const_cast<scalar*>(y), a
    );
    stage[CouplingSignal::TROPONIN_BINDING_RATE] = rates[Ca_TRPN];
    stage[CouplingSignal::ACTIVE_TENSION] = a[AV_Ta];
}

void Foam::LandNiedererTWorld::acceptReaction
(
    label i, scalar t, const cellOdeInputs& input, const cellSignals& stage
)
{
    prevLambda_[i] = stage[CouplingSignal::STRETCH];
    auto* a = ALGEBRAIC_[i].data();
    auto* rates = RATES_[i].data();
    auto* y = STATES_[i].data();
    a[AV_Cai] = stage[CouplingSignal::CAI];
    a[AV_lambda] = stage[CouplingSignal::STRETCH];
    a[AV_lambda_rate] = limitedStretchRate(stage);
    LandNiedererTWorld2025computeVariables(t, CONSTANTS_.data(), rates, y, a);
}
