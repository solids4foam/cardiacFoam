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

#include "RDQ20MF.H"
#include "RDQ20MF_2020.H"
#include "addToRunTimeSelectionTable.H"
#include "error.H"

namespace Foam
{

defineTypeNameAndDebug(RDQ20MF, 0);
addToRunTimeSelectionTable(activeTensionModel, RDQ20MF, dictionary);


const char* const* RDQ20MF::ioConstantNames() const
{
    return RDQ20MFCONSTANTS_NAMES;
}


const char* const* RDQ20MF::ioStateNames() const
{
    return RDQ20MFSTATES_NAMES;
}


const char* const* RDQ20MF::ioAlgebraicNames() const
{
    return RDQ20MFALGEBRAIC_NAMES;
}


RDQ20MF::RDQ20MF
(
    const dictionary& dict,
    const label nIntegrationPoints
)
:
    activeTensionModel(dict, nIntegrationPoints),
    odeSolver_(),
    STATES_(nIntegrationPoints),
    ALGEBRAIC_(nIntegrationPoints),
    RATES_(nIntegrationPoints),
    CONSTANTS_(NUM_CONSTANTS, 0.0),
    maxLambdaRate_(readMaxLambdaRate(dict, "RDQ20MF")),
    currentPoint_(0),
    currentLambda_(1.0),
    currentLambdaRate_(0.0)
{
    scalarField protoStates(NUM_STATES, 0.0);

    RDQ20MFinitConsts(CONSTANTS_.data(), protoStates.data());

    readOverrides
    (
        dict_, "constants", RDQ20MFCONSTANTS_NAMES, NUM_CONSTANTS,
        CONSTANTS_.data()
    );
    readOverrides
    (
        dict_, "initialStates", RDQ20MFSTATES_NAMES, NUM_STATES,
        protoStates.data()
    );

    forAll(STATES_, integrationPtI)
    {
        STATES_.set(integrationPtI, new scalarField(protoStates));
        ALGEBRAIC_.set
        (
            integrationPtI,
            new scalarField(NUM_ALGEBRAIC, 0.0)
        );
        RATES_.set(integrationPtI, new scalarField(NUM_STATES, 0.0));
    }

    odeSolver_ = cellIntegrator::New(*this, dict_.subDict("ODESolver"));
}


void RDQ20MF::checkDissociation
(
    const scalarField& constants,
    const scalar lambda,
    const label i
)
{
    if (RDQ20MFdissociation(constants.cdata(), lambda) <= 0)
    {
        FatalErrorInFunction
            << "The calcium dissociation constant of RDQ20MF is not positive "
            << "at fibre stretch " << lambda << ", integration point " << i
            << ". The model holds for stretches below "
            << (2.15 - constants[AC_Kd0]/constants[AC_alphaKd])
              /constants[AC_SL0]
            << '.' << exit(FatalError);
    }
}


void RDQ20MF::checkCalcium(const scalar Cai, const word& unit, const label i)
{
    if (Cai < 0)
    {
        FatalErrorInFunction
            << "RDQ20MF requires a non-negative Ca_i, got " << Cai
            << ' ' << unit << " at integration point " << i << '.'
            << exit(FatalError);
    }
}


void RDQ20MF::evaluate
(
    const label i,
    const scalar* y,
    scalar* rates,
    scalar* algebraic,
    const scalar Cai,
    const scalar lambda,
    const scalar lambdaRate
) const
{
    checkDissociation(CONSTANTS_, lambda, i);

    RDQ20MFevaluate
    (
        CONSTANTS_.cdata(), y, rates, algebraic, Cai, lambda, lambdaRate
    );
}


activeTensionModel::Requirements RDQ20MF::requirements() const
{
    Requirements requirements;
    requirements.needCai = true;
    requirements.needsLambda = true;
    return requirements;
}


void RDQ20MF::cellRates
(
    label i, scalar, const scalar* y, scalar* rates, const cellOdeInputs&,
    cellSignals& stage, unsigned
) const
{
    scalar a[NUM_ALGEBRAIC] = {};
    evaluate
    (
        i, y, rates, a, scaledDriveSignal(stage[CouplingSignal::CAI]),
        stage[CouplingSignal::STRETCH],
        1000*limitedStretchRate(stage, maxLambdaRate_)
    );
    for (label stateI = 0; stateI < NUM_STATES; ++stateI)
    {
        rates[stateI] /= 1000;
    }
    stage[CouplingSignal::ACTIVE_TENSION] = a[AV_Ta];
    stage[CouplingSignal::TROPONIN_BINDING_RATE] =
        a[AV_boundTroponin_rate]/1000;
}


void RDQ20MF::acceptReaction
(
    label i, scalar, const cellOdeInputs&, const cellSignals& stage
)
{
    checkCalcium(stage[CouplingSignal::CAI], "mM", i);
    prevLambda_[i] = stage[CouplingSignal::STRETCH];
    evaluate
    (
        i, STATES_[i].cdata(), RATES_[i].data(), ALGEBRAIC_[i].data(),
        scaledDriveSignal(stage[CouplingSignal::CAI]),
        stage[CouplingSignal::STRETCH],
        1000*limitedStretchRate(stage, maxLambdaRate_)
    );
}


void RDQ20MF::derivatives
(
    const scalar,
    const scalarField& y,
    scalarField& dydt
) const
{
    scalar a[NUM_ALGEBRAIC] = {};
    evaluate
    (
        currentPoint_, y.cdata(), dydt.data(), a, currentDriveSignal_,
        currentLambda_, currentLambdaRate_
    );
}


void RDQ20MF::jacobian
(
    const scalar,
    const scalarField&,
    scalarField&,
    scalarSquareMatrix&
) const
{
    notImplemented
    (
        "RDQ20MF::jacobian: use an explicit ODE solver (for example RKF45)"
    );
}


void RDQ20MF::solveAtPoint
(
    const label i,
    const scalar driveVal,
    const scalar lambda,
    scalar& Ta
)
{
    checkCalcium(driveVal, "uM", i);

    currentPoint_ = i;
    currentDriveSignal_ = driveVal;
    currentLambda_ = lambda;
    currentLambdaRate_ = limitStretchRate
    (
        (lambda - prevLambda_[i])/currentDt_, maxLambdaRate_
    );
    prevLambda_[i] = lambda;

    const scalar tStart = scaledTime(currentT_);
    const scalar tEnd = scaledTime(currentT_ + currentDt_);
    scalar step = scaledTime(currentDt_);
    odeSolver_->solve(tStart, tEnd, STATES_[i], step);

    evaluate
    (
        i, STATES_[i].cdata(), RATES_[i].data(), ALGEBRAIC_[i].data(),
        driveVal, lambda, currentLambdaRate_
    );

    Ta = ALGEBRAIC_[i][AV_Ta];
}


bool RDQ20MF::readRestartState(const fvMesh& mesh)
{
    return readStateFile(mesh, STATES_);
}


void RDQ20MF::refreshRestartState
(
    const fvMesh&,
    const scalarField& lambda
)
{
    forAll(STATES_, i)
    {
        evaluate
        (
            i, STATES_[i].cdata(), RATES_[i].data(), ALGEBRAIC_[i].data(),
            coupledDriveSignal(i), lambda[i], 0.0
        );
    }
}


void RDQ20MF::writeRestartState(const fvMesh& mesh) const
{
    writeStateFile(mesh, STATES_);
}


bool RDQ20MF::restartTension(scalarField& Ta) const
{
    if (Ta.size() != ALGEBRAIC_.size())
    {
        return false;
    }

    forAll(Ta, integrationPtI)
    {
        Ta[integrationPtI] = ALGEBRAIC_[integrationPtI][AV_Ta];
    }
    return true;
}

} // End namespace Foam

// ************************************************************************* //
