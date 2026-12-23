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

#include "RDQ20MFBatched.H"
#include "addToRunTimeSelectionTable.H"

#include "../RDQ20MF/RDQ20MF.H"
#include "../RDQ20MF/RDQ20MF_2020.H"

#ifdef HAS_CUDA
namespace Foam
{
void launchRDQ20MFMountedRates(const mountedTensionArgs&);
void launchRDQ20MFBatchedKernel
(
    const double* constants,
    int nCells,
    const double* states,
    double* rates,
    double* algebraics
);
}
#endif

namespace Foam
{

defineTypeNameAndDebug(RDQ20MFBatched, 0);
addToRunTimeSelectionTable(activeTensionModel, RDQ20MFBatched, dictionary);


const char* const* RDQ20MFBatched::ioStateNames() const
{
    return RDQ20MFSTATES_NAMES;
}


const char* const* RDQ20MFBatched::ioConstantNames() const
{
    return RDQ20MFCONSTANTS_NAMES;
}


const char* const* RDQ20MFBatched::ioAlgebraicNames() const
{
    return RDQ20MFALGEBRAIC_NAMES;
}


RDQ20MFBatched::RDQ20MFBatched
(
    const dictionary& dict,
    const label num
)
:
    batchedActiveTensionModel(dict, num, NUM_STATES, NUM_ALGEBRAIC),
    CONSTANTS_(NUM_CONSTANTS, 0.0),
    lambdaRate_(num, 0.0),
    maxLambdaRate_(readMaxLambdaRate(dict, "RDQ20MFBatched"))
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

    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        for (label stateI = 0; stateI < NUM_STATES; ++stateI)
        {
            state(cellI, stateI) = protoStates[stateI];
        }
    }
}


void RDQ20MFBatched::evaluate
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
    RDQ20MF::checkDissociation(CONSTANTS_, lambda, i);

    RDQ20MFevaluate
    (
        CONSTANTS_.cdata(), y, rates, algebraic, Cai, lambda, lambdaRate
    );
}


void RDQ20MFBatched::calculateTension
(
    const scalar t,
    const scalar dt,
    const scalarField& lambda,
    scalarField& Ta
)
{
    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        RDQ20MF::checkCalcium(coupledDriveSignal(cellI), "uM", cellI);
        RDQ20MF::checkDissociation(CONSTANTS_, lambda[cellI], cellI);
        lambdaRate_[cellI] = limitStretchRate
        (
            (lambda[cellI] - prevLambda_[cellI])/dt, maxLambdaRate_
        );
        prevLambda_[cellI] = lambda[cellI];
    }

    batchedActiveTensionModel::calculateTension(t, dt, lambda, Ta);
}

void RDQ20MFBatched::evaluateReaction
(
    label i, scalar, const cellOdeInputs&, const cellSignals& stage,
    const scalarUList& y, scalarUList& rates, scalarUList& a
) const
{
    evaluate
    (
        i, y.begin(), rates.begin(), a.begin(),
        scaledDriveSignal(stage[CouplingSignal::CAI]),
        stage[CouplingSignal::STRETCH],
        1000*limitedStretchRate(stage, maxLambdaRate_)
    );
}

void RDQ20MFBatched::acceptReaction
(
    label i, scalar t, const cellOdeInputs& input, const cellSignals& stage
)
{
    RDQ20MF::checkCalcium(stage[CouplingSignal::CAI], "mM", i);
    RDQ20MF::checkDissociation(CONSTANTS_, stage[CouplingSignal::STRETCH], i);
    prevLambda_[i] = stage[CouplingSignal::STRETCH];
    lambdaRate_[i] = 1000*limitedStretchRate(stage, maxLambdaRate_);
    batchedActiveTensionModel::acceptReaction(i, t, input, stage);
}

void RDQ20MFBatched::evaluateHotPathStateForCell
(
    const label cellI,
    const scalar,
    const scalar driveSignal,
    const scalar lambda,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    evaluate
    (
        cellI, stateValues.cdata(), rateValues.begin(),
        algebraicValues.begin(), driveSignal, lambda, lambdaRate_[cellI]
    );
}


#ifdef HAS_CUDA
void RDQ20MFBatched::prepareCUDAInputs
(
    const scalarField& driveSignals,
    const scalarField& lambda
) const
{
    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        algebraic(cellI, AV_Cai) = driveSignals[cellI];
        algebraic(cellI, AV_lambda) = lambda[cellI];
        algebraic(cellI, AV_lambda_rate) = lambdaRate_[cellI];
    }
}


void RDQ20MFBatched::uploadCUDAInputs() const
{
    cuda_.uploadAlgebraicRow
    (
        core_.algebraicsSoAData() + std::size_t(AV_Cai)*nCells_, AV_Cai, nCells_
    );
    cuda_.uploadAlgebraicRow
    (
        core_.algebraicsSoAData() + std::size_t(AV_lambda)*nCells_, AV_lambda, nCells_
    );
    cuda_.uploadAlgebraicRow
    (
        core_.algebraicsSoAData() + std::size_t(AV_lambda_rate)*nCells_,
        AV_lambda_rate, nCells_
    );
}


void RDQ20MFBatched::launchCUDAKernel() const
{
    launchRDQ20MFBatchedKernel
    (
        cuda_.d_constants,
        nCells_,
        cuda_.d_states,
        cuda_.d_rates,
        cuda_.d_algebraics
    );
}


void RDQ20MFBatched::launchMountedRates(mountedTensionArgs args) const
{
    args.stretchRateCap = 1e-3*maxLambdaRate_;
    launchRDQ20MFMountedRates(args);
}


void RDQ20MFBatched::downloadCUDATension(scalarField& Ta) const
{
    cuda_.downloadAlgebraicRow(Ta.data(), AV_Ta, nCells_);
}
#endif

} // End namespace Foam

// ************************************************************************* //
