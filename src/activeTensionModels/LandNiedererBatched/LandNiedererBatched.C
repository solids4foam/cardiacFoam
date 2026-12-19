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

#include <limits>
#include "LandNiedererBatched.H"
#include "addToRunTimeSelectionTable.H"
#include "fvcGrad.H"
#include "restartStateIO.H"

#include "../LandNiederer/LandNiederer_2017.H"

#include <cmath>
#include <fstream>

#ifdef HAS_CUDA
namespace Foam
{
void launchLandNiedererBatchedKernel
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

defineTypeNameAndDebug(LandNiedererBatched, 0);
addToRunTimeSelectionTable(activeTensionModel, LandNiedererBatched, dictionary);


const char* const* LandNiedererBatched::ioStateNames() const
{
    return LandNiedererSTATES_NAMES;
}


const char* const* LandNiedererBatched::ioConstantNames() const
{
    return LandNiedererCONSTANTS_NAMES;
}


const char* const* LandNiedererBatched::ioAlgebraicNames() const
{
    return LandNiedererALGEBRAIC_NAMES;
}


void LandNiedererBatched::updateDerivedConstants()
{
    CONSTANTS_[AC_k_ws] = 0.004 * CONSTANTS_[AC_mu];
    CONSTANTS_[AC_k_uw] = 0.026 * CONSTANTS_[AC_nu];

    CONSTANTS_[AC_cdw] =
        CONSTANTS_[AC_phi]
      * CONSTANTS_[AC_k_uw]
      * (1.0 - CONSTANTS_[AC_dr])
      * (1.0 - CONSTANTS_[AC_wfrac])
      / ((1.0 - CONSTANTS_[AC_dr]) * CONSTANTS_[AC_wfrac]);

    CONSTANTS_[AC_cds] =
        CONSTANTS_[AC_phi]
      * CONSTANTS_[AC_k_ws]
      * (1.0 - CONSTANTS_[AC_dr])
      * CONSTANTS_[AC_wfrac]
      / CONSTANTS_[AC_dr];

    CONSTANTS_[AC_k_wu] =
        CONSTANTS_[AC_k_uw]
      * (1.0 / CONSTANTS_[AC_wfrac] - 1.0)
      - CONSTANTS_[AC_k_ws];

    CONSTANTS_[AC_k_su] =
        CONSTANTS_[AC_k_ws]
      * (1.0 / CONSTANTS_[AC_dr] - 1.0)
      * CONSTANTS_[AC_wfrac];

    CONSTANTS_[AC_A] =
        (0.25 * CONSTANTS_[AC_TOT_A])
      / ((1.0 - CONSTANTS_[AC_dr]) * CONSTANTS_[AC_wfrac]
         + CONSTANTS_[AC_dr])
      * (CONSTANTS_[AC_dr] / 0.25);

    CONSTANTS_[AC_XSSS] = CONSTANTS_[AC_dr] * 0.5;
    CONSTANTS_[AC_XWSS] =
        (1.0 - CONSTANTS_[AC_dr]) * CONSTANTS_[AC_wfrac] * 0.5;

    CONSTANTS_[AC_ktm_block] =
        CONSTANTS_[AC_ktm_unblock]
      * std::pow(CONSTANTS_[AC_perm50], CONSTANTS_[AC_nperm])
      * 0.5
      / (0.5 - CONSTANTS_[AC_XSSS] - CONSTANTS_[AC_XWSS]);
}


LandNiedererBatched::LandNiedererBatched
(
    const dictionary& dict,
    const label num
)
:
    batchedActiveTensionModel(dict, num, NUM_STATES, NUM_ALGEBRAIC),
    CONSTANTS_(NUM_CONSTANTS, 0.0),
    prevLambda_(num, 1.0),
    lambdaRate_(num, 0.0),
    maxLambdaRate_(dict.lookupOrDefault<scalar>("maxLambdaRate", 20.0)),
    restartTa_(num, 0.0)
{
    if (maxLambdaRate_ <= 0.0)
    {
        FatalErrorInFunction
            << "LandNiedererBatched maxLambdaRate must be positive, got "
            << maxLambdaRate_ << exit(FatalError);
    }

    const word requestedSignal = dict_.lookupOrDefault<word>("couplingSignal", "Cai");
    if (!(requestedSignal == "Cai" || requestedSignal == "cai"))
    {
        FatalErrorInFunction
            << "Unknown LandNiedererBatched 'couplingSignal' value: "
            << requestedSignal << nl << "Valid option is: Cai."
            << exit(FatalError);
    }

    scalarField protoStates(NUM_STATES, 0.0);
    scalarField protoRates(NUM_STATES, 0.0);
    LandNiederer2017initConsts
    (
        CONSTANTS_.data(),
        protoRates.data(),
        protoStates.data()
    );

    if (dict_.found("constants"))
    {
        const dictionary& constants = dict_.subDict("constants");
        for (label constantI = 0; constantI < NUM_CONSTANTS; ++constantI)
        {
            const word name(LandNiedererCONSTANTS_NAMES[constantI]);
            if (constants.found(name))
            {
                CONSTANTS_[constantI] = constants.get<scalar>(name);
            }
        }
        updateDerivedConstants();
    }

    if (dict_.found("initialStates"))
    {
        const dictionary& initialStates = dict_.subDict("initialStates");
        for (label stateI = 0; stateI < NUM_STATES; ++stateI)
        {
            const word name(LandNiedererSTATES_NAMES[stateI]);
            if (initialStates.found(name))
            {
                protoStates[stateI] = initialStates.get<scalar>(name);
            }
        }
    }

    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        for (label stateI = 0; stateI < NUM_STATES; ++stateI)
        {
            state(cellI, stateI) = protoStates[stateI];
        }
    }
}


void LandNiedererBatched::calculateTension
(
    const scalar t,
    const scalar dt,
    const scalarField& lambda,
    scalarField& Ta
)
{
    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        lambdaRate_[cellI] =
            dt > SMALL ? (lambda[cellI] - prevLambda_[cellI])/dt : 0.0;
        lambdaRate_[cellI] = max
        (
            min(lambdaRate_[cellI], maxLambdaRate_), -maxLambdaRate_
        );
        prevLambda_[cellI] = lambda[cellI];
    }

    batchedActiveTensionModel::calculateTension(t, dt, lambda, Ta);
}

void LandNiedererBatched::checkpointCouplingState()
{
    checkpointBatchedCouplingState();
    couplingPrevLambda_ = prevLambda_;
}

void LandNiedererBatched::restoreCouplingState()
{
    restoreBatchedCouplingState();
    prevLambda_ = couplingPrevLambda_;
}


void LandNiedererBatched::evaluateReaction
(
    label, scalar t, const cellOdeInputs& input, const cellSignals& stage,
    const scalarUList& y, scalarUList& rates, scalarUList& a
) const
{
    LandNiederer2017evaluate
    (
        t, CONSTANTS_.data(), y.begin(), rates.begin(), a.begin(),
        scaledDriveSignal(stage[CouplingSignal::CAI]), stage[CouplingSignal::STRETCH], limitedStretchRate(stage)
    );
}

void LandNiedererBatched::acceptReaction
(
    label i, scalar t, const cellOdeInputs& input, const cellSignals& stage
)
{
    prevLambda_[i] = stage[CouplingSignal::STRETCH];
    lambdaRate_[i] = 1000*limitedStretchRate(stage);
    batchedActiveTensionModel::acceptReaction(i, t, input, stage);
}

void LandNiedererBatched::evaluateHotPathStateForCell
(
    const label cellI,
    const scalar modelTime,
    const scalar driveSignal,
    const scalar lambda,
    const scalarUList& stateValues,
    scalarUList& rateValues,
    scalarUList& algebraicValues
) const
{
    algebraicValues[AV_Cai] = driveSignal;
    algebraicValues[AV_lambda] = lambda;
    algebraicValues[AV_lambda_rate] = lambdaRate_[cellI] * 1.0e-3;

    LandNiederer2017computeVariables
    (
        modelTime,
        CONSTANTS_.data(),
        rateValues.begin(),
        const_cast<scalar*>(stateValues.begin()),
        algebraicValues.begin()
    );
}


#ifdef HAS_CUDA
void LandNiedererBatched::prepareCUDAInputs
(
    const scalarField& driveSignals,
    const scalarField& lambda
) const
{
    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        algebraic(cellI, AV_Cai) = driveSignals[cellI];
        algebraic(cellI, AV_lambda) = lambda[cellI];
        // Keep persistent CUDA inputs in model units for every RHS evaluation.
        algebraic(cellI, AV_lambda_rate) = lambdaRate_[cellI] * 1.0e-3;
    }
}


void LandNiedererBatched::uploadCUDAInputs() const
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


void LandNiedererBatched::launchCUDAKernel() const
{
    const auto cells = deviceCells();
    launchLandNiedererBatchedKernel
    (
        cuda_.d_constants,
        cells.count,
        cells.states,
        cells.rates,
        cells.algebraics
    );
}


void LandNiedererBatched::downloadCUDATension(scalarField& Ta) const
{
    cuda_.downloadAlgebraicRow(Ta.data(), AV_Ta, nCells_);
}
void LandNiedererBatched::beginSharedDeviceInputs(const cellDeviceBatch&) const
{
    // The stretch rate of the last accepted step holds for the interval
    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        algebraic(cellI, AV_lambda_rate) = lambdaRate_[cellI] * 1.0e-3;
    }
    cuda_.uploadAlgebraicRow
    (
        core_.algebraicsSoAData() + std::size_t(AV_lambda_rate)*nCells_,
        AV_lambda_rate, nCells_
    );
}


void LandNiedererBatched::sharedDeviceInputs(const cellDeviceBatch& batch) const
{
    const auto cells = deviceCells();
    const double inf = std::numeric_limits<double>::infinity();
    launchBatchedActiveTensionRowKernel
    (
        cells.algebraics + std::size_t(AV_Cai)*cells.count,
        batch.signal(CouplingSignal::CAI), cells.count,
        driveSignalScaleFactor(), -inf, inf
    );
    launchBatchedActiveTensionRowKernel
    (
        cells.algebraics + std::size_t(AV_lambda)*cells.count,
        batch.signal(CouplingSignal::STRETCH), cells.count, 1.0, -inf, inf
    );
}


void LandNiedererBatched::sharedDeviceOutputs(const cellDeviceBatch& batch) const
{
    const auto cells = deviceCells();
    const double inf = std::numeric_limits<double>::infinity();
    launchBatchedActiveTensionRowKernel
    (
        batch.signal(CouplingSignal::ACTIVE_TENSION),
        cells.algebraics + std::size_t(AV_Ta)*cells.count, cells.count, 1.0, -inf, inf
    );
}

#endif


bool LandNiedererBatched::readRestartState(const fvMesh& mesh)
{
    const fileName statePath = restartStateIO::path(mesh, type() + "State");
    if (!isFile(statePath))
    {
        return false;
    }

    syncAllToIO();
    std::ifstream input(statePath.c_str(), std::ios::binary);
    if (!input)
    {
        FatalErrorInFunction
            << "Cannot read restart state file " << statePath << exit(FatalError);
    }
    restartStateIO::validateHeader
    (
        type(), nStates_ + 1, nCells_, input, statePath
    );

    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        for (label stateI = 0; stateI < nStates_; ++stateI)
        {
            ioStates_[cellI][stateI] = restartStateIO::readScalar(input, statePath);
            restartStateIO::checkValue(ioStates_[cellI][stateI], statePath);
        }
        prevLambda_[cellI] = restartStateIO::readScalar(input, statePath);
        restartStateIO::checkValue(prevLambda_[cellI], statePath);
    }

    syncStatesFromIO();
    core_.clearTransientSolveData(persistAlgebraics_);
    lambdaRate_ = 0.0;
    return true;
}


void LandNiedererBatched::writeRestartState(const fvMesh& mesh) const
{
    const fileName statePath = restartStateIO::path(mesh, type() + "State");
    syncAllToIO();
    std::ofstream output(statePath.c_str(), std::ios::binary | std::ios::trunc);
    if (!output)
    {
        FatalErrorInFunction
            << "Cannot write restart state file " << statePath << exit(FatalError);
    }
    restartStateIO::writeHeader(type(), nStates_ + 1, nCells_, output);

    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        for (label stateI = 0; stateI < nStates_; ++stateI)
        {
            restartStateIO::checkValue(ioStates_[cellI][stateI], statePath);
            restartStateIO::writeScalar(output, ioStates_[cellI][stateI], statePath);
        }
        restartStateIO::checkValue(prevLambda_[cellI], statePath);
        restartStateIO::writeScalar(output, prevLambda_[cellI], statePath);
    }
}


void LandNiedererBatched::refreshRestartState(const fvMesh& mesh)
{
    syncAllToIO();
    const volVectorField& D = mesh.lookupObject<volVectorField>("D");
    const volVectorField& f0 = mesh.lookupObject<volVectorField>("f0");
    const volTensorField gradD(fvc::grad(D));
    CellScratch scratch(nStates_, nAlgebraics_);
    BatchedTensionBackend backend(*this);
    lambdaRate_ = 0.0;
    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        const tensor F(I + gradD[cellI].T());
        backend.gatherCellState(cellI, scratch.stateValues);
        scratch.resetPrimary();
        backend.evaluateScratchAtTime
        (
            cellI,
            mesh.time().value()*timeScaleFactor(),
            coupledDriveSignal(cellI),
            mag(F & f0[cellI]),
            scratch
        );
        backend.syncEvaluatedOutputs(cellI, scratch);
        restartTa_[cellI] = backend.activeTensionFromScratch(cellI, scratch);
    }

    ioSynchronized_ = false;
}


bool LandNiedererBatched::restartTension(scalarField& Ta) const
{
    if (Ta.size() != nCells_)
    {
        return false;
    }

    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        Ta[cellI] = restartTa_[cellI];
    }
    return true;
}

} // End namespace Foam

// ************************************************************************* //
