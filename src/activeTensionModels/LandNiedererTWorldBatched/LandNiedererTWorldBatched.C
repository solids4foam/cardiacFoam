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
#include "LandNiedererTWorldBatched.H"
#include "addToRunTimeSelectionTable.H"
#include "fvcGrad.H"
#include "restartStateIO.H"
#include "../LandNiedererTWorld/LandNiedererTWorld_2025Names.H"
#include "../LandNiedererTWorld/LandNiedererTWorld_2025.H"

#include <cmath>

#ifdef HAS_CUDA
namespace Foam
{
void launchLandNiedererTWorldBatchKernel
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
    defineTypeNameAndDebug(LandNiedererTWorldBatched, 0);
    addToRunTimeSelectionTable
    (
        activeTensionModel,
        LandNiedererTWorldBatched,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * io* hooks  * * * * * * * * * * * * * * * //

const char* const* Foam::LandNiedererTWorldBatched::ioStateNames() const
{
    return LandNiedererTWorldSTATES_NAMES;
}

const char* const* Foam::LandNiedererTWorldBatched::ioConstantNames() const
{
    return LandNiedererTWorldCONSTANTS_NAMES;
}

const char* const* Foam::LandNiedererTWorldBatched::ioAlgebraicNames() const
{
    return LandNiedererTWorldALGEBRAIC_NAMES;
}


bool Foam::LandNiedererTWorldBatched::readRestartState(const fvMesh& mesh)
{
    const fileName statePath = restartStateIO::path(mesh, type() + "State");
    if (!isFile(statePath))
    {
        return false;
    }

    syncAllToIO();
    std::ifstream is(statePath.c_str(), std::ios::binary);
    if (!is)
    {
        FatalErrorInFunction
            << "Cannot read restart state file " << statePath
            << exit(FatalError);
    }

    restartStateIO::validateHeader
    (
        type(), nStates_ + 1, nCells_, is, statePath
    );

    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        for (label stateI = 0; stateI < nStates_; ++stateI)
        {
            ioStates_[cellI][stateI] =
                restartStateIO::readScalar(is, statePath);
            restartStateIO::checkValue(ioStates_[cellI][stateI], statePath);
        }

        prevLambda_[cellI] = restartStateIO::readScalar(is, statePath);
        restartStateIO::checkValue(prevLambda_[cellI], statePath);
    }

    syncStatesFromIO();
    core_.clearTransientSolveData(persistAlgebraics_);
    lambdaRate_ = 0.0;
    return true;
}


void Foam::LandNiedererTWorldBatched::writeRestartState(const fvMesh& mesh) const
{
    const fileName statePath = restartStateIO::path(mesh, type() + "State");
    syncAllToIO();
    std::ofstream os(statePath.c_str(), std::ios::binary | std::ios::trunc);
    if (!os)
    {
        FatalErrorInFunction
            << "Cannot write restart state file " << statePath
            << exit(FatalError);
    }

    restartStateIO::writeHeader(type(), nStates_ + 1, nCells_, os);
    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        for (label stateI = 0; stateI < nStates_; ++stateI)
        {
            restartStateIO::checkValue(ioStates_[cellI][stateI], statePath);
            restartStateIO::writeScalar(os, ioStates_[cellI][stateI], statePath);
        }
        restartStateIO::checkValue(prevLambda_[cellI], statePath);
        restartStateIO::writeScalar(os, prevLambda_[cellI], statePath);
    }
}


void Foam::LandNiedererTWorldBatched::refreshRestartState(const fvMesh& mesh)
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


bool Foam::LandNiedererTWorldBatched::restartTension(scalarField& Ta) const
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

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::LandNiedererTWorldBatched::LandNiedererTWorldBatched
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
            << "LandNiedererTWorldBatched maxLambdaRate must be positive, got "
            << maxLambdaRate_ << exit(FatalError);
    }

    const word requestedSignal = dict_.lookupOrDefault<word>("couplingSignal", "Cai");

    if (!(requestedSignal == "Cai" || requestedSignal == "cai"))
    {
        FatalErrorInFunction
            << "Unknown LandNiedererTWorldBatched 'couplingSignal' value: "
            << requestedSignal << nl
            << "Valid option is: Cai."
            << abort(FatalError);
    }

    Info<< nl << "Initialize LandNiedererTWorldBatched constants:" << nl;

    scalarField protoStates(NUM_STATES, 0.0);
    scalarField protoRates(NUM_STATES, 0.0);

    LandNiedererTWorld2025initConsts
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
            const word name(ioConstantNames()[k]);
            if (cDict.found(name)) CONSTANTS_[k] = cDict.get<scalar>(name);
        }

        // Re-derive dependent constants
        CONSTANTS_[AC_fPKA_TnI] =
            1.45 - 0.45 * (1.0 - CONSTANTS_[AC_fTnI_PKA]) / (1.0 - CONSTANTS_[AC_fracTnIpo]);
        CONSTANTS_[AC_XSSS] = CONSTANTS_[AC_dr] * 0.5;
        CONSTANTS_[AC_XWSS] = (1.0 - CONSTANTS_[AC_dr]) * CONSTANTS_[AC_wfrac] * 0.5;
        CONSTANTS_[AC_A] = CONSTANTS_[AC_TOT_A] * CONSTANTS_[AC_dr] /
                           ((1.0 - CONSTANTS_[AC_dr]) * CONSTANTS_[AC_wfrac] + CONSTANTS_[AC_dr]);
        CONSTANTS_[AC_PKAForceMultiplier] = 1.0 + 0.26 * CONSTANTS_[AC_fMyBPC_PKA];
        CONSTANTS_[AC_k_uw] = 0.026 * CONSTANTS_[AC_nu];
        CONSTANTS_[AC_k_ws] = 0.004 * (1.0 + CONSTANTS_[AC_fMyBPC_PKA] / 2.0) * CONSTANTS_[AC_mu];
        CONSTANTS_[AC_k_wu] = CONSTANTS_[AC_k_uw] * (1.0 / CONSTANTS_[AC_wfrac] - 1.0) - CONSTANTS_[AC_k_ws];
        CONSTANTS_[AC_k_su] = CONSTANTS_[AC_k_ws] * (1.0 / CONSTANTS_[AC_dr] - 1.0) * CONSTANTS_[AC_wfrac];
        CONSTANTS_[AC_cds] = CONSTANTS_[AC_phi] * CONSTANTS_[AC_k_ws] * CONSTANTS_[AC_wfrac] * (1.0 - CONSTANTS_[AC_dr]) / CONSTANTS_[AC_dr];
        CONSTANTS_[AC_cdw] = CONSTANTS_[AC_phi] * CONSTANTS_[AC_k_uw] * (1.0 - CONSTANTS_[AC_wfrac]) / CONSTANTS_[AC_wfrac];
        CONSTANTS_[AC_ktm_block] = CONSTANTS_[AC_ktm_unblock] * std::pow(CONSTANTS_[AC_perm50], CONSTANTS_[AC_nperm]) * 0.5 / (0.5 - CONSTANTS_[AC_XSSS] - CONSTANTS_[AC_XWSS]);
    }

    if (dict.found("initialStates"))
    {
        const dictionary& sDict = dict.subDict("initialStates");
        for (label k = 0; k < NUM_STATES; ++k)
        {
            const word name(ioStateNames()[k]);
            if (sDict.found(name)) protoStates[k] = sDict.get<scalar>(name);
        }
    }

    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        for (label stateI = 0; stateI < NUM_STATES; ++stateI)
        {
            state(cellI, stateI) = protoStates[stateI];
        }
    }

    Info<< CONSTANTS_ << nl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::LandNiedererTWorldBatched::calculateTension
(
    const scalar t,
    const scalar dt,
    const scalarField& lambda,
    scalarField& Ta
)
{
    // Compute lambdaRate Field
    for (label i = 0; i < nCells_; ++i)
    {
        if (dt > SMALL)
        {
            lambdaRate_[i] = (lambda[i] - prevLambda_[i]) / dt;

            // Match the scalar LandNiedererTWorld safeguard.  The mechanics
            // predictor can transiently produce an unphysical stretch-rate;
            // without this cap its velocity-distortion states destabilise the
            // coupled solid solve on the following time step.
            lambdaRate_[i] = max
            (
                min(lambdaRate_[i], maxLambdaRate_),
                -maxLambdaRate_
            );
        }
        else
        {
            lambdaRate_[i] = 0.0;
        }
        prevLambda_[i] = lambda[i];
    }

    // Call base class
    batchedActiveTensionModel::calculateTension(t, dt, lambda, Ta);
}


void Foam::LandNiedererTWorldBatched::batchRates(const cellBatch& batch) const
{
    // Reuse the native Land equations in ms. The assembly supplies the
    // trial stretch rate directly, leaving accepted stretch history alone.
    scalar y[NUM_STATES], r[NUM_STATES];
    for (label k=0; k<batch.count; ++k)
    {
        const label i = batch.point(k);
        for (label j=0; j<NUM_STATES; ++j) y[j] = state(i, j);
        cellRates(i, batch.time, y, r, batch.inputs[k], batch.signals[k],
                  batch.exchanges, nullptr);
        for (label j=0; j<NUM_STATES; ++j) rate(i, j) = r[j];
    }
}

void Foam::LandNiedererTWorldBatched::evaluateHotPathStateForCell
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
    // Inject inputs
    algebraicValues[AV_Cai] = driveSignal;
    algebraicValues[AV_lambda] = lambda;
    algebraicValues[AV_lambda_rate] = lambdaRate_[cellI] * 1e-3; // convert s^-1 to ms^-1

    // Compute variables by casting to pointers
    LandNiedererTWorld2025computeVariables
    (
        0.0,
        CONSTANTS_.data(),
        rateValues.begin(),
        const_cast<scalar*>(stateValues.begin()),
        algebraicValues.begin()
    );
}


#ifdef HAS_CUDA
void Foam::LandNiedererTWorldBatched::prepareCUDAInputs
(
    const scalarField& driveSignals,
    const scalarField& lambda
) const
{
    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        algebraic(cellI, AV_Cai) = driveSignals[cellI];
        algebraic(cellI, AV_lambda) = lambda[cellI];
        algebraic(cellI, AV_lambda_rate) = lambdaRate_[cellI] * 1.0e-3;
    }
}


void Foam::LandNiedererTWorldBatched::uploadCUDAInputs() const
{
    static_assert
    (
        AV_lambda == AV_Cai + 1 && AV_lambda_rate == AV_Cai + 2,
        "CUDA drive inputs must occupy consecutive algebraic rows"
    );
    cuda_.uploadAlgebraicRows
    (
        core_.algebraicsSoAData() + std::size_t(AV_Cai)*nCells_,
        AV_Cai, 3, nCells_
    );
}


void Foam::LandNiedererTWorldBatched::launchCUDAKernel() const
{
    const auto cells = deviceCells();
    launchLandNiedererTWorldBatchKernel
    (
        cuda_.d_constants,
        cells.count,
        cells.states,
        cells.rates,
        cells.algebraics
    );
}


void Foam::LandNiedererTWorldBatched::downloadCUDATension(scalarField& Ta) const
{
    cuda_.downloadAlgebraicRow(Ta.data(), AV_Ta, nCells_);
}
void Foam::LandNiedererTWorldBatched::sharedDeviceInputs(const cellDeviceBatch& batch) const
{
    const auto cells = deviceCells();
    // As cellRates(): calcium in mM, the stretch rate within its limit
    const double inf = std::numeric_limits<double>::infinity();
    const double limit = stretchRateLimit();
    launchBatchedActiveTensionRowKernel
    (
        cells.algebraics + std::size_t(AV_Cai)*cells.count,
        batch.signal(CouplingSignal::CAI), cells.count, 1.0, -inf, inf
    );
    launchBatchedActiveTensionRowKernel
    (
        cells.algebraics + std::size_t(AV_lambda)*cells.count,
        batch.signal(CouplingSignal::STRETCH), cells.count, 1.0, -inf, inf
    );
    launchBatchedActiveTensionRowKernel
    (
        cells.algebraics + std::size_t(AV_lambda_rate)*cells.count,
        batch.signal(CouplingSignal::STRETCH_RATE), cells.count, 1.0, -limit, limit
    );
}


void Foam::LandNiedererTWorldBatched::sharedDeviceOutputs(const cellDeviceBatch& batch) const
{
    const auto cells = deviceCells();
    const double inf = std::numeric_limits<double>::infinity();
    launchBatchedActiveTensionRowKernel
    (
        batch.signal(CouplingSignal::ACTIVE_TENSION),
        cells.algebraics + std::size_t(AV_Ta)*cells.count, cells.count, 1.0, -inf, inf
    );
    launchBatchedActiveTensionRowKernel
    (
        batch.signal(CouplingSignal::TROPONIN_BINDING_RATE),
        cells.rates + std::size_t(Ca_TRPN)*cells.count, cells.count, 1.0, -inf, inf
    );
}

#endif

// ************************************************************************* //

void Foam::LandNiedererTWorldBatched::acceptReaction
(
    label i, scalar t, const cellOdeInputs& input, const cellSignals& stage
)
{
    prevLambda_[i] = stage[CouplingSignal::STRETCH];
    lambdaRate_[i] = 1000*limitedStretchRate(stage);
    // On the device the observation already evaluated the accepted state
    if (sharedOnDevice_)
    {
        ioSynchronized_ = false;
        return;
    }
    scalar y[NUM_STATES], rates[NUM_STATES], a[NUM_ALGEBRAIC] = {};
    for (label j=0; j<NUM_STATES; ++j) y[j] = state(i, j);
    a[AV_Cai] = stage[CouplingSignal::CAI];
    a[AV_lambda] = stage[CouplingSignal::STRETCH];
    a[AV_lambda_rate] = limitedStretchRate(stage);
    LandNiedererTWorld2025computeVariables(t, CONSTANTS_.data(), rates, y, a);
    for (label j=0; j<NUM_STATES; ++j) rate(i, j) = rates[j];
    if (persistAlgebraics_)
        for (label j=0; j<NUM_ALGEBRAIC; ++j) algebraic(i, j) = a[j];
    ioSynchronized_ = false;
}
