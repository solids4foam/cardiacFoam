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

Class
    Foam::batchedActiveTensionModel

Description
    Reusable base for GPU-friendly active tension models that execute as batched,
    explicit cell updates while preserving the existing activeTensionModel API.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#include "batchedActiveTensionModel.H"
#include "restartStateIO.H"
#include <algorithm>
#ifdef HAS_CUDA
#include "Pstream.H"
#include <chrono>
#endif

namespace Foam
{

batchedActiveTensionModel::batchedActiveTensionModel
(
    const dictionary& dict,
    const label nIntegrationPoints,
    const label nStates,
    const label nAlgebraics
)
:
    activeTensionModel(dict, nIntegrationPoints),
    nCells_(nIntegrationPoints),
    nStates_(nStates),
    nAlgebraics_(nAlgebraics),
    persistAlgebraics_(dict.lookupOrDefault<Switch>("storeBatchedAlgebraics", true)),
    parallelCellUpdates_(dict.lookupOrDefault<Switch>("batchedParallelCells", false)),
    parallelMinCells_(dict.lookupOrDefault<label>("batchedParallelMinCells", 256)),
    core_(nIntegrationPoints, nStates, nAlgebraics),
    ioStates_(nIntegrationPoints),
    ioRates_(nIntegrationPoints),
    ioAlgebraics_(nIntegrationPoints),
    ioSynchronized_(false),
    restartTa_(nIntegrationPoints, 0.0),
    solveScratch_(),
    solveScratchThreads_(-1)
#ifdef HAS_CUDA
    ,
    cuda_(),
    cudaProfile_(dict.lookupOrDefault<Switch>("batchedCUDAProfile", false)),
    cudaEnabled_(false),
    cudaAnnounced_(false),
    cudaHostStateStale_(false),
    cudaProfileCalls_(0),
    cudaProfileH2DSeconds_(0.0),
    cudaProfileKernelSeconds_(0.0),
    cudaProfileD2HSeconds_(0.0),
    cudaProfileTotalSeconds_(0.0)
#endif
{
    nativePlan_.configure({{dict, nStates_, false}}, true);
    if (parallelMinCells_ < 1) parallelMinCells_ = 1;

#ifndef _OPENMP
    if (parallelCellUpdates_)
    {
        WarningInFunction
            << "batchedParallelCells was requested for active tension model "
            << type()
            << " but this library was built without OpenMP support. "
            << "Falling back to serial cell loops." << nl;
        parallelCellUpdates_ = false;
    }
#endif

    core_.setAlgebraicsStorageEnabled(persistAlgebraics_);

    // Same keyword and rules as the batched ionic models
    const word backend = dict.lookupOrDefault<word>("batchedBackend", "auto");
    if (backend != "auto" && backend != "host" && backend != "cuda")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown batchedBackend '" << backend
            << "'. Valid values are auto, host, cuda."
            << exit(FatalIOError);
    }
    if (dict.found("batchedUseCUDA"))
    {
        FatalIOErrorInFunction(dict)
            << "batchedUseCUDA is replaced by batchedBackend "
            << "(auto, host or cuda)."
            << exit(FatalIOError);
    }
#ifndef HAS_CUDA
    if (backend == "cuda")
    {
        FatalIOErrorInFunction(dict)
            << "batchedBackend cuda requires a CUDA-enabled build"
            << exit(FatalIOError);
    }
#endif

    if (backend == "cuda" && nativePlan_.adaptive())
    {
        FatalIOErrorInFunction(dict)
            << "batchedBackend cuda requires the fixed-step solver euler"
            << " in ODESolver" << exit(FatalIOError);
    }

#ifdef HAS_CUDA
    // CUDA evaluation needs an algebraic mirror even when callers elect not
    // to expose/store algebraics through the restart/output API.
    if (!persistAlgebraics_)
    {
        core_.setAlgebraicsStorageEnabled(true);
    }

    if (backend != "host" && !nativePlan_.adaptive())
    {
        int nDevices = 0;
        const cudaError_t cudaStatus = cudaGetDeviceCount(&nDevices);
        if (cudaStatus == cudaSuccess && nDevices > 0)
        {
            const int device = Pstream::myProcNo() % nDevices;
            CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaSetDevice(device));
            cudaEnabled_ = true;
        }
        else if (backend == "cuda")
        {
            FatalIOErrorInFunction(dict)
                << "batchedBackend cuda requires an available CUDA device"
                << exit(FatalIOError);
        }
    }
#endif

    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        ioStates_.set(cellI, new scalarField(nStates_, 0.0));
        ioRates_.set(cellI, new scalarField(nStates_, 0.0));

        if (persistAlgebraics_)
        {
            ioAlgebraics_.set(cellI, new scalarField(nAlgebraics_, 0.0));
        }
    }
}


#ifdef HAS_CUDA
bool batchedActiveTensionModel::solveOnCUDA
(
    const scalar t,
    const scalar dt,
    const scalarField& lambda,
    scalarField& Ta
) const
{
    if (!cudaEnabled_)
    {
        return false;
    }

    const auto totalStart = std::chrono::steady_clock::now();
    cudaEvent_t timingStart = nullptr;
    cudaEvent_t timingStop = nullptr;
    if (cudaProfile_)
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaEventCreate(&timingStart));
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaEventCreate(&timingStop));
    }
    const auto accumulateElapsed =
        [&](double& accumulator)
        {
            if (!cudaProfile_) return;
            CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaEventRecord(timingStop));
            CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaEventSynchronize(timingStop));
            float milliseconds = 0.0f;
            CARDIAC_ACTIVE_TENSION_CUDA_CHECK
            (
                cudaEventElapsedTime(&milliseconds, timingStart, timingStop)
            );
            accumulator += 1.0e-3*milliseconds;
        };

    const scalarField* constants = ioConstantsPtr();
    if (!constants)
    {
        FatalErrorInFunction
            << "CUDA active-tension model " << type()
            << " did not supply its constants." << abort(FatalError);
    }

    cuda_.allocate(nCells_, nStates_, nAlgebraics_, constants->size());
    if (!cuda_.constantsUploaded)
    {
        cuda_.uploadConstants(constants->cdata(), constants->size());
    }
    if (!cuda_.stateResident)
    {
        cuda_.uploadInitialFields
        (
            core_.statesSoAData(), core_.algebraicsSoAData(),
            driveSignals_.data(), nCells_, nStates_, nAlgebraics_
        );
        cuda_.stateResident = true;
    }
    prepareCUDAInputs(driveSignals_, lambda);
    if (cudaProfile_)
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaEventRecord(timingStart));
    }
    uploadCUDAInputs();
    accumulateElapsed(cudaProfileH2DSeconds_);

    const scalar dtModel = dt*timeScaleFactor()/scalar(nativePlan_.substeps);
    if (cudaProfile_)
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaEventRecord(timingStart));
    }
    for (label substep = 0; substep < nativePlan_.substeps; ++substep)
    {
        launchCUDAKernel();
        launchBatchedActiveTensionEulerKernel
        (
            cuda_.d_states, cuda_.d_rates, nCells_, nStates_, dtModel
        );
    }

    // Preserve the host executor's post-step convention: output rates and
    // algebraics are evaluated at the advanced state, not at the last Euler
    // right-hand-side state.
    launchCUDAKernel();
    accumulateElapsed(cudaProfileKernelSeconds_);
    if (cudaProfile_)
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaEventRecord(timingStart));
    }
    downloadCUDATension(Ta);
    accumulateElapsed(cudaProfileD2HSeconds_);
    cudaHostStateStale_ = true;

    if (cudaProfile_)
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaEventDestroy(timingStart));
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaEventDestroy(timingStop));
        ++cudaProfileCalls_;
        cudaProfileTotalSeconds_ += std::chrono::duration<double>
        (
            std::chrono::steady_clock::now() - totalStart
        ).count();
    }

    if (!cudaAnnounced_)
    {
        Info<< type() << ": rank " << Pstream::myProcNo()
            << " using CUDA device for active-tension ODE updates" << nl;
        cudaAnnounced_ = true;
    }

    (void)t;
    return true;
}
#endif


batchedActiveTensionModel::~batchedActiveTensionModel()
{
#ifdef HAS_CUDA
    if (cudaProfile_ && cudaProfileCalls_ > 0)
    {
        Info<< type() << " CUDA profile: calls=" << cudaProfileCalls_
            << " H2D_s=" << cudaProfileH2DSeconds_
            << " kernels_s=" << cudaProfileKernelSeconds_
            << " D2H_s=" << cudaProfileD2HSeconds_
            << " total_s=" << cudaProfileTotalSeconds_ << nl;
    }
#endif
}


void batchedActiveTensionModel::prepareSolveScratch(const label nThreads) const
{
    if (solveScratchThreads_ == nThreads && solveScratch_.size() == nThreads)
    {
        return;
    }

    solveScratch_.clear();
    solveScratch_.setSize(nThreads);

    for (label threadI = 0; threadI < nThreads; ++threadI)
    {
        solveScratch_.set
        (
            threadI,
            new CellScratch(nStates_, nAlgebraics_)
        );
    }

    solveScratchThreads_ = nThreads;
}


void batchedActiveTensionModel::releaseDeviceForSharedCellSystem()
{
#ifdef HAS_CUDA
    if (!cudaEnabled_) return;
    if (dict_.lookupOrDefault<word>("batchedBackend", "auto") == "cuda")
    {
        FatalIOErrorInFunction(dict_)
            << "batchedBackend cuda is not available for " << type()
            << " in this cell system, which runs on the host: a member is on"
            << " the host or cannot integrate on the device (an adaptive"
            << " solver, troponin feedback, or a cell that integrates its own"
            << " voltage). Use batchedBackend auto or host."
            << exit(FatalIOError);
    }
    if (cudaHostStateStale_)
    {
        cuda_.downloadOutputs
        (
            core_.statesSoAData(), core_.ratesSoAData(), core_.algebraicsSoAData(),
            nCells_, nStates_, nAlgebraics_
        );
        cudaHostStateStale_ = false;
    }
    cudaEnabled_ = false;
#endif
}


void batchedActiveTensionModel::syncAllToIO() const
{
    if (ioSynchronized_) return;

#ifdef HAS_CUDA
    if (cudaHostStateStale_)
    {
        cuda_.downloadOutputs
        (
            core_.statesSoAData(), core_.ratesSoAData(), core_.algebraicsSoAData(),
            nCells_, nStates_, nAlgebraics_
        );
        cudaHostStateStale_ = false;
    }
#endif

    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        scalarField& stateIO = ioStates_[cellI];
        scalarField& rateIO = ioRates_[cellI];

        for (label stateI = 0; stateI < nStates_; ++stateI)
        {
            stateIO[stateI] = state(cellI, stateI);
            rateIO[stateI] = rate(cellI, stateI);
        }

        if (persistAlgebraics_)
        {
            scalarField& algIO = ioAlgebraics_[cellI];
            for (label algI = 0; algI < nAlgebraics_; ++algI)
            {
                algIO[algI] = algebraic(cellI, algI);
            }
        }
    }

    ioSynchronized_ = true;
}


void batchedActiveTensionModel::syncStatesFromIO() const
{
    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        const scalarField& stateIO = ioStates_[cellI];
        for (label stateI = 0; stateI < nStates_; ++stateI)
        {
            state(cellI, stateI) = stateIO[stateI];
        }
    }
    ioSynchronized_ = false;
#ifdef HAS_CUDA
    // A restart/pre-pacing/state injection changed the host source of truth.
    cuda_.stateResident = false;
    cudaHostStateStale_ = false;
#endif
}


bool batchedActiveTensionModel::supportsRestartState() const
{
    return true;
}


bool batchedActiveTensionModel::readRestartState(const fvMesh& mesh)
{
    syncAllToIO();
    if (!readStateFile(mesh, ioStates_))
    {
        return false;
    }

    syncStatesFromIO();
    core_.clearTransientSolveData(persistAlgebraics_);
    return true;
}


bool batchedActiveTensionModel::setStates(const UList<scalarField>& states)
{
    syncAllToIO();

    if (ioStates_.size() != states.size())
    {
        return false;
    }

    forAll(states, i)
    {
        ioStates_[i] = states[i];
    }

    syncStatesFromIO();
    core_.clearTransientSolveData(persistAlgebraics_);
    return true;
}


void batchedActiveTensionModel::writeRestartState(const fvMesh& mesh) const
{
    syncAllToIO();
    writeStateFile(mesh, ioStates_);
}


void batchedActiveTensionModel::refreshRestartState
(
    const fvMesh& mesh,
    const scalarField& lambda
)
{
    syncAllToIO();
    CellScratch scratch(nStates_, nAlgebraics_);
    BatchedTensionBackend backend(*this);

    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        backend.gatherCellState(cellI, scratch.stateValues);
        scratch.resetPrimary();
        backend.evaluateScratchAtTime
        (
            cellI,
            mesh.time().value()*timeScaleFactor(),
            coupledDriveSignal(cellI),
            lambda[cellI],
            scratch
        );
        backend.syncEvaluatedOutputs(cellI, scratch);
        restartTa_[cellI] = backend.activeTensionFromScratch(cellI, scratch);
    }

    ioSynchronized_ = false;
}


bool batchedActiveTensionModel::restartTension(scalarField& Ta) const
{
    if (Ta.size() != nCells_)
    {
        return false;
    }

    Ta = restartTa_;
    return true;
}


void batchedActiveTensionModel::evaluateReaction
(
    label i, scalar t, const cellOdeInputs& input, const cellSignals& stage,
    const scalarUList& y, scalarUList& rates, scalarUList& a
) const
{
    const scalar drive = stage[driveSignal()];
    evaluateHotPathStateForCell
    (
        i, t, scaledDriveSignal(drive), stage[CouplingSignal::STRETCH], y, rates, a
    );
}

void batchedActiveTensionModel::reactionBlock::cellRates
(
    label i, scalar t, const scalar* y, scalar* rates, const cellOdeInputs& input,
    cellSignals& stage, unsigned
) const
{
    const scalarUList values(const_cast<scalar*>(y), model_.nStates_);
    scalarUList r(rates, model_.nStates_);
    scalarField& a = algebraics_;
    a.setSize(model_.nAlgebraics_);
    a = Zero;
    const scalar scale = model_.timeScaleFactor()/1000;
    model_.evaluateReaction(i, t*scale, input, stage, values, r, a);
    stage[CouplingSignal::ACTIVE_TENSION] = model_.activeTensionFromHotPath(i, values, a);
    forAll(r, j) r[j] *= scale;
    model_.publishTroponinRate(rates, stage);
}

void batchedActiveTensionModel::pointRates
(
    label i, scalar t, const scalarField& y, scalarField& r
) const
{
    r = 0;
    adaptiveAlgebraics_ = 0;
    evaluateHotPathStateForCell
    (
        i, t, driveSignals_[i], adaptiveStretch_, y, r, adaptiveAlgebraics_
    );
}

bool batchedActiveTensionModel::onDevice() const
{
#ifdef HAS_CUDA
    return cudaEnabled_;
#else
    return false;
#endif
}

#ifdef HAS_CUDA
void batchedActiveTensionModel::reactionBlock::ratesDevice
(
    const cellDeviceBatch& batch
) const
{
    if (!batch.count) return;
    const batchedActiveTensionModel& m = model_;
    const scalarField* constants = m.ioConstantsPtr();
    m.cuda_.allocate(m.nCells_, m.nStates_, m.nAlgebraics_, constants->size());
    if (!m.cuda_.constantsUploaded)
    {
        m.cuda_.uploadConstants(constants->cdata(), constants->size());
    }
    if (!m.cuda_.stateResident)
    {
        m.cuda_.uploadStatesAndAlgebraics
        (
            m.core_.statesSoAData(), m.core_.algebraicsSoAData(),
            m.nCells_, m.nStates_, m.nAlgebraics_
        );
        m.cuda_.stateResident = true;
    }
    const scalar scale = m.timeScaleFactor()/1000;
    mountedTensionArgs a;
    a.constants = m.cuda_.d_constants;
    a.nCells = m.nCells_;
    a.lanes = batch.count;
    a.map = batch.pointMap;
    a.cai = batch.row(CouplingSignal::CAI);
    a.vm = batch.row(CouplingSignal::VM);
    a.stretch = batch.row(CouplingSignal::STRETCH);
    a.stretchRate = batch.row(CouplingSignal::STRETCH_RATE);
    a.activeTension = batch.row(CouplingSignal::ACTIVE_TENSION);
    a.troponinRate = batch.row(CouplingSignal::TROPONIN_BINDING_RATE);
    a.t = batch.time*scale;
    a.scale = scale;
    a.driveScale = m.driveSignalScaleFactor();
    a.states = m.cuda_.d_states;
    a.rates = m.cuda_.d_rates;
    a.algebraics = m.cuda_.d_algebraics;
    a.writeAlgebraics = batch.observe;
    m.launchMountedRates(a);
}

void batchedActiveTensionModel::reactionBlock::advanceDevice
(
    const cellDeviceBatch& batch, scalar h, cellOdeMethods::method
) const
{
    launchBatchedActiveTensionMappedEulerKernel
    (
        model_.cuda_.d_states, model_.cuda_.d_rates, model_.nCells_,
        model_.nStates_, batch.count, batch.pointMap, h
    );
}
#else
void batchedActiveTensionModel::reactionBlock::ratesDevice
(
    const cellDeviceBatch&
) const
{}

void batchedActiveTensionModel::reactionBlock::advanceDevice
(
    const cellDeviceBatch&, scalar, cellOdeMethods::method
) const
{}
#endif

void batchedActiveTensionModel::acceptReaction
(
    label i, scalar t, const cellOdeInputs& input, const cellSignals& stage
)
{
#ifdef HAS_CUDA
    // On the device the outputs are those of the observation at the end of
    // the interval; the host reads them when it needs them.
    if (cudaEnabled_)
    {
        cudaHostStateStale_ = true;
        ioSynchronized_ = false;
        return;
    }
#endif
    CellScratch scratch(nStates_, nAlgebraics_);
    core_.gatherCellState(i, scratch.stateValues);
    evaluateReaction
    (
        i, t*timeScaleFactor()/1000, input, stage, scratch.stateValues,
        scratch.rateValues, scratch.algebraicValues
    );
    core_.scatterCellRatesAndAlgebraics
    (
        i, scratch.rateValues, scratch.algebraicValues, persistAlgebraics_
    );
    ioSynchronized_ = false;
}


void batchedActiveTensionModel::calculateTension
(
    const scalar t,
    const scalar dt,
    const scalarField& lambda,
    scalarField& Ta
)
{
    if (Ta.size() != nCells_)
    {
        FatalErrorInFunction
            << "Ta.size() (" << Ta.size()
            << ") != nCells (" << nCells_ << ")"
            << abort(FatalError);
    }

    currentT_  = t;
    currentDt_ = dt;

    // First time synchronisation from original non-batched IO if needed
    // Assuming initial states were set into core_ or we sync from ioStates_
    // For safety, we trust core_ is the source of truth if we use batched.

    if (driveSignals_.size() != nCells_)
    {
        driveSignals_.setSize(nCells_);
    }

    // Gather per-cell drive signals safely before parallel/GPU dispatch
    // This avoids calling virtual functions inside OpenMP/CUDA kernels
    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        driveSignals_[cellI] = coupledDriveSignal(cellI);
    }

    if (nativePlan_.adaptive())
    {
        if (!adaptive_)
        {
            adaptiveAlgebraics_.setSize(nAlgebraics_);
            adaptive_.reset(new cellPointEquations
            (
                *this, nStates_, dict_.subDict("ODESolver")
            ));
        }
        CellScratch scratch(nStates_, nAlgebraics_);
        BatchedTensionBackend backend(*this);
        const scalar from = t*timeScaleFactor(), to = (t+dt)*timeScaleFactor();
        for (label i=0; i<nCells_; ++i)
        {
            adaptiveStretch_ = lambda[i];
            backend.gatherCellState(i, scratch.stateValues);
            scalar h = dt*timeScaleFactor();
            adaptive_->solve(i, from, to, scratch.stateValues, h);
            scratch.resetPrimary();
            backend.evaluateScratchAtTime(i, to, driveSignals_[i], lambda[i], scratch);
            backend.scatterCellState(i, scratch.stateValues);
            backend.syncEvaluatedOutputs(i, scratch);
            Ta[i] = backend.activeTensionFromScratch(i, scratch);
        }
        ioSynchronized_ = false;
        return;
    }
#ifdef HAS_CUDA
    if (solveOnCUDA(t, dt, lambda, Ta))
    {
        ioSynchronized_ = false;
        return;
    }
#endif

    // Prepare threads and scratch
    const bool parallel = useParallelCellLoops();
    const label nThreads = parallel ? maxCellLoopThreads() : 1;
    prepareSolveScratch(nThreads);

    // Execute the batched dispatch
    BatchedTensionBackend backend(*this);
    BatchedTensionExecutor<BatchedTensionBackend, CellScratch> executor
    (
        backend,
        parallel,
        solveScratch_
    );

    executor.solveCells(t, dt, driveSignals_, lambda, Ta, nativePlan_);

    ioSynchronized_ = false;
}

} // End namespace Foam
