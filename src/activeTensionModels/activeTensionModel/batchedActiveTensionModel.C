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
    solveScratch_(),
    solveScratchThreads_(-1)
{
    nativePlan_.configureNative(dict, nStates_, false);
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


void batchedActiveTensionModel::syncAllToIO() const
{
    if (ioSynchronized_) return;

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
}


bool batchedActiveTensionModel::supportsRestartState() const
{
    return true;
}


bool batchedActiveTensionModel::readRestartState(const fvMesh& mesh)
{
    syncAllToIO();
    if (!restartStateIO::readStates(mesh, type(), nStates_, ioStates_))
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
    restartStateIO::writeStates(mesh, type(), nStates_, ioStates_);
}


void batchedActiveTensionModel::refreshRestartState(const fvMesh& mesh)
{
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
            1.0,
            scratch
        );
        backend.syncEvaluatedOutputs(cellI, scratch);
    }

    ioSynchronized_ = false;
}


bool batchedActiveTensionModel::restartTension(scalarField& Ta) const
{
    if (Ta.size() != nCells_)
    {
        return false;
    }

    CellScratch scratch(nStates_, nAlgebraics_);
    BatchedTensionBackend backend(*this);

    for (label cellI = 0; cellI < nCells_; ++cellI)
    {
        backend.gatherCellState(cellI, scratch.stateValues);
        scratch.resetPrimary();
        backend.evaluateScratchAtTime
        (
            cellI,
            0.0,
            coupledDriveSignal(cellI),
            1.0,
            scratch
        );
        Ta[cellI] = backend.activeTensionFromScratch(cellI, scratch);
    }

    return true;
}


void batchedActiveTensionModel::reactionBlock::initialiseCell
(
    label i, scalar* y, unsigned
) const
{
    for (label j=0; j<model_.nStates_; ++j) y[j] = model_.state(i,j);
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
    cellSignals& stage, unsigned, cellGate*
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
    const label trpn = model_.troponinStateIndex();
    if (trpn >= 0)
    {
        stage[CouplingSignal::TROPONIN_BINDING_RATE] = r[trpn];
    }
}

void batchedActiveTensionModel::reactionBlock::batchRates(const cellBatch& batch) const
{
    scalarField y(model_.nStates_), r(model_.nStates_);
    for (label k=0; k<batch.count; ++k)
    {
        const label i = batch.point(k);
        initialiseCell(i, y.data(), batch.exchanges);
        cellRates(i, batch.time, y.cdata(), r.data(), batch.inputs[k],
                  batch.signals[k], batch.exchanges, nullptr);
        forAll(r, j) model_.rate(i,j) = r[j];
    }
}

void batchedActiveTensionModel::acceptReaction
(
    label i, scalar t, const cellOdeInputs& input, const cellSignals& stage
)
{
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
                nStates_,
                [this](label i, scalar time, const scalarField& y, scalarField& r)
                {
                    r = 0;
                    adaptiveAlgebraics_ = 0;
                    evaluateHotPathStateForCell
                    (
                        i, time, driveSignals_[i], adaptiveStretch_, y, r, adaptiveAlgebraics_
                    );
                },
                dict_.subDict("ODESolver")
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
