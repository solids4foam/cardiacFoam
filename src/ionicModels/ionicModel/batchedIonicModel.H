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
    Foam::batchedIonicModel

Description
    Reusable base for GPU-friendly ionic models that execute as batched,
    explicit cell updates while preserving the existing ionicModel API.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef batchedIonicModel_H
#define batchedIonicModel_H

#include <array>
#include <initializer_list>
#include <utility>
#include "rushLarsenUpdate.H"
#include "ionicModelGPU.H"
#include "../ionicModel/batchedIonicCore.H"
#include "../ionicModel/batchedKernelExecution.H"
#include "restartStateIO.H"
#include "PstreamReduceOps.H"
#include <cmath>
#ifdef HAS_CUDA
#include "batchedIonicCoreCUDA.H"
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

namespace Foam
{

class batchedIonicModel
:
    public ionicModelGPU
{
    template<class Model>
    friend class BatchedKernelModelHooksView;
    template<class StorageBackend, class ModelPolicy, class FieldBuffer, class StepBuffer>
    friend class BatchedKernelHostBackend;

    // Private Data

        label nCells_;
        label nStates_;
        label nAlgebraics_;
        label nHotPathSupport_;
        cellIntegrationPlan nativePlan_;
        //- euler, RL1, RL2 or adaptive, from the ODESolver dictionary
        word integratorName_;
        autoPtr<cellPointEquations> adaptive_;
        scalarField adaptiveAlgebraics_;
        Switch parallelCellUpdates_;
        label parallelMinCells_;
        bool persistAlgebraics_;

        mutable batchedIonicCore core_;

        mutable PtrList<scalarField> ioStates_;
        mutable PtrList<scalarField> ioRates_;
        mutable PtrList<scalarField> ioAlgebraics_;
        mutable scalarField diagStateValues_;
        mutable scalarField diagRateValues_;
        mutable scalarField diagAlgebraicValues_;
        mutable bool ioSynchronized_;
        mutable bool transientAlgebraicsSynchronized_;
        mutable scalar ioEvaluationModelTime_;

        mutable bool cudaExecutionLogged_ = false;


    // Private Member Functions

        using SolveFieldBuffer = scalarField;
        using SolveStepBuffer = scalarList;
        using SolveKernelConfig = BatchedKernelConfig;
        using SolveStorageBackend =
            BatchedKernelSoAStorageView<SolveFieldBuffer, SolveStepBuffer>;
        using CellScratch = BatchedKernelScratchT<SolveFieldBuffer>;
        using SolveModelHooks = BatchedKernelModelHooksView<batchedIonicModel>;

        using SolveModelPolicy =
            BatchedKernelModelPolicy<SolveModelHooks, SolveFieldBuffer>;

        mutable PtrList<CellScratch> solveScratch_;
        mutable label solveScratchThreads_;
        mutable label solveScratchSupportSize_;
        mutable bool solveScratchGates_;

        //- Per-cell linear Vm extrapolant, in model state/time units
        mutable scalarField vmStateStart_;
        mutable scalarField vmStateRate_;

        //- Build the Vm extrapolant for the step in model state/time units
        void buildVmExtrapolant
        (
            const scalar deltaT,
            const scalar dtModel,
            const scalarField& Vm,
            const label vmStateI
        ) const
        {
            (void)vmStateI;

            vmStateStart_.setSize(nCells_);
            vmStateRate_.setSize(nCells_);

            for (label cellI = 0; cellI < nCells_; ++cellI)
            {
                const scalar vmStart = vmToState(Vm[cellI]);
                const scalar vmEnd =
                    vmToState(Vm[cellI] + VmRateSI(cellI)*deltaT);

                vmStateStart_[cellI] = vmStart;
                vmStateRate_[cellI] =
                    (mag(dtModel) > VSMALL) ? (vmEnd - vmStart)/dtModel : 0.0;
            }
        }

        static label maxCellLoopThreads()
        {
#ifdef _OPENMP
            return omp_get_max_threads();
#else
            return 1;
#endif
        }

        static label cellLoopThreadIndex()
        {
#ifdef _OPENMP
            return omp_get_thread_num();
#else
            return 0;
#endif
        }

        bool useParallelCellLoops() const
        {
            return parallelCellUpdates_ && nCells_ >= parallelMinCells_;
        }

        batchedIonicModel(const batchedIonicModel&) = delete;
        void operator=(const batchedIonicModel&) = delete;

        bool persistentAlgebraicsRequested() const
        {
            return dict().lookupOrDefault<Switch>
            (
                "storeBatchedAlgebraics",
                false
            );
        }


protected:

        // Common eligibility only; each model must prove its coefficient inputs
        // are invariant and perform a full first evaluation every outer update.
        bool canReuseVoltageGateSupport(const bool modelAllowsReuse=true) const
        {
            return modelAllowsReuse && !solveVmWithinODESolver()
                && !hasVmRate() && !useEulerIntegrator();
        }

#ifdef HAS_CUDA
        // One mirror and one backend decision per model instance. All CUDA
        // wrappers share allocation, residency and host-state invalidation.
        bool useDevice_ = false;
        mutable batchedIonicCoreCUDA cuda_;

        virtual void hostStatesModified() const final
        {
            cuda_.markHostStatesModified();
        }

        void prepareCudaStorage(const scalarField& constants) const
        {
            cuda_.allocate
            (
                static_cast<std::size_t>(nCells_),
                static_cast<std::size_t>(nStates_),
                static_cast<std::size_t>(nHotPathSupport_),
                static_cast<std::size_t>(constants.size())
            );
            cuda_.uploadConstants(constants.cdata(), constants.size());
        }

        void synchronizeCudaStatesAndSupport() const
        {
            if (!useDevice_ || !cuda_.deviceDirty) return;
            cuda_.syncStatesDeviceToHost
            (
                statesSoAData(), nStates_, nCells_
            );
            cuda_.syncSupportDeviceToHost
            (
                supportSoAData(), nHotPathSupport_, nCells_
            );
        }
#else
        virtual void hostStatesModified() const {}
#endif

        // Explicit CUDA requests must never silently become CPU runs. Auto
        // retains the established behavior; host permits matched comparisons
        // with the same CUDA-enabled library and runtime model.
        bool selectCudaBackend() const
        {
            const word backend =
                dict().lookupOrDefault<word>("batchedBackend", "auto");

            if (backend == "host")
            {
                return false;
            }
            if (nativePlan_.adaptive())
            {
                if (backend == "cuda")
                {
                    FatalIOErrorInFunction(dict())
                        << "batchedBackend cuda requires a fixed-step solver"
                        << " (euler, rushLarsen or rushLarsen2) in ODESolver"
                        << exit(FatalIOError);
                }
                return false;
            }
            if (utilitiesMode())
            {
                if (backend == "cuda")
                {
                    FatalErrorInFunction
                        << "batchedBackend cuda is not supported in utilities mode"
                        << exit(FatalError);
                }
                return false;
            }
#ifdef HAS_CUDA
            int devices = 0;
            const cudaError_t status = cudaGetDeviceCount(&devices);
            if (status == cudaSuccess && devices > 0)
            {
                if (cudaSetDevice(Pstream::myProcNo()%devices) != cudaSuccess)
                {
                    FatalErrorInFunction << "Cannot select CUDA device"
                        << exit(FatalError);
                }
                return true;
            }
            if (backend == "cuda")
            {
                FatalErrorInFunction << "batchedBackend cuda requires an available CUDA device"
                    << exit(FatalError);
            }
#endif
            return false;
        }

        // A shared cell system that runs on the host advances the host
        // arrays: from then on so does this model. reason says why the
        // system runs on the host.
        void releaseDeviceForSharedCellSystem(const std::string& reason)
        {
#ifdef HAS_CUDA
            if (!useDevice_) return;
            if (dict().lookupOrDefault<word>("batchedBackend", "auto") == "cuda")
            {
                FatalIOErrorInFunction(dict())
                    << "batchedBackend cuda is not available for " << type()
                    << " integrated together with an active tension model: "
                    << reason.c_str() << ". Use batchedBackend auto or host."
                    << exit(FatalIOError);
            }
            synchronizeCudaStatesAndSupport();
            useDevice_ = false;
#else
            (void)reason;
#endif
        }

        //- Shared cell system: advance cells [first, first+count) over dt
        //  (model time) from the rates and support stored by their last
        //  evaluation, with the update of the standalone host kernel
        //  (exponential updates when rushLarsen, Euler otherwise). A
        //  prescribed voltage (solveVm false) follows its stored rate.
        //  Only the active slots, or every state when empty, are written.
        void advanceEvaluatedCells
        (
            const label first,
            const label count,
            const scalar dt,
            const bool rushLarsen,
            const bool solveVm,
            const labelList& active
        ) const
        {
            BatchedKernelConfig kernel;
            kernel.dtSubstep = dt;
            kernel.vmStateI = voltageStateIndex();
            kernel.solveVm = solveVm;
            kernel.useExplicitEuler = !rushLarsen;
            kernel.useRushLarsen = rushLarsen;

            SolveModelHooks hooks(*this);
            SolveModelPolicy policy(hooks);
            CellScratch scratch
            (
                nStates_, nAlgebraics_, max(nHotPathSupport_, label(1)),
                rushLarsen
            );
            const label v = kernel.vmStateI;

            for (label cellI = first; cellI < first + count; ++cellI)
            {
                for (label stateI = 0; stateI < nStates_; ++stateI)
                {
                    scratch.stateValues[stateI] = state(cellI, stateI);
                    scratch.rateValues[stateI] = rate(cellI, stateI);
                }
                for (label slot = 0; slot < nHotPathSupport_; ++slot)
                {
                    scratch.supportValues[slot] = support(cellI, slot);
                }

                if (rushLarsen)
                {
                    policy.buildPredictorState(cellI, scratch, kernel);
                    policy.applyCorrectorState(scratch, kernel);
                }
                else
                {
                    policy.applyExplicitEulerStep(scratch, kernel);
                }
                if (!solveVm)
                {
                    scratch.stateValues[v] += dt*rate(cellI, v);
                }
                stabilizeStateValues(scratch.stateValues);

                if (active.empty())
                {
                    for (label stateI = 0; stateI < nStates_; ++stateI)
                    {
                        state(cellI, stateI) = scratch.stateValues[stateI];
                    }
                }
                else
                {
                    for (const label stateI : active)
                    {
                        state(cellI, stateI) = scratch.stateValues[stateI];
                    }
                }
            }
            hostStatesModified();
        }

        void announceCudaExecution() const
        {
#ifdef HAS_CUDA
            if (!cudaExecutionLogged_)
            {
                int device = 0;
                int devices = 0;
                if (cudaGetDevice(&device) != cudaSuccess
                 || cudaGetDeviceCount(&devices) != cudaSuccess)
                {
                    FatalErrorInFunction << "Cannot identify CUDA execution device"
                        << exit(FatalError);
                }
                Info<< type() << ": rank " << Pstream::myProcNo()
                    << " using CUDA device " << device << " of " << devices << nl;
                cudaExecutionLogged_ = true;
            }
#endif
        }

        batchedIonicModel
        (
            const dictionary& dict,
            const label nIntegrationPoints,
            const scalar initialDeltaT,
            const Switch solveVmWithinODESolver,
            const label nStates,
            const label nAlgebraics
        )
        :
            ionicModelGPU
            (
                dict,
                nIntegrationPoints,
                initialDeltaT,
                solveVmWithinODESolver
            ),
            nCells_(nIntegrationPoints),
            nStates_(nStates),
            nAlgebraics_(nAlgebraics),
            nHotPathSupport_(0),
            parallelCellUpdates_
            (
                dict.lookupOrDefault<Switch>("batchedParallelCells", false)
            ),
            parallelMinCells_
            (
                dict.lookupOrDefault<label>("batchedParallelMinCells", 256)
            ),
            persistAlgebraics_(true),
            core_(nIntegrationPoints, nStates, nAlgebraics),
            ioStates_(nIntegrationPoints),
            ioRates_(nIntegrationPoints),
            ioAlgebraics_(nIntegrationPoints),
            ioSynchronized_(false),
            transientAlgebraicsSynchronized_(false),
            ioEvaluationModelTime_(0.0),
            solveScratch_(),
            solveScratchThreads_(-1),
            solveScratchSupportSize_(-1),
            solveScratchGates_(false)
        {
            nativePlan_.configureNative(dict, nStates_, true);
            switch (nativePlan_.components.front().scheme)
            {
                case cellComponentIntegrator::euler:
                    integratorName_ = "euler"; break;
                case cellComponentIntegrator::rushLarsen:
                    integratorName_ = "RL1"; break;
                case cellComponentIntegrator::rushLarsen2:
                    integratorName_ = "RL2"; break;
                default:
                    integratorName_ = "adaptive";
            }

            const word backend =
                dict.lookupOrDefault<word>("batchedBackend", "auto");

            if (backend != "auto" && backend != "host" && backend != "cuda")
            {
                FatalIOErrorInFunction(dict)
                    << "Unknown batchedBackend '" << backend
                    << "'. Valid values are auto, host, cuda."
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

            if (parallelMinCells_ < 1)
            {
                parallelMinCells_ = 1;
            }

#ifndef _OPENMP
            if (parallelCellUpdates_)
            {
                WarningInFunction
                    << "batchedParallelCells was requested for ionic model "
                    << type()
                    << " but this library was built without OpenMP support. "
                    << "Falling back to serial cell loops." << nl;
                parallelCellUpdates_ = false;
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
#ifdef HAS_CUDA
            useDevice_ = selectCudaBackend();
#endif
        }

        bool useEulerIntegrator() const
        {
            if (integratorName_ == "euler" || integratorName_ == "adaptive")
            {
                return true;
            }

            if (integratorName_ == "RL1" || integratorName_ == "RL2")
            {
                return false;
            }

            FatalIOErrorInFunction(dict())
                << "Unknown integrator '" << integratorName_
                << "' for ionic model " << type()
                << ". Valid values are: euler, RL1, RL2."
                << exit(FatalIOError);
            return false;
        }

        void configurePersistentAlgebraics()
        {
            const bool requested =
                dict().lookupOrDefault<Switch>
                (
                    "storeBatchedAlgebraics",
                    persistentAlgebraicsRequested()
                );

            if (requested == persistAlgebraics_)
            {
                return;
            }

            persistAlgebraics_ = requested;
            ioSynchronized_ = false;

            if (persistAlgebraics_)
            {
                core_.setAlgebraicsStorageEnabled(true);
                ioAlgebraics_.setSize(nCells_);

                for (label cellI = 0; cellI < nCells_; ++cellI)
                {
                    ioAlgebraics_.set(cellI, new scalarField(nAlgebraics_, 0.0));
                }
            }
            else
            {
                core_.setAlgebraicsStorageEnabled(false);
                ioAlgebraics_.clear();
            }

            transientAlgebraicsSynchronized_ = false;
        }

        void prepareSolveScratch
        (
            const label nThreads,
            const label supportSize,
            const bool useGates
        ) const
        {
            if
            (
                solveScratchThreads_ == nThreads
             && solveScratchSupportSize_ == supportSize
             && solveScratchGates_ == useGates
             && solveScratch_.size() == nThreads
            )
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
                    new CellScratch
                    (
                        nStates_,
                        nAlgebraics_,
                        supportSize,
                        useGates
                    )
                );
            }

            solveScratchThreads_ = nThreads;
            solveScratchSupportSize_ = supportSize;
            solveScratchGates_ = useGates;
        }

        inline scalar& state(const label cellI, const label stateI) const
        {
            return core_.stateRef(cellI, stateI);
        }

        inline scalar& rate(const label cellI, const label stateI) const
        {
            return core_.rateRef(cellI, stateI);
        }

        inline scalar& algebraic(const label cellI, const label algI) const
        {
            return core_.algebraicRef(cellI, algI);
        }

        inline scalar& support(const label cellI, const label supportI) const
        {
            return core_.supportRef(cellI, supportI);
        }

        inline scalar* statesSoAData() const
        {
            return core_.statesSoAData();
        }

        inline scalar* ratesSoAData() const
        {
            return core_.ratesSoAData();
        }

        inline scalar* supportSoAData() const
        {
            return core_.supportSoAData();
        }

        inline scalar* algebraicsSoAData() const
        {
            return core_.algebraicsSoAData();
        }

        inline label nCells() const
        {
            return nCells_;
        }

        inline label nSubsteps() const
        {
            return nativePlan_.substeps;
        }

        //- Second-order Rush-Larsen (RL2)
        bool useRushLarsen2() const
        {
            return integratorName_ == "RL2";
        }

#ifdef HAS_CUDA
        //- One RL2 substep on the device, from the kernels of RL1.
        //  On entry d_states holds the start state and d_rates, d_support
        //  its evaluation at tSub. step(dt) advances d_states in place with
        //  the current rates and support; evaluateMidpoint(t) evaluates
        //  d_states at time t. fastStates: (state, support slot of its
        //  self-derivative) of the states with the exponential update.
        template<class EvaluateMidpoint, class Step>
        void rushLarsen2SubstepOnDevice
        (
            const scalar tSub,
            const scalar dtSubstep,
            const scalar tStart,
            const bool useVmExtrapolant,
            std::initializer_list<std::pair<int, int>> fastStates,
            EvaluateMidpoint&& evaluateMidpoint,
            Step&& step,
            // (state, other state, support slot of d rate[state]/d other)
            // of the states that are advanced together
            std::initializer_list<std::array<int, 3>> coupledTerms = {}
        )
        {
            BatchedFastStateMap fast;
            fast.nCoupled = 0;
            for (const std::array<int, 3>& term : coupledTerms)
            {
                if (fast.nCoupled == maxBatchedCoupledTerms)
                {
                    FatalErrorInFunction
                        << "More than " << maxBatchedCoupledTerms
                        << " coupled terms in ionic model " << type()
                        << exit(FatalError);
                }
                fast.coupledState[fast.nCoupled] = term[0];
                fast.coupledOther[fast.nCoupled] = term[1];
                fast.coupledSlot[fast.nCoupled] = term[2];
                ++fast.nCoupled;
            }
            fast.n = 0;
            for (const std::pair<int, int>& entry : fastStates)
            {
                if (fast.n == maxBatchedFastStates)
                {
                    FatalErrorInFunction
                        << "More than " << maxBatchedFastStates
                        << " fast states in ionic model " << type()
                        << exit(FatalError);
                }
                fast.state[fast.n] = entry.first;
                fast.slot[fast.n] = entry.second;
                ++fast.n;
            }

            const scalar tMid = tSub + 0.5*dtSubstep;

            // Half step to the midpoint
            cuda_.saveStartStates();
            step(0.5*dtSubstep);

            // Rates, gate steady states and time constants at the midpoint
            if (useVmExtrapolant)
            {
                cuda_.applyVmExtrapolant
                (
                    static_cast<double>(tMid),
                    static_cast<double>(tStart),
                    static_cast<std::size_t>(voltageStateIndex()),
                    static_cast<std::size_t>(nCells_)
                );
            }
            evaluateMidpoint(tMid);
            cuda_.correctMidpointRates
            (
                fast,
                static_cast<std::size_t>(nCells_)
            );

            // Full step from the start state
            cuda_.restoreStartStates();
            step(dtSubstep);
        }
#endif

        inline label nHotPathSupport() const
        {
            return nHotPathSupport_;
        }

        void setHotPathSupportSize(const label nSupport)
        {
            nHotPathSupport_ = max(nSupport, label(0));
            core_.setHotPathSupportSize(nHotPathSupport_);
            solveScratchSupportSize_ = -1;
        }

        void gatherCellState
        (
            const label cellI,
            scalarField& stateValues
        ) const
        {
            core_.gatherCellState(cellI, stateValues);
        }

        void scatterCellState
        (
            const label cellI,
            const scalarField& stateValues
        ) const
        {
            core_.scatterCellState(cellI, stateValues);
        }

        void scatterCellRatesAndAlgebraics
        (
            const label cellI,
            const scalarUList& rateValues,
            const scalarUList& algebraicValues
        ) const
        {
            core_.scatterCellRatesAndAlgebraics
            (
                cellI,
                rateValues,
                algebraicValues,
                persistAlgebraics_
            );
        }

        void scatterCellRates
        (
            const label cellI,
            const scalarUList& rateValues
        ) const
        {
            core_.scatterCellRates(cellI, rateValues);
        }

        void scatterCellSupport
        (
            const label cellI,
            const scalarUList& supportValues
        ) const
        {
            core_.scatterCellSupport(cellI, supportValues);
        }

        void syncCellToIO(const label cellI) const
        {
            scalarField& stateIO = ioStates_[cellI];
            scalarField& rateIO = ioRates_[cellI];

            for (label stateI = 0; stateI < nStates_; ++stateI)
            {
                stateIO[stateI] = state(cellI, stateI);
                rateIO[stateI] = rate(cellI, stateI);
            }

            if (!persistAlgebraics_)
            {
                return;
            }

            scalarField& algIO = ioAlgebraics_[cellI];
            for (label algI = 0; algI < nAlgebraics_; ++algI)
            {
                algIO[algI] = algebraic(cellI, algI);
            }
        }

        void syncAllToIO() const
        {
            for (label cellI = 0; cellI < nCells_; ++cellI)
            {
                syncCellToIO(cellI);
            }

            ioSynchronized_ = true;
            transientAlgebraicsSynchronized_ = persistAlgebraics_;
        }

        void markIODirty() const
        {
            ioSynchronized_ = false;
            transientAlgebraicsSynchronized_ = false;
        }

        void setIOEvaluationModelTime(const scalar modelTime) const
        {
            ioEvaluationModelTime_ = modelTime;
        }

        void ensureTransientAlgebraicsSynchronized() const
        {
            if (transientAlgebraicsSynchronized_)
            {
                return;
            }

            ensureIOSynchronized();

            if (ioAlgebraics_.size() != nCells_)
            {
                ioAlgebraics_.setSize(nCells_);

                for (label cellI = 0; cellI < nCells_; ++cellI)
                {
                    ioAlgebraics_.set(cellI, new scalarField(nAlgebraics_, 0.0));
                }
            }

            if (diagStateValues_.size() != nStates_)
            {
                diagStateValues_.setSize(nStates_);
                diagRateValues_.setSize(nStates_);
            }

            if (diagAlgebraicValues_.size() != nAlgebraics_)
            {
                diagAlgebraicValues_.setSize(nAlgebraics_);
            }

            for (label cellI = 0; cellI < nCells_; ++cellI)
            {
                gatherCellState(cellI, diagStateValues_);
                diagRateValues_ = 0.0;
                diagAlgebraicValues_ = 0.0;

                evaluateState
                (
                    cellI,
                    ioEvaluationModelTime_,
                    diagStateValues_,
                    diagRateValues_,
                    diagAlgebraicValues_
                );

                ioAlgebraics_[cellI] = diagAlgebraicValues_;
            }

            transientAlgebraicsSynchronized_ = true;
        }

        void ensureIOSynchronized() const
        {
            if (!ioSynchronized_)
            {
                syncAllToIO();
            }
        }

        void syncStatesFromIO() const
        {
            for (label cellI = 0; cellI < nCells_; ++cellI)
            {
                const scalarField& stateIO = ioStates_[cellI];
                const scalarField& rateIO = ioRates_[cellI];

                for (label stateI = 0; stateI < nStates_; ++stateI)
                {
                    state(cellI, stateI) = stateIO[stateI];
                    rate(cellI, stateI) = rateIO[stateI];
                }

                if (!persistAlgebraics_)
                {
                    continue;
                }

                const scalarField& algIO = ioAlgebraics_[cellI];
                for (label algI = 0; algI < nAlgebraics_; ++algI)
                {
                    algebraic(cellI, algI) = algIO[algI];
                }
            }
            hostStatesModified();
        }

        void clearTransientIOData() const
        {
            core_.clearTransientSolveData(persistAlgebraics_);
            transientAlgebraicsSynchronized_ = false;

            if (!persistAlgebraics_)
            {
                ioAlgebraics_.clear();
            }

            for (label cellI = 0; cellI < nCells_; ++cellI)
            {
                ioRates_[cellI] = 0.0;

                if (persistAlgebraics_)
                {
                    ioAlgebraics_[cellI] = 0.0;
                }
            }
        }

        bool persistentAlgebraicsEnabled() const
        {
            return persistAlgebraics_;
        }

        virtual label activeHotPathSupportSize
        (
            const bool useExplicitEuler
        ) const
        {
            return nHotPathSupport_;
        }

        virtual label voltageStateIndex() const override = 0;
        virtual scalar timeScaleFactor() const = 0;
        virtual scalar vmToState(const scalar vm) const = 0;
        virtual scalar ionicCurrentFromEvaluation
        (
            const scalarUList& algebraicValues
        ) const = 0;

        virtual scalar ionicCurrentFromHotPathSupport
        (
            const scalarUList& supportValues
        ) const
        {
            return ionicCurrentFromEvaluation(supportValues);
        }

        virtual scalar ionicCurrentFromHotPathSupport
        (
            const label cellI,
            const scalarUList& supportValues
        ) const
        {
            (void)cellI;
            return ionicCurrentFromHotPathSupport(supportValues);
        }

        scalar ionicCurrentFromHotPathSupportForCell
        (
            const label cellI,
            const scalarUList& supportValues
        ) const
        {
            return ionicCurrentFromHotPathSupport(cellI, supportValues);
        }

        virtual bool usesCompactSupport() const
        {
            return false;
        }

        virtual void evaluateState
        (
            const scalar modelTime,
            const scalarUList& stateValues,
            scalarUList& rateValues,
            scalarUList& algebraicValues
        ) const = 0;

        virtual void evaluateHotPathState
        (
            const scalar modelTime,
            const scalarUList& stateValues,
            scalarUList& rateValues,
            scalarUList& supportValues
        ) const
        {
            evaluateState(modelTime, stateValues, rateValues, supportValues);
        }

        virtual void evaluateState
        (
            const label cellI,
            const scalar modelTime,
            const scalarUList& stateValues,
            scalarUList& rateValues,
            scalarUList& algebraicValues
        ) const
        {
            (void)cellI;
            evaluateState(modelTime, stateValues, rateValues, algebraicValues);
        }

        virtual void evaluateHotPathState
        (
            const label cellI,
            const scalar modelTime,
            const scalarUList& stateValues,
            scalarUList& rateValues,
            scalarUList& supportValues
        ) const
        {
            (void)cellI;
            evaluateHotPathState
            (
                modelTime,
                stateValues,
                rateValues,
                supportValues
            );
        }

        void evaluateHotPathStateForCell
        (
            const label cellI,
            const scalar modelTime,
            const scalarUList& stateValues,
            scalarUList& rateValues,
            scalarUList& supportValues
        ) const
        {
            evaluateHotPathState
            (
                cellI,
                modelTime,
                stateValues,
                rateValues,
                supportValues
            );
        }

        virtual bool rushLarsenParameters
        (
            const label stateI,
            const scalarUList& stateValues,
            const scalarUList& rateValues,
            const scalarUList& algebraicValues,
            scalar& steadyState,
            scalar& tau
        ) const
        {
            return false;
        }

        virtual bool rushLarsenParametersFromHotPathSupport
        (
            const label stateI,
            const scalarUList& stateValues,
            const scalarUList& rateValues,
            const scalarUList& supportValues,
            scalar& steadyState,
            scalar& tau
        ) const
        {
            return rushLarsenParameters
            (
                stateI,
                stateValues,
                rateValues,
                supportValues,
                steadyState,
                tau
            );
        }

        virtual bool rushLarsenParametersFromHotPathSupport
        (
            const label cellI,
            const label stateI,
            const scalarUList& stateValues,
            const scalarUList& rateValues,
            const scalarUList& supportValues,
            scalar& steadyState,
            scalar& tau
        ) const
        {
            (void)cellI;
            return rushLarsenParametersFromHotPathSupport
            (
                stateI,
                stateValues,
                rateValues,
                supportValues,
                steadyState,
                tau
            );
        }

        bool rushLarsenParametersFromHotPathSupportForCell
        (
            const label cellI,
            const label stateI,
            const scalarUList& stateValues,
            const scalarUList& rateValues,
            const scalarUList& supportValues,
            scalar& steadyState,
            scalar& tau
        ) const
        {
            return rushLarsenParametersFromHotPathSupport
            (
                cellI,
                stateI,
                stateValues,
                rateValues,
                supportValues,
                steadyState,
                tau
            );
        }

        //- Self-derivative of a fast non-gate state; false if it has none
        virtual bool selfDerivativeFromHotPathSupport
        (
            const label stateI,
            const scalarUList& supportValues,
            scalar& selfDerivative
        ) const
        {
            (void)stateI;
            (void)supportValues;
            (void)selfDerivative;
            return false;
        }

        //- Pair pairI of fast states that are advanced together in RL1 and
        //  RL2 (coupledPairStep): the two states and the support slots of
        //  the 2x2 Jacobian of their rates. false when there is no such pair.
        virtual bool coupledPairSupport
        (
            const label pairI,
            label& stateA,
            label& stateB,
            label& slotAA,
            label& slotAB,
            label& slotBA,
            label& slotBB
        ) const
        {
            (void)pairI;
            (void)stateA;
            (void)stateB;
            (void)slotAA;
            (void)slotAB;
            (void)slotBA;
            (void)slotBB;
            return false;
        }

        bool selfDerivativeFromHotPathSupportForCell
        (
            const label cellI,
            const label stateI,
            const scalarUList& supportValues,
            scalar& selfDerivative
        ) const
        {
            (void)cellI;
            return selfDerivativeFromHotPathSupport
            (
                stateI,
                supportValues,
                selfDerivative
            );
        }

        virtual void stabilizeStateValues(scalarUList& stateValues) const
        {}

        virtual void stabilizeCellState(const label cellI) const
        {}

        virtual const PtrList<scalarField>* ioStatesPtr() const override
        {
            if (!ioSynchronized_)
            {
                prepareIOAccess(wordList(), false);
            }
            ensureIOSynchronized();
            return &ioStates_;
        }

        virtual bool setStates(const UList<scalarField>& states) override
        {
            if (ioStates_.size() != states.size())
            {
                return false;
            }

            forAll(states, cellI)
            {
                if (states[cellI].size() != nStates_)
                {
                    return false;
                }
            }

            prepareIOAccess(wordList(), false);
            ensureIOSynchronized();

            forAll(states, cellI)
            {
                ioStates_[cellI] = states[cellI];
            }

            syncStatesFromIO();
            clearTransientIOData();
            markIODirty();
            return true;
        }

        virtual const PtrList<scalarField>* ioAlgebraicPtr() const override
        {
            if (!transientAlgebraicsSynchronized_)
            {
                return nullptr;
            }

            ensureIOSynchronized();
            return &ioAlgebraics_;
        }

#ifdef HAS_CUDA
        virtual void prepareSignalAccess() const override
        {
            // States only: the rates stay on the device
            synchronizeCudaStatesAndSupport();
        }
#endif

        virtual void prepareIOAccess
        (
            const wordList& requestedNames,
            const bool needsAlgebraics
        ) const override
        {
#ifdef HAS_CUDA
            synchronizeCudaStatesAndSupport();
            if (useDevice_ && cuda_.allocated && !cuda_.hostDirty
             && gpuSelectionNeedsRates(requestedNames))
            {
                cuda_.syncRatesDeviceToHost
                (
                    ratesSoAData(), nStates_, nCells_
                );
            }
#else
            (void)requestedNames;
#endif
            if (needsAlgebraics)
            {
                ensureTransientAlgebraicsSynchronized();
            }
        }

        virtual const PtrList<scalarField>* ioRatesPtr() const override
        {
            ensureIOSynchronized();
            return &ioRates_;
        }

        virtual label ioNumStates() const override
        {
            return nStates_;
        }

        virtual label ioNumAlgebraic() const override
        {
            return nAlgebraics_;
        }

        virtual label gpuCellCount() const override
        {
            return nCells_;
        }

        virtual scalar gpuStateValue
        (
            const label cellI,
            const label stateI
        ) const override
        {
            return state(cellI, stateI);
        }

        virtual scalar gpuRateValue
        (
            const label cellI,
            const label stateI
        ) const override
        {
            return rate(cellI, stateI);
        }

        virtual void gpuGatherCellState
        (
            const label cellI,
            scalarField& stateValues
        ) const override
        {
            gatherCellState(cellI, stateValues);
        }

        // A standalone batch keeps the full native state (including
        // T-World's mechanical slots) and integrates each point adaptively.
        void advanceAdaptive
        (
            scalar start, scalar dt, const scalarField& Vm, scalarField& Im
        )
        {
            const scalar from = start*timeScaleFactor();
            const scalar interval = dt*timeScaleFactor();
            const scalar to = from+interval;
            const label v = voltageStateIndex();
            const bool prescribed = !solveVmWithinODESolver();
            if (prescribed) buildVmExtrapolant(dt, interval, Vm, v);
            if (!adaptive_)
            {
                adaptiveAlgebraics_.setSize(nAlgebraics_);
                adaptive_.reset(new cellPointEquations
                (
                    nStates_,
                    [this, prescribed, v](label i, scalar t, const scalarField& y, scalarField& r)
                    {
                        r = 0;
                        adaptiveAlgebraics_ = 0;
                        evaluateState(i, t, y, r, adaptiveAlgebraics_);
                        if (prescribed) r[v] = vmStateRate_[i];
                    },
                    dict().subDict("ODESolver")
                ));
            }
            scalarField y(nStates_), rates(nStates_);
            for (label i=0; i<nCells_; ++i)
            {
                gatherCellState(i, y);
                if (prescribed) y[v] = vmStateStart_[i];
                scalar& h = step()[i];
                h = min(h, interval);
                adaptive_->solve(i, from, to, y, h);
                stabilizeStateValues(y);
                rates = 0;
                adaptiveAlgebraics_ = 0;
                evaluateState(i, to, y, rates, adaptiveAlgebraics_);
                if (prescribed) rates[v] = 0;
                scatterCellState(i, y);
                scatterCellRatesAndAlgebraics(i, rates, adaptiveAlgebraics_);
                Im[i] = ionicCurrentFromEvaluation(adaptiveAlgebraics_);
            }
            markIODirty();
            setIOEvaluationModelTime(to);
        }

        template<class Model>
        void solveODEImpl
        (
            const Model& model,
            const scalar stepStartTime,
            const scalar deltaT,
            const scalarField& Vm,
            scalarField& Im
        )
        {
            if (nativePlan_.adaptive())
            {
                advanceAdaptive(stepStartTime, deltaT, Vm, Im);
                return;
            }
            using ModelHooks = BatchedKernelModelHooksView<Model>;
            using ModelPolicy =
                BatchedKernelModelPolicy<ModelHooks, SolveFieldBuffer>;

            const bool emitDebugSample = debugPrintedNames().size();
            const scalar tStart = stepStartTime*timeScaleFactor();
            const scalar dtModel = deltaT*timeScaleFactor();
            const scalar tEnd = tStart + dtModel;
            const scalar dtSubstep = dtModel/scalar(nativePlan_.substeps);
            const label vmStateI = voltageStateIndex();
            SolveKernelConfig kernel;
            kernel.dtSubstep = dtSubstep;
            kernel.vmStateI = vmStateI;
            kernel.solveVm = solveVmWithinODESolver();
            kernel.useExplicitEuler = integratorName_ == "euler";
            kernel.useRushLarsen2 = integratorName_ == "RL2";
            kernel.useRushLarsen =
                integratorName_ == "RL1" || kernel.useRushLarsen2;

            if (hasVmRate() && !kernel.solveVm)
            {
                buildVmExtrapolant(deltaT, dtModel, Vm, vmStateI);
                kernel.vmStateStart = vmStateStart_.cdata();
                kernel.vmStateRate = vmStateRate_.cdata();
                kernel.tStartModel = tStart;
            }

            const label sampleCell =
                emitDebugSample ? sampleIntegrationPoint(nCells_) : -1;
            const label hotPathSupportSize =
                activeHotPathSupportSize(kernel.useExplicitEuler);
            const bool parallelCellLoops = useParallelCellLoops();
            const label nCellLoopThreads =
                parallelCellLoops ? maxCellLoopThreads() : 1;

            prepareSolveScratch
            (
                nCellLoopThreads,
                hotPathSupportSize,
                !kernel.useExplicitEuler
            );

            SolveStorageBackend storageBackend
            (
                nCells_,
                nStates_,
                core_.statesField(),
                step()
            );
            ModelHooks modelHooks(model);
            ModelPolicy modelPolicy(modelHooks);
            BatchedKernelHostBackend
            <
                SolveStorageBackend,
                ModelPolicy,
                SolveFieldBuffer,
                SolveStepBuffer
            > backend(storageBackend, modelPolicy);
            BatchedKernelExecutor
            <
                BatchedKernelHostBackend
                <
                    SolveStorageBackend,
                    ModelPolicy,
                    SolveFieldBuffer,
                    SolveStepBuffer
                >,
                SolveKernelConfig,
                CellScratch
            > executor
            (
                backend,
                kernel,
                parallelCellLoops,
                solveScratch_
            );

            executor.syncVmInputs(Vm);

            markIODirty();
            setIOEvaluationModelTime(tStart);

            executor.emitDebugSample(sampleCell, tStart, tEnd, dtModel);
            executor.advanceSubsteps(tStart, tEnd, Im);
            hostStatesModified();

            setIOEvaluationModelTime(tEnd);

            if (sampleCell >= 0 && sampleCell < nCells_)
            {
                debugPrintFields(sampleCell, tStart, tEnd, dtModel);
            }

            clearVmRate();
        }

public:
    bool isBatched() const override { return true; }

        virtual bool supportsRestartState() const override
        {
            return true;
        }

        virtual bool readRestartState(const fvMesh& mesh) override
        {
            prepareIOAccess(wordList(), false);
            ensureIOSynchronized();

            const bool loaded = restartStateIO::readStates
            (
                mesh, type(), restartStateName(), nStates_, ioStates_,
                restartStateBlock()
            );

            if (!loaded)
            {
                return false;
            }

            syncStatesFromIO();
            clearTransientIOData();
            markIODirty();
            return true;
        }

        virtual void writeRestartState(const fvMesh& mesh) const override
        {
            prepareIOAccess(wordList(), false);
            markIODirty();
            ensureIOSynchronized();
            restartStateIO::writeStates
            (
                mesh, type(), restartStateName(), nStates_, ioStates_,
                restartStateBlock()
            );
        }

        virtual void refreshRestartState
        (
            const scalar t,
            const scalarField& Vm
        ) override
        {
            prepareIOAccess(wordList(), false);
            scalarField Im(Vm.size(), 0.0);
            const scalar modelTime = t*timeScaleFactor();
            const label vmStateI = voltageStateIndex();
            const bool useExplicitEuler = nativePlan_.components.front().scheme == cellComponentIntegrator::euler;
            const label supportSize = activeHotPathSupportSize(useExplicitEuler);
            scalarField stateValues(nStates_, 0.0);
            scalarField rateValues(nStates_, 0.0);
            scalarField supportValues(max(supportSize, label(1)), 0.0);

            for (label cellI = 0; cellI < nCells_; ++cellI)
            {
                gatherCellState(cellI, stateValues);
                if (!solveVmWithinODESolver())
                {
                    stateValues[vmStateI] = vmToState(Vm[cellI]);
                    state(cellI, vmStateI) = stateValues[vmStateI];
                }

                rateValues = 0.0;
                supportValues = 0.0;
                evaluateHotPathStateForCell
                (
                    cellI, modelTime, stateValues, rateValues, supportValues
                );

                for (label stateI = 0; stateI < nStates_; ++stateI)
                {
                    rate(cellI, stateI) = rateValues[stateI];
                }

                Im[cellI] =
                    ionicCurrentFromHotPathSupportForCell(cellI, supportValues);
            }

            hostStatesModified();
            markIODirty();
            setIOEvaluationModelTime(modelTime);
            prepareIOAccess(wordList(), true);
        }

        //- Vm follows its linear extrapolant when a rate is supplied
        virtual bool supportsVmRateCoupling() const override
        {
            return true;
        }

        //- Iion is a pure function of the batched state
        virtual bool supportsIonicCurrentEvaluation() const override
        {
            return true;
        }

        //- Recompute Im from the stored state paired with the supplied Vm
        virtual void evaluateIonicCurrent
        (
            const scalar t,
            const scalarField& Vm,
            scalarField& Im
        ) override
        {
            // SBDF2 asks for a current refresh after the tissue Vm solve.
            // A CUDA solve leaves the authoritative ionic state on device;
            // derived GPU models synchronize it to the host in this hook.
            prepareIOAccess(wordList(), false);

            const scalar modelTime = t*timeScaleFactor();
            const label vmStateI = voltageStateIndex();
            const bool useExplicitEuler = nativePlan_.components.front().scheme == cellComponentIntegrator::euler;
            const label supportSize =
                activeHotPathSupportSize(useExplicitEuler);

            scalarField stateValues(nStates_, 0.0);
            scalarField rateValues(nStates_, 0.0);
            scalarField supportValues(max(supportSize, label(1)), 0.0);

            for (label cellI = 0; cellI < nCells_; ++cellI)
            {
                gatherCellState(cellI, stateValues);

                if (!solveVmWithinODESolver())
                {
                    stateValues[vmStateI] = vmToState(Vm[cellI]);
                }

                rateValues = 0.0;
                supportValues = 0.0;

                evaluateHotPathStateForCell
                (
                    cellI,
                    modelTime,
                    stateValues,
                    rateValues,
                    supportValues
                );

                Im[cellI] =
                    ionicCurrentFromHotPathSupportForCell(cellI, supportValues);
            }
        }


        virtual label nEqns() const override
        {
            return nStates_;
        }

        virtual void importFields
        (
            const volScalarField& Vm,
            const wordList& fieldNames,
            const PtrList<volScalarField>& inFields
        ) override
        {
            prepareIOAccess(wordList(), false);
            ensureIOSynchronized();
            ionicModel::importFields(Vm, fieldNames, inFields);
            clearTransientIOData();
            syncStatesFromIO();
            ioSynchronized_ = true;
        }

        virtual void solveODE
        (
            const scalar stepStartTime,
            const scalar deltaT,
            const scalarField& Vm,
            scalarField& Im
        ) override
        {
            solveODEImpl(*this, stepStartTime, deltaT, Vm, Im);
        }
};

} // End namespace Foam

#endif

// ************************************************************************* //
