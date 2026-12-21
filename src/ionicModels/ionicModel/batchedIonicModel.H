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
#include "ionicModel.H"
#include "ionicVariableCompatibility.H"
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
    public ionicModel,
    private cellPointRates
{
    template<class Model, class FieldBuffer>
    friend class BatchedKernelModelPolicy;
    template<class Model, class KernelConfig, class CellScratch>
    friend class BatchedKernelExecutor;

    // Private Data

        label nCells_;
        label nStates_;
        label nAlgebraics_;
        label nHotPathSupport_;
        cellIntegrationPlan nativePlan_;
        //- euler, RL1, RL2 or adaptive, from the ODESolver dictionary
        word integratorName_;
        autoPtr<cellPointEquations> adaptive_;
        mutable scalarField adaptiveAlgebraics_;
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

        bool cudaExecutionLogged_ = false;


    // Private Member Functions

        using SolveFieldBuffer = scalarField;
        using SolveKernelConfig = BatchedKernelConfig;
        using CellScratch = BatchedKernelScratchT<SolveFieldBuffer>;

        mutable PtrList<CellScratch> solveScratch_;
        mutable label solveScratchThreads_;
        mutable label solveScratchSupportSize_;
        mutable bool solveScratchGates_;

protected:

        //- Per-cell linear Vm extrapolant, in model state/time units
        mutable scalarField vmStateStart_;
        mutable scalarField vmStateRate_;

        //- Mounted fixed-step interval, in model time units
        SolveKernelConfig reactionKernel_;
        scalar reactionStart_ = 0;
        scalar reactionStep_ = 0;

        //- Build the Vm extrapolant for the step in model state/time units
        void buildVmExtrapolant
        (
            const scalar deltaT,
            const scalar dtModel,
            const scalarField& Vm
        ) const
        {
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

private:

        static label maxCellLoopThreads()
        {
#ifdef _OPENMP
            return omp_get_max_threads();
#else
            return 1;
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


        const ionicModelIO::SelectionPlan& selectedPlanForIO
        (
            const wordList& names,
            ionicModelIO::SelectedMapCache& cache
        ) const
        {
            const char* const* stateNames = ioStateNames();
            const char* const* algNames = ioAlgebraicNames();
            const label nStates = ioNumStates();
            const label nAlg = ioNumAlgebraic();

            const bool cacheHit =
                   cache.valid
                && cache.stateNamesPtr == static_cast<const void*>(stateNames)
                && cache.algNamesPtr == static_cast<const void*>(algNames)
                && cache.nStates == nStates
                && cache.nAlg == nAlg
                && ionicVariableCompatibility::sameWordList
                   (
                       cache.exportedNames,
                       names
                   );

            if (!cacheHit)
            {
                cache.stateNamesPtr = static_cast<const void*>(stateNames);
                cache.algNamesPtr = static_cast<const void*>(algNames);
                cache.nStates = nStates;
                cache.nAlg = nAlg;
                cache.exportedNames = names;

                List<label> stateIndex;
                List<label> algIndex;
                List<label> rateIndex;
                ionicModelIO::mapVariableNames
                (
                    names,
                    stateNames,
                    nStates,
                    algNames,
                    nAlg,
                    stateIndex,
                    algIndex,
                    rateIndex
                );

                cache.plan.names = names;
                cache.plan.source.setSize(names.size());
                cache.plan.index.setSize(names.size());

                forAll(names, k)
                {
                    if
                    (
                        names[k] == "Vm"
                     || ionicVariableCompatibility::isVmLikeName(names[k])
                    )
                    {
                        cache.plan.source[k] = ionicModelIO::COL_VM;
                        cache.plan.index[k] = 0;
                    }
                    else if (stateIndex[k] >= 0)
                    {
                        cache.plan.source[k] = ionicModelIO::COL_STATE;
                        cache.plan.index[k] = stateIndex[k];
                    }
                    else if (rateIndex[k] >= 0)
                    {
                        cache.plan.source[k] = ionicModelIO::COL_RATE;
                        cache.plan.index[k] = rateIndex[k];
                    }
                    else
                    {
                        cache.plan.source[k] = ionicModelIO::COL_ALGEBRAIC;
                        cache.plan.index[k] = algIndex[k];
                    }
                }

                cache.valid = true;
            }

            return cache.plan;
        }

        scalar transformedVmForCellWrite(const label cellI) const
        {
            const auto transformVm = ioVmTransform();

            if (!transformVm)
            {
                return state(cellI, voltageStateIndex());
            }

            scalarField stateValues(ioNumStates(), 0.0);
            gatherCellState(cellI, stateValues);
            return transformVm(stateValues);
        }

        scalar transformedVmForCell
        (
            const label cellI,
            scalarField& stateValues
        ) const
        {
            const auto transformVm = ioVmTransform();

            if (!transformVm)
            {
                return state(cellI, voltageStateIndex());
            }

            gatherCellState(cellI, stateValues);
            return transformVm(stateValues);
        }

        scalar selectedCellValueForIO
        (
            const label cellI,
            const label source,
            const label index
        ) const
        {
            if (source == ionicModelIO::COL_STATE)
            {
                return state(cellI, index);
            }

            if (source == ionicModelIO::COL_RATE)
            {
                return rate(cellI, index);
            }

            FatalErrorInFunction
                << "Direct GPU-aware I/O does not support source id "
                << source << " for ionic model " << type() << "."
                << exit(FatalError);

            return 0.0;
        }

        //- Fill outFields from the selected state and rate columns; false
        //  when the selection is empty or needs algebraics, in which case
        //  the generic ionicModel export applies
        bool exportSelected
        (
            const wordList& names,
            ionicModelIO::SelectedMapCache& cache,
            PtrList<volScalarField>& outFields
        ) const
        {
            const bool needsAlgebraics =
                !names.size() || gpuSelectionNeedsAlgebraics(names);
            prepareIOAccess(names, needsAlgebraics);

            if (!names.size() || needsAlgebraics)
            {
                return false;
            }

            const ionicModelIO::SelectionPlan& plan =
                selectedPlanForIO(names, cache);
            scalarField stateValues(ioNumStates(), 0.0);

            if (outFields.size() != plan.source.size())
            {
                FatalErrorInFunction
                    << "Mismatch between selected export variables ("
                    << plan.source.size() << ") and allocated output fields ("
                    << outFields.size() << ")."
                    << exit(FatalError);
            }

            forAll(outFields, fieldI)
            {
                const label source = plan.source[fieldI];
                const label index = plan.index[fieldI];
                volScalarField& outField = outFields[fieldI];

                for (label cellI = 0; cellI < nCells_; ++cellI)
                {
                    outField[cellI] =
                        (source == ionicModelIO::COL_VM)
                      ? transformedVmForCell(cellI, stateValues)
                      : selectedCellValueForIO(cellI, source, index);
                }

                outField.correctBoundaryConditions();
            }

            return true;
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
                        << " (euler, RL1 or RL2) in ODESolver"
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

        // A cell system on the host advances the host arrays. From then on
        // this model stays on the host.
        void releaseDeviceForSharedCellSystem()
        {
#ifdef HAS_CUDA
            if (!useDevice_) return;
            if (dict().lookupOrDefault<word>("batchedBackend", "auto") == "cuda")
            {
                FatalIOErrorInFunction(dict())
                    << "batchedBackend cuda is not available for " << type()
                    << " in this cell system, which runs on the host: a"
                    << " member is on the host or cannot integrate on the"
                    << " device (an adaptive solver, troponin feedback, or a"
                    << " cell that integrates its own voltage). Use"
                    << " batchedBackend auto or host." << exit(FatalIOError);
            }
            synchronizeCudaStatesAndSupport();
            useDevice_ = false;
#endif
        }

        void announceCudaExecution()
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

        bool gpuSelectionNeedsAlgebraics(const wordList& names) const
        {
            if (!names.size())
            {
                return false;
            }

            return selectionNeedsAlgebraics(names);
        }

        bool gpuSelectionNeedsRates(const wordList& names) const
        {
            if (!names.size())
            {
                return true;
            }

            if (!hasIOMetadata())
            {
                return false;
            }

            List<label> stateIndex;
            List<label> algIndex;
            List<label> rateIndex;
            ionicModelIO::mapVariableNames
            (
                names,
                ioStateNames(),
                ioNumStates(),
                ioAlgebraicNames(),
                ioNumAlgebraic(),
                stateIndex,
                algIndex,
                rateIndex
            );

            forAll(names, k)
            {
                if (rateIndex[k] >= 0)
                {
                    return true;
                }
            }

            return false;
        }

        bool selectionNeedsAlgebraics(const wordList& names) const
        {
            if (!names.size() || !hasIOMetadata())
            {
                return false;
            }

            List<label> stateIndex;
            List<label> algIndex;
            List<label> rateIndex;
            ionicModelIO::mapVariableNames
            (
                names,
                ioStateNames(),
                ioNumStates(),
                ioAlgebraicNames(),
                ioNumAlgebraic(),
                stateIndex,
                algIndex,
                rateIndex
            );

            forAll(names, k)
            {
                if (stateIndex[k] < 0 && rateIndex[k] < 0 && algIndex[k] >= 0)
                {
                    return true;
                }
            }

            return false;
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
            ionicModel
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
            nativePlan_.configure({{dict, nStates_, true}}, true);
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
        //  d_states at time t. fast: the states whose rate at the start
        //  state comes from the linearisation about the midpoint.
        template<class EvaluateMidpoint, class Step>
        void rushLarsen2SubstepOnDevice
        (
            const scalar tSub,
            const scalar dtSubstep,
            const scalar tStart,
            const bool useVmExtrapolant,
            const BatchedFastStateMap& fast,
            EvaluateMidpoint&& evaluateMidpoint,
            Step&& step
        ) const
        {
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

        virtual label voltageStateIndex() const = 0;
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

        //- Hot-path evaluation with the signals of the other models of a
        //  shared cell system. A model whose equations read none of them
        //  keeps this default.
        virtual void evaluateHotPathStateWithSignals
        (
            const label cellI,
            const scalar modelTime,
            const scalarUList& stateValues,
            scalarUList& rateValues,
            scalarUList& supportValues,
            const cellSignals&,
            const unsigned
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

        void evaluateHotPathStateForCell
        (
            const label cellI,
            const scalar modelTime,
            const scalarUList& stateValues,
            scalarUList& rateValues,
            scalarUList& supportValues,
            const cellSignals* lane = nullptr,
            const unsigned exchanges = 0
        ) const
        {
            if (lane)
            {
                evaluateHotPathStateWithSignals
                (
                    cellI,
                    modelTime,
                    stateValues,
                    rateValues,
                    supportValues,
                    *lane,
                    exchanges
                );
                return;
            }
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

        //- Host states current for signal(); called for every cell, so a
        //  device model only copies what the signals read (the states)
        virtual void prepareSignalAccess() const
        {
#ifdef HAS_CUDA
            // States only: the rates stay on the device
            synchronizeCudaStatesAndSupport();
#else
            prepareIOAccess(wordList(), false);
#endif
        }

        virtual void prepareIOAccess
        (
            const wordList& requestedNames,
            const bool needsAlgebraics
        ) const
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

        void pointRates
        (
            label i, scalar t, const scalarField& y, scalarField& r
        ) const override
        {
            r = 0;
            adaptiveAlgebraics_ = 0;
            evaluateState(i, t, y, r, adaptiveAlgebraics_);
            if (!solveVmWithinODESolver()) r[voltageStateIndex()] = vmStateRate_[i];
        }

        //- Evaluate the ionic current of every cell at its stored state with
        //  the supplied Vm; storeEvaluation also keeps Vm in the state and
        //  the rates
        void evaluateCurrentAtStates
        (
            const scalar modelTime,
            const scalarField& Vm,
            scalarField& Im,
            const bool storeEvaluation
        ) const
        {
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
                    if (storeEvaluation)
                    {
                        state(cellI, vmStateI) = stateValues[vmStateI];
                    }
                }

                rateValues = 0.0;
                supportValues = 0.0;
                evaluateHotPathStateForCell
                (
                    cellI, modelTime, stateValues, rateValues, supportValues
                );

                if (storeEvaluation)
                {
                    for (label stateI = 0; stateI < nStates_; ++stateI)
                    {
                        rate(cellI, stateI) = rateValues[stateI];
                    }
                }

                Im[cellI] =
                    ionicCurrentFromHotPathSupportForCell(cellI, supportValues);
            }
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
            if (prescribed) buildVmExtrapolant(dt, interval, Vm);
            if (!adaptive_)
            {
                adaptiveAlgebraics_.setSize(nAlgebraics_);
                adaptive_.reset(new cellPointEquations
                (
                    *this, nStates_, dict().subDict("ODESolver")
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

        bool adaptiveReaction() const
        {
            return nativePlan_.adaptive();
        }

        //- Model time at the start of substep k of the mounted interval
        scalar reactionTime(const label k) const
        {
            return reactionStart_ + scalar(k)*reactionKernel_.dtSubstep;
        }

public:

        // Mounted fixed-step interval: the cells take the steps of
        // solveODEImpl, with its time arithmetic, Vm extrapolant, per-cell
        // substep and end evaluation (BatchedKernelModelPolicy).

        void beginReaction
        (
            scalar start, scalar dt, const scalarField* Vm
        ) override
        {
            if (adaptiveReaction())
            {
                ionicModel::beginReaction(start, dt, Vm);
                return;
            }
            reactionStart_ = start*timeScaleFactor();
            reactionStep_ = dt*timeScaleFactor();
            SolveKernelConfig& kernel = reactionKernel_;
            kernel = SolveKernelConfig();
            kernel.dtSubstep = reactionStep_/scalar(nativePlan_.substeps);
            kernel.vmStateI = voltageStateIndex();
            kernel.solveVm = solveVmWithinODESolver();
            kernel.useExplicitEuler = integratorName_ == "euler";
            kernel.useRushLarsen2 = integratorName_ == "RL2";
            kernel.useRushLarsen =
                integratorName_ == "RL1" || kernel.useRushLarsen2;
            const bool parallelCellLoops = useParallelCellLoops();
            if (Vm && !kernel.solveVm)
            {
                BatchedKernelExecutor<batchedIonicModel, SolveKernelConfig, CellScratch>
                    executor
                    (
                        *this, step(), kernel, parallelCellLoops, solveScratch_
                    );
                executor.syncVmInputs(*Vm);
                if (hasVmRate())
                {
                    buildVmExtrapolant(dt, reactionStep_, *Vm);
                    kernel.vmStateStart = vmStateStart_.cdata();
                    kernel.vmStateRate = vmStateRate_.cdata();
                    kernel.tStartModel = reactionStart_;
                }
            }
            prepareSolveScratch
            (
                parallelCellLoops ? maxCellLoopThreads() : 1,
                activeHotPathSupportSize(kernel.useExplicitEuler),
                !kernel.useExplicitEuler
            );
            markIODirty();
            setIOEvaluationModelTime(reactionStart_);
        }

        //- Vm of the lanes at their substep, before the states are published
        void reactionVoltage(const cellBatch& batch) const
        {
            const SolveKernelConfig& kernel = reactionKernel_;
            if (kernel.solveVm || !kernel.vmStateRate) return;
            const scalar t = reactionTime(batch.substep);
            for (label k=0; k<batch.count; ++k)
            {
                const label cellI = batch.point(k);
                state(cellI, kernel.vmStateI) =
                    BatchedKernelModelPolicy<batchedIonicModel, SolveFieldBuffer>
                    ::extrapolatedVm(cellI, t, kernel);
            }
        }

        //- One substep of the lanes, with the signals the other models
        //  published for it: reactionAdvanceImpl(*this, batch) in the final
        //  class, so that the model's overrides are called without dispatch
        virtual void reactionAdvance(const cellBatch& batch) const = 0;

        //- End of the interval of cell i: endReactionImpl(*this, ...) in the
        //  final class
        scalar endReaction
        (
            label i,
            const cellOdeInputs& input,
            const cellSignals& stage,
            unsigned exchanges
        ) override = 0;

protected:

        template<class Model>
        void reactionAdvanceImpl(const Model& model, const cellBatch& batch) const
        {
            const BatchedKernelModelPolicy<Model, SolveFieldBuffer>
                policy(model);
            const SolveKernelConfig& kernel = reactionKernel_;
            const scalar t = reactionTime(batch.substep);
            CellScratch& scratch = solveScratch_[batchedCellLoopThread()];
            for (label k=0; k<batch.count; ++k)
            {
                const label cellI = batch.point(k);
                const cellOdeInputs& input = batch.inputs[k];
                gatherCellState(cellI, scratch.stateValues);
                policy.advanceSubstep
                (
                    cellI,
                    t,
                    scratch,
                    kernel,
                    [&](const scalar time)
                    {
                        return trialTime
                        (
                            stimulusProtocol(), input, time,
                            1000*time/timeScaleFactor()
                        );
                    },
                    &batch.signals[k],
                    batch.exchanges
                );
                scatterCellState(cellI, scratch.stateValues);
                recordStep(cellI, kernel.dtSubstep);
            }
        }

        template<class Model>
        scalar endReactionImpl
        (
            const Model& model,
            label i,
            const cellOdeInputs& input,
            const cellSignals& stage,
            unsigned exchanges
        )
        {
            if (adaptiveReaction())
            {
                return ionicModel::endReaction(i, input, stage, exchanges);
            }
            const BatchedKernelModelPolicy<Model, SolveFieldBuffer>
                policy(model);
            const scalar tEnd = reactionStart_ + reactionStep_;
            CellScratch& scratch = solveScratch_[batchedCellLoopThread()];
            gatherCellState(i, scratch.stateValues);
            const scalar current = policy.endStep
            (
                i,
                trialTime
                (
                    stimulusProtocol(), input, tEnd,
                    1000*tEnd/timeScaleFactor()
                ),
                scratch,
                reactionKernel_,
                &stage,
                exchanges
            );
            scatterCellState(i, scratch.stateValues);
            return current;
        }

public:

        void finishReaction() override
        {
            if (adaptiveReaction()) return;
            markIODirty();
            setIOEvaluationModelTime(reactionStart_ + reactionStep_);
            hostStatesModified();
        }

protected:

        //- Host step of the model: solveODEImpl(*this, ...) in the final
        //  class, so that the model's overrides are called without dispatch
        virtual void solveOnHost
        (
            const scalar stepStartTime,
            const scalar deltaT,
            const scalarField& Vm,
            scalarField& Im
        ) = 0;

#ifdef HAS_CUDA
        virtual void solveOnDevice
        (
            const scalar stepStartTime,
            const scalar deltaT,
            const scalarField& Vm,
            scalarField& Im
        ) = 0;
#endif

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
                buildVmExtrapolant(deltaT, dtModel, Vm);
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

            BatchedKernelExecutor<Model, SolveKernelConfig, CellScratch>
                executor(model, step(), kernel, parallelCellLoops, solveScratch_);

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

            evaluateCurrentAtStates(modelTime, Vm, Im, true);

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

            evaluateCurrentAtStates(t*timeScaleFactor(), Vm, Im, false);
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
#ifdef HAS_CUDA
            if (useDevice_ && !utilitiesMode())
            {
                solveOnDevice(stepStartTime, deltaT, Vm, Im);
                return;
            }
#endif
            solveOnHost(stepStartTime, deltaT, Vm, Im);
        }

        virtual void write(const scalar t, OFstream& os) const override
        {
            const wordList names = exportedFieldNames();
            const bool needsAlgebraics =
                !names.size() || gpuSelectionNeedsAlgebraics(names);
            prepareIOAccess(names, needsAlgebraics);

            if (!names.size() || needsAlgebraics)
            {
                ionicModel::write(t, os);
                return;
            }

            const ionicModelIO::SelectionPlan& plan =
                selectedPlanForIO(names, writeSelectedPlanCache_);
            scalar transformedVm = 0.0;
            bool hasTransformedVm = false;

            os << t;

            forAll(plan.source, k)
            {
                const label source = plan.source[k];
                const label index = plan.index[k];

                if (source == ionicModelIO::COL_VM)
                {
                    if (!hasTransformedVm)
                    {
                        transformedVm = transformedVmForCellWrite(0);
                        hasTransformedVm = true;
                    }

                    os << " " << transformedVm;
                }
                else
                {
                    os << " " << selectedCellValueForIO(0, source, index);
                }
            }

            os << nl;
        }

        virtual void exportStates
        (
            PtrList<volScalarField>& outFields
        ) override
        {
            const wordList names = exportedFieldNames();
            if (!exportSelected(names, exportSelectedPlanCache_, outFields))
            {
                ionicModel::exportStates(outFields);
            }
        }

        virtual void exportFields
        (
            const wordList& fieldNames,
            PtrList<volScalarField>& outFields
        ) const override
        {
            if
            (
                !exportSelected
                (
                    fieldNames,
                    exportTransferSelectedPlanCache_,
                    outFields
                )
            )
            {
                ionicModel::exportFields(fieldNames, outFields);
            }
        }

        virtual void debugPrintFields
        (
            label cellI,
            scalar t1,
            scalar t2,
            scalar step
        ) const override
        {
            const wordList names = debugPrintedNames();

            if (!names.size())
            {
                return;
            }

            const bool needsAlgebraics = gpuSelectionNeedsAlgebraics(names);
            prepareIOAccess(names, needsAlgebraics);

            if (needsAlgebraics)
            {
                ionicModel::debugPrintFields(cellI, t1, t2, step);
                return;
            }

            const ionicModelIO::SelectionPlan& plan =
                selectedPlanForIO(names, debugSelectedPlanCache_);
            scalarField stateValues(ioNumStates(), 0.0);

            Info<< "DEBUG cell=" << cellI
                << " t=" << t1 << "->" << t2;

            if (step >= 0)
            {
                Info<< " step=" << step;
            }

            forAll(names, k)
            {
                const label source = plan.source[k];
                const label index = plan.index[k];

                Info<< " " << names[k]
                    << "="
                    << (
                        source == ionicModelIO::COL_VM
                      ? transformedVmForCell(cellI, stateValues)
                      : selectedCellValueForIO(cellI, source, index)
                    );
            }

            Info<< nl;
        }

        virtual scalar signal
        (
            const label i,
            const CouplingSignal s
        ) const override
        {
            if (i < 0 || i >= nCells_)
            {
                FatalErrorInFunction
                    << "Requested coupling signal index i=" << i
                    << " but valid integration-point range is [0, "
                    << (nCells_ - 1) << "]."
                    << abort(FatalError);
            }

            prepareSignalAccess();

            if (s == CouplingSignal::VM)
            {
                scalarField stateValues(ioNumStates(), 0.0);
                return transformedVmForCell(i, stateValues);
            }

            if (s == CouplingSignal::CAI)
            {
                const label caiIdx = calciumStateIndex();

                if (caiIdx >= 0 && caiIdx < ioNumStates())
                {
                    return state(i, caiIdx);
                }
            }

            return ionicModel::signal(i, s);
        }
};

} // End namespace Foam

#endif

// ************************************************************************* //
