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
    Foam::BatchedKernelModelPolicy
    Foam::BatchedKernelExecutor

Description
    Reusable batched-kernel execution layer for SoA ionic stepping.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef batchedKernelExecution_H
#define batchedKernelExecution_H

#include "rushLarsenUpdate.H"

#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace Foam
{

struct cellSignals;

//- Slot of the calling thread in a per-thread scratch list
inline label batchedCellLoopThread()
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

struct BatchedKernelConfig
{
    scalar dtSubstep;
    label vmStateI;
    bool solveVm;
    bool useExplicitEuler;
    bool useRushLarsen;

    //- Second-order Rush-Larsen (RL2)
    bool useRushLarsen2;

    //- Linear Vm extrapolant across the step; null holds Vm frozen
    const scalar* vmStateStart;
    const scalar* vmStateRate;
    scalar tStartModel;

    BatchedKernelConfig()
    :
        dtSubstep(0.0),
        vmStateI(-1),
        solveVm(false),
        useExplicitEuler(false),
        useRushLarsen(false),
        useRushLarsen2(false),
        vmStateStart(nullptr),
        vmStateRate(nullptr),
        tStartModel(0.0)
    {}
};


template<class FieldBuffer>
struct BatchedKernelScratchT
{
    FieldBuffer stateValues;
    FieldBuffer rateValues;
    FieldBuffer algebraicValues;
    FieldBuffer supportValues;
    FieldBuffer predictorStateValues;

    BatchedKernelScratchT
    (
        const label nStates,
        const label nAlgebraics,
        const label nSupport,
        const bool usePredictorState
    )
    :
        stateValues(nStates, 0.0),
        rateValues(nStates, 0.0),
        algebraicValues(0, 0.0),
        supportValues(nSupport, 0.0),
        predictorStateValues(usePredictorState ? nStates : 0, 0.0)
    {}

    void resetPrimary()
    {
        supportValues = 0.0;
        rateValues = 0.0;
    }

};


template<class Model, class FieldBuffer>
class BatchedKernelModelPolicy
{
    const Model& model_;

    template<class CellScratch, class KernelConfig>
    bool rushLarsenEnabledForState
    (
        const label cellI,
        const label stateI,
        const CellScratch& scratch,
        const KernelConfig& kernel,
        scalar& steadyState,
        scalar& tau
    ) const
    {
        if (!kernel.useRushLarsen)
        {
            return false;
        }

        const bool hasParameters =
            model_.rushLarsenParametersFromHotPathSupportForCell
            (
                cellI,
                stateI,
                scratch.stateValues,
                scratch.rateValues,
                scratch.supportValues,
                steadyState,
                tau
            );

        return hasParameters
            && validRushLarsenParameters(tau, steadyState);
    }

public:

    explicit BatchedKernelModelPolicy(const Model& model)
    :
        model_(model)
    {}

    scalar vmInputToState(const scalar vm) const
    {
        return model_.vmToState(vm);
    }

    //- Whether a non-gate state takes the exponential update
    template<class CellScratch, class KernelConfig>
    bool exponentialEnabledForState
    (
        const label cellI,
        const label stateI,
        const CellScratch& scratch,
        const KernelConfig& kernel,
        scalar& selfDerivative
    ) const
    {
        if (!kernel.useRushLarsen)
        {
            return false;
        }

        return
            model_.selfDerivativeFromHotPathSupportForCell
            (
                cellI,
                stateI,
                scratch.supportValues,
                selfDerivative
            )
         && std::isfinite(selfDerivative);
    }

    //- Vm state of cellI at modelTime on the linear extrapolant
    template<class KernelConfig>
    static scalar extrapolatedVm
    (
        const label cellI,
        const scalar modelTime,
        const KernelConfig& kernel
    )
    {
        return
            kernel.vmStateStart[cellI]
          + kernel.vmStateRate[cellI]*(modelTime - kernel.tStartModel);
    }

    //- Hot-path evaluation of a gathered cell; lane holds the signals of
    //  the other models of a shared cell system, null alone
    template<class CellScratch, class KernelConfig>
    void evaluateScratchAtTime
    (
        const label cellI,
        const scalar modelTime,
        CellScratch& scratch,
        const KernelConfig& kernel,
        const cellSignals* lane = nullptr,
        const unsigned exchanges = 0
    ) const
    {
        if (!kernel.solveVm && kernel.vmStateRate)
        {
            scratch.stateValues[kernel.vmStateI] =
                extrapolatedVm(cellI, modelTime, kernel);
        }

        model_.evaluateHotPathStateForCell
        (
            cellI,
            modelTime,
            scratch.stateValues,
            scratch.rateValues,
            scratch.supportValues,
            lane,
            exchanges
        );

        if (!kernel.solveVm)
        {
            scratch.rateValues[kernel.vmStateI] = 0.0;
        }
    }

    //- One substep of a gathered cell from modelTime, with the kernel's
    //  method; trial maps a model time to the time the model evaluates
    template<class CellScratch, class KernelConfig, class Trial>
    void advanceSubstep
    (
        const label cellI,
        const scalar modelTime,
        CellScratch& scratch,
        const KernelConfig& kernel,
        const Trial& trial,
        const cellSignals* lane = nullptr,
        const unsigned exchanges = 0
    ) const
    {
        const scalar h = kernel.dtSubstep;
        scratch.resetPrimary();
        evaluateScratchAtTime
        (
            cellI, trial(modelTime), scratch, kernel, lane, exchanges
        );
        if (kernel.useExplicitEuler)
        {
            applyExplicitEulerStep(scratch, kernel);
        }
        else if (kernel.useRushLarsen2)
        {
            advanceToPredictor(cellI, scratch, kernel, 0.5*h);
            scratch.resetPrimary();
            evaluateScratchAtTime
            (
                cellI, trial(modelTime + 0.5*h), scratch, kernel, lane, exchanges
            );
            advanceFromMidpoint(cellI, scratch, kernel, h);
        }
        else
        {
            advanceToPredictor(cellI, scratch, kernel, h);
        }
    }

    //- Evaluation of a gathered cell at the end of its interval: outputs
    //  synchronised, ionic current returned
    template<class CellScratch, class KernelConfig>
    scalar endStep
    (
        const label cellI,
        const scalar modelTime,
        CellScratch& scratch,
        const KernelConfig& kernel,
        const cellSignals* lane = nullptr,
        const unsigned exchanges = 0
    ) const
    {
        scratch.resetPrimary();
        evaluateScratchAtTime(cellI, modelTime, scratch, kernel, lane, exchanges);
        syncEvaluatedOutputs(cellI, scratch, kernel);
        return ionicCurrentFromScratch(cellI, scratch, kernel);
    }

    template<class CellScratch, class KernelConfig>
    void applyExplicitEulerStep
    (
        CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        for (label stateI = 0; stateI < scratch.stateValues.size(); ++stateI)
        {
            if (!kernel.solveVm && stateI == kernel.vmStateI)
            {
                continue;
            }

            scratch.stateValues[stateI] +=
                kernel.dtSubstep*scratch.rateValues[stateI];
        }
    }

    //- Coupled pair pairI of fast states, advanced together over dt from
    //  (startA, startB); the result goes to result[], where the per-state
    //  loop already wrote its own values for the two states.
    //  fromMidpoint (RL2 full step): scratch.stateValues and
    //  scratch.rateValues hold the midpoint, and the rates at the start
    //  state come from the linearisation there.
    template<class CellScratch, class KernelConfig, class Buffer>
    void applyCoupledPair
    (
        const label pairI,
        CellScratch& scratch,
        const KernelConfig& kernel,
        const scalar startA,
        const scalar startB,
        Buffer& result,
        const scalar dt,
        const bool fromMidpoint
    ) const
    {
        label a = -1, b = -1, sAA = -1, sAB = -1, sBA = -1, sBB = -1;
        if
        (
            !kernel.useRushLarsen
         || !model_.coupledPairSupport(pairI, a, b, sAA, sAB, sBA, sBB)
        )
        {
            return;
        }

        const scalar jaa = scratch.supportValues[sAA];
        const scalar jab = scratch.supportValues[sAB];
        const scalar jba = scratch.supportValues[sBA];
        const scalar jbb = scratch.supportValues[sBB];

        scalar ra = scratch.rateValues[a];
        scalar rb = scratch.rateValues[b];
        scalar ya = startA;
        scalar yb = startB;

        if (fromMidpoint)
        {
            // Same order as the device rate correction: the two
            // self-derivatives, then the two cross terms
            const scalar da = ya - scratch.stateValues[a];
            const scalar db = yb - scratch.stateValues[b];
            if (std::isfinite(jaa)) ra += jaa*da;
            if (std::isfinite(jbb)) rb += jbb*db;
            if (std::isfinite(jab)) ra += jab*db;
            if (std::isfinite(jba)) rb += jba*da;
        }

        coupledPairStep(ya, yb, ra, rb, jaa, jab, jba, jbb, dt);
        result[a] = ya;
        result[b] = yb;
    }

    //- Start values of pair pairI in a buffer; false when there is no pair
    template<class Buffer>
    bool coupledPairStart
    (
        const label pairI,
        const Buffer& values,
        scalar& startA,
        scalar& startB
    ) const
    {
        label a = -1, b = -1, sAA = -1, sAB = -1, sBA = -1, sBB = -1;
        if (!model_.coupledPairSupport(pairI, a, b, sAA, sAB, sBA, sBB))
        {
            return false;
        }
        startA = values[a];
        startB = values[b];
        return true;
    }

    //- One explicit update over dt of every state from the values in start,
    //  written to result (which may be start itself). The rates, support and
    //  state in scratch are those of the evaluation the update is taken
    //  from: the start state, or the midpoint when fromMidpoint (RL2 full
    //  step), where the rates at the start state come from the
    //  linearisation about the midpoint.
    template<class CellScratch, class KernelConfig, class Buffer>
    void advanceStates
    (
        const label cellI,
        CellScratch& scratch,
        const KernelConfig& kernel,
        const scalar dt,
        const Buffer& start,
        Buffer& result,
        const bool fromMidpoint
    ) const
    {
        // Start values of the coupled pairs, before the loop overwrites them
        constexpr label maxPairs = 4;
        scalar pairStartA[maxPairs], pairStartB[maxPairs];
        label nPairs = 0;
        while
        (
            nPairs < maxPairs
         && coupledPairStart
            (
                nPairs,
                start,
                pairStartA[nPairs],
                pairStartB[nPairs]
            )
        )
        {
            ++nPairs;
        }

        forAll(scratch.stateValues, stateI)
        {
            const scalar y0 = start[stateI];

            if (!kernel.solveVm && stateI == kernel.vmStateI)
            {
                result[stateI] = y0;
                continue;
            }

            scalar steadyState = 0.0;
            scalar tau = 0.0;
            const bool useRLForState =
                rushLarsenEnabledForState
                (
                    cellI,
                    stateI,
                    scratch,
                    kernel,
                    steadyState,
                    tau
                );

            scalar selfDerivative = 0.0;

            if (useRLForState)
            {
                result[stateI] = rushLarsenStep(y0, steadyState, tau, dt);
            }
            else if
            (
                exponentialEnabledForState
                (
                    cellI,
                    stateI,
                    scratch,
                    kernel,
                    selfDerivative
                )
            )
            {
                const scalar startRate =
                    fromMidpoint
                  ? scratch.rateValues[stateI]
                  + selfDerivative*(y0 - scratch.stateValues[stateI])
                  : scalar(scratch.rateValues[stateI]);

                result[stateI] =
                    exponentialStep(y0, startRate, selfDerivative, dt);
            }
            else
            {
                result[stateI] = y0 + dt*scratch.rateValues[stateI];
            }
        }

        for (label pairI = 0; pairI < nPairs; ++pairI)
        {
            applyCoupledPair
            (
                pairI, scratch, kernel, pairStartA[pairI], pairStartB[pairI],
                result, dt, fromMidpoint
            );
        }
    }

    //- RL1 step, or the RL2 half step to the midpoint: the predictor becomes
    //  the state and the start state moves to the predictor
    template<class CellScratch, class KernelConfig>
    void advanceToPredictor
    (
        const label cellI,
        CellScratch& scratch,
        const KernelConfig& kernel,
        const scalar dt
    ) const
    {
        advanceStates
        (
            cellI, scratch, kernel, dt,
            scratch.stateValues, scratch.predictorStateValues, false
        );
        scratch.stateValues.swap(scratch.predictorStateValues);
    }

    //- RL2 full step from the start state held in the predictor, with the
    //  rates of the midpoint held in the scratch
    template<class CellScratch, class KernelConfig>
    void advanceFromMidpoint
    (
        const label cellI,
        CellScratch& scratch,
        const KernelConfig& kernel,
        const scalar dt
    ) const
    {
        advanceStates
        (
            cellI, scratch, kernel, dt,
            scratch.predictorStateValues, scratch.predictorStateValues, true
        );
        scratch.stateValues.swap(scratch.predictorStateValues);
    }

    template<class CellScratch, class KernelConfig>
    void syncEvaluatedOutputs
    (
        const label cellI,
        const CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        model_.scatterCellRates(cellI, scratch.rateValues);
        model_.scatterCellSupport(cellI, scratch.supportValues);
    }

    template<class CellScratch, class KernelConfig>
    scalar ionicCurrentFromScratch
    (
        const label cellI,
        const CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        return model_.ionicCurrentFromHotPathSupportForCell(cellI, scratch.supportValues);
    }
};


template<class Model, class KernelConfig, class CellScratch>
class BatchedKernelExecutor
{
    const Model& model_;
    BatchedKernelModelPolicy<Model, scalarField> policy_;
    scalarList& stepField_;
    const KernelConfig& kernel_;
    const bool parallelCellLoops_;
    PtrList<CellScratch>& threadScratch_;

public:

    BatchedKernelExecutor
    (
        const Model& model,
        scalarList& stepField,
        const KernelConfig& kernel,
        const bool parallelCellLoops,
        PtrList<CellScratch>& threadScratch
    )
    :
        model_(model),
        policy_(model),
        stepField_(stepField),
        kernel_(kernel),
        parallelCellLoops_(parallelCellLoops),
        threadScratch_(threadScratch)
    {}

    template<class VmBuffer>
    void syncVmInputs(const VmBuffer& Vm) const
    {
#ifdef _OPENMP
#pragma omp parallel for if (parallelCellLoops_)
#endif
        for (label cellI = 0; cellI < model_.nCells(); ++cellI)
        {
            if (!kernel_.solveVm)
            {
                model_.state(cellI, kernel_.vmStateI) =
                    policy_.vmInputToState(Vm[cellI]);
            }
        }
    }

    void emitDebugSample
    (
        const label sampleCell,
        const scalar tStart,
        const scalar tEnd,
        const scalar dtModel
    ) const
    {
        if (sampleCell < 0 || sampleCell >= model_.nCells())
        {
            return;
        }

        CellScratch& scratch = threadScratch_[0];
        model_.gatherCellState(sampleCell, scratch.stateValues);
        scratch.resetPrimary();

        policy_.evaluateScratchAtTime(sampleCell, tStart, scratch, kernel_);

        policy_.syncEvaluatedOutputs(sampleCell, scratch, kernel_);
        stepField_[sampleCell] = dtModel;
        model_.setIOEvaluationModelTime(tStart);
        model_.debugPrintFields(sampleCell, tStart, tEnd, dtModel);
        model_.transientAlgebraicsSynchronized_ = false;
    }

    template<class ImBuffer>
    void advanceSubsteps
    (
        const scalar tStart,
        const scalar tEnd,
        ImBuffer& Im
    ) const
    {
        const label nSubsteps = model_.nSubsteps();
#ifdef _OPENMP
#pragma omp parallel for if (parallelCellLoops_)
#endif
        for (label cellI = 0; cellI < model_.nCells(); ++cellI)
        {
            CellScratch& scratch = threadScratch_[batchedCellLoopThread()];
            model_.gatherCellState(cellI, scratch.stateValues);

            for (label substepI = 0; substepI < nSubsteps; ++substepI)
            {
                policy_.advanceSubstep
                (
                    cellI,
                    tStart + scalar(substepI)*kernel_.dtSubstep,
                    scratch,
                    kernel_,
                    [](const scalar t) { return t; }
                );
                stepField_[cellI] = kernel_.dtSubstep;
            }

            Im[cellI] = policy_.endStep(cellI, tEnd, scratch, kernel_);

            model_.scatterCellState(cellI, scratch.stateValues);
        }
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
