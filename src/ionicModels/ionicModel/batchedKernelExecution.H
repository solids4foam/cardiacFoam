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
    Foam::BatchedKernelHostBackend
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


template<class FieldBuffer, class StepBuffer>
class BatchedKernelSoAStorageView
{
    label nCells_;
    label nStates_;
    FieldBuffer& statesSoA_;
    StepBuffer& stepField_;

    inline label offset(const label cellI, const label stateI) const
    {
        return stateI*nCells_ + cellI;
    }

public:

    BatchedKernelSoAStorageView
    (
        const label nCells,
        const label nStates,
        FieldBuffer& statesSoA,
        StepBuffer& stepField
    )
    :
        nCells_(nCells),
        nStates_(nStates),
        statesSoA_(statesSoA),
        stepField_(stepField)
    {}

    label nCells() const
    {
        return nCells_;
    }

    scalar& stateRef(const label cellI, const label stateI) const
    {
        return statesSoA_[offset(cellI, stateI)];
    }

    void gatherCellState
    (
        const label cellI,
        FieldBuffer& stateValues
    ) const
    {
        for (label stateI = 0; stateI < nStates_; ++stateI)
        {
            stateValues[stateI] = statesSoA_[offset(cellI, stateI)];
        }
    }

    void scatterCellState
    (
        const label cellI,
        const FieldBuffer& stateValues
    ) const
    {
        for (label stateI = 0; stateI < nStates_; ++stateI)
        {
            statesSoA_[offset(cellI, stateI)] = stateValues[stateI];
        }
    }

    StepBuffer& stepField() const
    {
        return stepField_;
    }
};


template<class FieldBuffer>
struct BatchedKernelScratchT
{
    FieldBuffer stateValues;
    FieldBuffer rateValues;
    FieldBuffer algebraicValues;
    FieldBuffer supportValues;
    FieldBuffer predictorStateValues;
    FieldBuffer predictorRLApplies;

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
        predictorStateValues(usePredictorState ? nStates : 0, 0.0),
        predictorRLApplies(usePredictorState ? nStates : 0, 0.0)
    {}

    void resetPrimary()
    {
        supportValues = 0.0;
        rateValues = 0.0;
    }

};


template<class Model>
class BatchedKernelModelHooksView
{
    const Model& model_;

public:

    explicit BatchedKernelModelHooksView(const Model& model)
    :
        model_(model)
    {}

    label nSubsteps() const
    {
        return model_.nSubsteps();
    }

    scalar vmInputToState(const scalar vm) const
    {
        return model_.vmToState(vm);
    }

    void evaluateHotPathState
    (
        const label cellI,
        const scalar modelTime,
        const scalarUList& stateValues,
        scalarUList& rateValues,
        scalarUList& supportValues
    ) const
    {
        model_.evaluateHotPathStateForCell
        (
            cellI,
            modelTime,
            stateValues,
            rateValues,
            supportValues
        );
    }

    bool rushLarsenParametersFromHotPathSupport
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
        return model_.rushLarsenParametersFromHotPathSupportForCell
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

    bool coupledPairSupport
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
        return model_.coupledPairSupport
        (
            pairI, stateA, stateB, slotAA, slotAB, slotBA, slotBB
        );
    }

    bool selfDerivativeFromHotPathSupport
    (
        const label cellI,
        const label stateI,
        const scalarUList& supportValues,
        scalar& selfDerivative
    ) const
    {
        return model_.selfDerivativeFromHotPathSupportForCell
        (
            cellI,
            stateI,
            supportValues,
            selfDerivative
        );
    }

    void scatterCellRates
    (
        const label cellI,
        const scalarUList& rateValues
    ) const
    {
        model_.scatterCellRates(cellI, rateValues);
    }

    void scatterCellSupport
    (
        const label cellI,
        const scalarUList& supportValues
    ) const
    {
        model_.scatterCellSupport(cellI, supportValues);
    }

    scalar ionicCurrentFromHotPathSupport
    (
        const label cellI,
        const scalarUList& supportValues
    ) const
    {
        return model_.ionicCurrentFromHotPathSupportForCell(cellI, supportValues);
    }

    scalar ionicCurrentFromEvaluation
    (
        const scalarUList& algebraicValues
    ) const
    {
        return model_.ionicCurrentFromEvaluation(algebraicValues);
    }

    void stabilizeCellState(const label cellI) const
    {
        model_.stabilizeCellState(cellI);
    }

    void stabilizeStateValues(scalarUList& stateValues) const
    {
        model_.stabilizeStateValues(stateValues);
    }

    void setIOEvaluationModelTime(const scalar modelTime) const
    {
        model_.setIOEvaluationModelTime(modelTime);
    }

    void debugPrintFields
    (
        const label cellI,
        const scalar t1,
        const scalar t2,
        const scalar step
    ) const
    {
        model_.debugPrintFields(cellI, t1, t2, step);
    }

    void markTransientAlgebraicsDirty() const
    {
        model_.transientAlgebraicsSynchronized_ = false;
    }
};


template<class Hooks, class FieldBuffer>
class BatchedKernelModelPolicy
{
    const Hooks& hooks_;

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
            hooks_.rushLarsenParametersFromHotPathSupport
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

    explicit BatchedKernelModelPolicy(const Hooks& hooks)
    :
        hooks_(hooks)
    {}

    label nSubsteps() const
    {
        return hooks_.nSubsteps();
    }

    scalar vmInputToState(const scalar vm) const
    {
        return hooks_.vmInputToState(vm);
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
            hooks_.selfDerivativeFromHotPathSupport
            (
                cellI,
                stateI,
                scratch.supportValues,
                selfDerivative
            )
         && std::isfinite(selfDerivative);
    }

    template<class CellScratch, class KernelConfig>
    void evaluateScratchAtTime
    (
        const label cellI,
        const scalar modelTime,
        CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        if (!kernel.solveVm && kernel.vmStateRate)
        {
            scratch.stateValues[kernel.vmStateI] =
                kernel.vmStateStart[cellI]
              + kernel.vmStateRate[cellI]*(modelTime - kernel.tStartModel);
        }

        hooks_.evaluateHotPathState
        (
            cellI,
            modelTime,
            scratch.stateValues,
            scratch.rateValues,
            scratch.supportValues
        );

        if (!kernel.solveVm)
        {
            scratch.rateValues[kernel.vmStateI] = 0.0;
        }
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
         || !hooks_.coupledPairSupport(pairI, a, b, sAA, sAB, sBA, sBB)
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
        if (!hooks_.coupledPairSupport(pairI, a, b, sAA, sAB, sBA, sBB))
        {
            return false;
        }
        startA = values[a];
        startB = values[b];
        return true;
    }

    template<class CellScratch, class KernelConfig>
    void buildPredictorState
    (
        const label cellI,
        CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        forAll(scratch.stateValues, stateI)
        {
            if (!kernel.solveVm && stateI == kernel.vmStateI)
            {
                scratch.predictorStateValues[stateI] =
                    scratch.stateValues[stateI];
                scratch.predictorRLApplies[stateI] = 0.0;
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

            scratch.predictorRLApplies[stateI] = useRLForState ? 1.0 : 0.0;

            scalar selfDerivative = 0.0;

            if (useRLForState)
            {
                scratch.predictorStateValues[stateI] =
                    rushLarsenStep
                    (
                        scalar(scratch.stateValues[stateI]),
                        steadyState,
                        tau,
                        scalar(kernel.dtSubstep)
                    );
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
                scratch.predictorStateValues[stateI] =
                    exponentialStep
                    (
                        scalar(scratch.stateValues[stateI]),
                        scalar(scratch.rateValues[stateI]),
                        selfDerivative,
                        scalar(kernel.dtSubstep)
                    );
            }
            else
            {
                scratch.predictorStateValues[stateI] =
                    scratch.stateValues[stateI]
                  + kernel.dtSubstep*scratch.rateValues[stateI];
            }
        }

        // Coupled pairs leave from the start state, still in stateValues
        scalar startA = 0.0, startB = 0.0;
        for
        (
            label pairI = 0;
            coupledPairStart(pairI, scratch.stateValues, startA, startB);
            ++pairI
        )
        {
            applyCoupledPair
            (
                pairI, scratch, kernel, startA, startB,
                scratch.predictorStateValues,
                scalar(kernel.dtSubstep), false
            );
        }
    }

    template<class CellScratch, class KernelConfig>
    void applyCorrectorState
    (
        CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        forAll(scratch.stateValues, stateI)
        {
            if (!kernel.solveVm && stateI == kernel.vmStateI)
            {
                continue;
            }

            const bool useRLForState =
                scratch.predictorRLApplies[stateI] != 0.0;

            if (useRLForState)
            {
                scratch.stateValues[stateI] =
                    scratch.predictorStateValues[stateI];
            }
            else
            {
                scratch.stateValues[stateI] =
                    scratch.predictorStateValues[stateI];
            }
        }
    }

    //- RL2 half step to the midpoint; the start state moves to the predictor
    template<class CellScratch, class KernelConfig>
    void buildRushLarsen2Midpoint
    (
        const label cellI,
        CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        const scalar halfStep = 0.5*kernel.dtSubstep;

        forAll(scratch.stateValues, stateI)
        {
            const scalar y0 = scratch.stateValues[stateI];

            if (!kernel.solveVm && stateI == kernel.vmStateI)
            {
                scratch.predictorStateValues[stateI] = y0;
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
                scratch.predictorStateValues[stateI] =
                    rushLarsenStep(y0, steadyState, tau, halfStep);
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
                scratch.predictorStateValues[stateI] =
                    exponentialStep
                    (
                        y0,
                        scalar(scratch.rateValues[stateI]),
                        selfDerivative,
                        halfStep
                    );
            }
            else
            {
                scratch.predictorStateValues[stateI] =
                    y0 + halfStep*scratch.rateValues[stateI];
            }
        }

        scalar startA = 0.0, startB = 0.0;
        for
        (
            label pairI = 0;
            coupledPairStart(pairI, scratch.stateValues, startA, startB);
            ++pairI
        )
        {
            applyCoupledPair
            (
                pairI, scratch, kernel, startA, startB,
                scratch.predictorStateValues, halfStep, false
            );
        }

        scratch.stateValues.swap(scratch.predictorStateValues);
    }

    //- RL2 full step from the start state with the midpoint values
    template<class CellScratch, class KernelConfig>
    void applyRushLarsen2Step
    (
        const label cellI,
        CellScratch& scratch,
        const KernelConfig& kernel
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
                scratch.predictorStateValues,
                pairStartA[nPairs],
                pairStartB[nPairs]
            )
        )
        {
            ++nPairs;
        }

        forAll(scratch.stateValues, stateI)
        {
            if (!kernel.solveVm && stateI == kernel.vmStateI)
            {
                continue;
            }

            const scalar y0 = scratch.predictorStateValues[stateI];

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
                scratch.predictorStateValues[stateI] =
                    rushLarsenStep
                    (
                        y0,
                        steadyState,
                        tau,
                        scalar(kernel.dtSubstep)
                    );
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
                // Rate at the start state from the midpoint linearisation
                const scalar startRate =
                    scratch.rateValues[stateI]
                  + selfDerivative*(y0 - scratch.stateValues[stateI]);

                scratch.predictorStateValues[stateI] =
                    exponentialStep
                    (
                        y0,
                        startRate,
                        selfDerivative,
                        scalar(kernel.dtSubstep)
                    );
            }
            else
            {
                scratch.predictorStateValues[stateI] =
                    y0 + kernel.dtSubstep*scratch.rateValues[stateI];
            }
        }

        for (label pairI = 0; pairI < nPairs; ++pairI)
        {
            applyCoupledPair
            (
                pairI, scratch, kernel, pairStartA[pairI], pairStartB[pairI],
                scratch.predictorStateValues,
                scalar(kernel.dtSubstep), true
            );
        }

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
        hooks_.scatterCellRates(cellI, scratch.rateValues);
        hooks_.scatterCellSupport(cellI, scratch.supportValues);
    }

    template<class CellScratch, class KernelConfig>
    scalar ionicCurrentFromScratch
    (
        const label cellI,
        const CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        return hooks_.ionicCurrentFromHotPathSupport(cellI, scratch.supportValues);
    }

    void stabilizeCellState(const label cellI) const
    {
        hooks_.stabilizeCellState(cellI);
    }

    void stabilizeStateValues(scalarUList& stateValues) const
    {
        hooks_.stabilizeStateValues(stateValues);
    }

    void setIOEvaluationModelTime(const scalar modelTime) const
    {
        hooks_.setIOEvaluationModelTime(modelTime);
    }

    void debugPrintFields
    (
        const label cellI,
        const scalar t1,
        const scalar t2,
        const scalar step
    ) const
    {
        hooks_.debugPrintFields(cellI, t1, t2, step);
    }

    void markTransientAlgebraicsDirty() const
    {
        hooks_.markTransientAlgebraicsDirty();
    }
};


template<class StorageBackend, class ModelPolicy, class FieldBuffer, class StepBuffer>
class BatchedKernelHostBackend
{
    const StorageBackend& storage_;
    const ModelPolicy& policy_;

public:

    BatchedKernelHostBackend
    (
        const StorageBackend& storage,
        const ModelPolicy& policy
    )
    :
        storage_(storage),
        policy_(policy)
    {}

    label nCells() const
    {
        return storage_.nCells();
    }

    label nSubsteps() const
    {
        return policy_.nSubsteps();
    }

    scalar vmInputToState(const scalar vm) const
    {
        return policy_.vmInputToState(vm);
    }

    scalar& stateRef(const label cellI, const label stateI) const
    {
        return storage_.stateRef(cellI, stateI);
    }

    void gatherCellState
    (
        const label cellI,
        FieldBuffer& stateValues
    ) const
    {
        storage_.gatherCellState(cellI, stateValues);
    }

    void scatterCellState
    (
        const label cellI,
        const FieldBuffer& stateValues
    ) const
    {
        storage_.scatterCellState(cellI, stateValues);
    }

    template<class CellScratch, class KernelConfig>
    void evaluateScratchAtTime
    (
        const label cellI,
        const scalar modelTime,
        CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        policy_.evaluateScratchAtTime(cellI, modelTime, scratch, kernel);
    }

    template<class CellScratch, class KernelConfig>
    void applyExplicitEulerStep
    (
        CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        policy_.applyExplicitEulerStep(scratch, kernel);
    }

    template<class CellScratch, class KernelConfig>
    void buildPredictorState
    (
        const label cellI,
        CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        policy_.buildPredictorState(cellI, scratch, kernel);
    }

    template<class CellScratch, class KernelConfig>
    void applyCorrectorState
    (
        CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        policy_.applyCorrectorState(scratch, kernel);
    }

    template<class CellScratch, class KernelConfig>
    void buildRushLarsen2Midpoint
    (
        const label cellI,
        CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        policy_.buildRushLarsen2Midpoint(cellI, scratch, kernel);
    }

    template<class CellScratch, class KernelConfig>
    void applyRushLarsen2Step
    (
        const label cellI,
        CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        policy_.applyRushLarsen2Step(cellI, scratch, kernel);
    }

    template<class CellScratch, class KernelConfig>
    void syncEvaluatedOutputs
    (
        const label cellI,
        const CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        policy_.syncEvaluatedOutputs(cellI, scratch, kernel);
    }

    template<class CellScratch, class KernelConfig>
    scalar ionicCurrentFromScratch
    (
        const label cellI,
        const CellScratch& scratch,
        const KernelConfig& kernel
    ) const
    {
        return policy_.ionicCurrentFromScratch(cellI, scratch, kernel);
    }

    void stabilizeCellState(const label cellI) const
    {
        policy_.stabilizeCellState(cellI);
    }

    void stabilizeStateValues(scalarUList& stateValues) const
    {
        policy_.stabilizeStateValues(stateValues);
    }

    StepBuffer& stepField() const
    {
        return storage_.stepField();
    }

    void setIOEvaluationModelTime(const scalar modelTime) const
    {
        policy_.setIOEvaluationModelTime(modelTime);
    }

    void debugPrintFields
    (
        const label cellI,
        const scalar t1,
        const scalar t2,
        const scalar step
    ) const
    {
        policy_.debugPrintFields(cellI, t1, t2, step);
    }

    void markTransientAlgebraicsDirty() const
    {
        policy_.markTransientAlgebraicsDirty();
    }
};


template<class Backend, class KernelConfig, class CellScratch>
class BatchedKernelExecutor
{
    const Backend& backend_;
    const KernelConfig& kernel_;
    const bool parallelCellLoops_;
    PtrList<CellScratch>& threadScratch_;

    static label cellLoopThreadIndex()
    {
#ifdef _OPENMP
        return omp_get_thread_num();
#else
        return 0;
#endif
    }

public:

    BatchedKernelExecutor
    (
        const Backend& backend,
        const KernelConfig& kernel,
        const bool parallelCellLoops,
        PtrList<CellScratch>& threadScratch
    )
    :
        backend_(backend),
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
        for (label cellI = 0; cellI < backend_.nCells(); ++cellI)
        {
            if (!kernel_.solveVm)
            {
                backend_.stateRef(cellI, kernel_.vmStateI) =
                    backend_.vmInputToState(Vm[cellI]);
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
        if (sampleCell < 0 || sampleCell >= backend_.nCells())
        {
            return;
        }

        CellScratch& scratch = threadScratch_[0];
        backend_.gatherCellState(sampleCell, scratch.stateValues);
        scratch.resetPrimary();

        backend_.evaluateScratchAtTime(sampleCell, tStart, scratch, kernel_);

        backend_.syncEvaluatedOutputs(sampleCell, scratch, kernel_);
        backend_.stepField()[sampleCell] = dtModel;
        backend_.setIOEvaluationModelTime(tStart);
        backend_.debugPrintFields(sampleCell, tStart, tEnd, dtModel);
        backend_.markTransientAlgebraicsDirty();
    }

    template<class ImBuffer>
    void advanceSubsteps
    (
        const scalar tStart,
        const scalar tEnd,
        ImBuffer& Im
    ) const
    {
        const label nSubsteps = backend_.nSubsteps();
#ifdef _OPENMP
#pragma omp parallel for if (parallelCellLoops_)
#endif
        for (label cellI = 0; cellI < backend_.nCells(); ++cellI)
        {
            CellScratch& scratch = threadScratch_[cellLoopThreadIndex()];
            backend_.gatherCellState(cellI, scratch.stateValues);

            for (label substepI = 0; substepI < nSubsteps; ++substepI)
            {
                const scalar substepTime =
                    tStart + scalar(substepI)*kernel_.dtSubstep;

                scratch.resetPrimary();
                backend_.evaluateScratchAtTime(cellI, substepTime, scratch, kernel_);
                backend_.stepField()[cellI] = kernel_.dtSubstep;

                if (kernel_.useExplicitEuler)
                {
                    backend_.applyExplicitEulerStep(scratch, kernel_);
                }
                else if (kernel_.useRushLarsen2)
                {
                    backend_.buildRushLarsen2Midpoint(cellI, scratch, kernel_);
                    scratch.resetPrimary();
                    backend_.evaluateScratchAtTime
                    (
                        cellI,
                        substepTime + 0.5*kernel_.dtSubstep,
                        scratch,
                        kernel_
                    );
                    backend_.applyRushLarsen2Step(cellI, scratch, kernel_);
                }
                else
                {
                    backend_.buildPredictorState(cellI, scratch, kernel_);
                    backend_.applyCorrectorState(scratch, kernel_);
                }

                backend_.stabilizeStateValues(scratch.stateValues);
            }

            scratch.resetPrimary();
            backend_.evaluateScratchAtTime(cellI, tEnd, scratch, kernel_);

            backend_.syncEvaluatedOutputs(cellI, scratch, kernel_);
            Im[cellI] = backend_.ionicCurrentFromScratch(cellI, scratch, kernel_);

            backend_.scatterCellState(cellI, scratch.stateValues);
        }
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
