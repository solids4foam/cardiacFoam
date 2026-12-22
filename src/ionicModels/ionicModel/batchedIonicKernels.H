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

Description
    Device kernels of the batched framework, for inclusion in the .cu file
    of a model. The model supplies a type Rates with

        static constexpr int nConstants;
        static constexpr int blockSize;
        static constexpr bool reuseVoltageSupport;   // has the reuse variant
        static constexpr bool fusedEuler;            // has eulerStep/current
        static constexpr bool fusedRushLarsen;       // has rushLarsenStep
        typedef const double* statePointer;          // or double*
        typedef <Model>StateTables tables;           // see batchedEulerState
        template<bool gateSupport, bool reuseVoltageSupport>
        __device__ static void evaluate
        (
            double t, const double* constants, int N, int cellI,
            statePointer states, double* rates, double* support,
            bool solveVm, const StimulusProtocolPOD& stimulus
        );

    where evaluate writes the rates and support of cell cellI at t;
    gateSupport false lets it skip the gate steady states and time
    constants. The Rush-Larsen step is generated from the state tables at
    compile time. batchedDeviceLaunch<Rates> is then the model's launcher.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef batchedIonicKernels_H
#define batchedIonicKernels_H

#include <cuda_runtime.h>
#include "batchedDeviceKernel.H"
#include "batchedIonicCoreCUDA.H"
#include "rushLarsenUpdate.H"
#include <utility>

namespace Foam
{

template<int state, int tauSlot, int steadySlot>
__device__ inline void batchedGateStep
(
    double* __restrict__ STATES,
    const double* __restrict__ RATES,
    const double* __restrict__ SUPPORT,
    const double dt,
    const int N,
    const int cellI
)
{
    const int idx = state*N + cellI;
    const double x = STATES[idx];
    const double inf = SUPPORT[steadySlot*N + cellI];
    const double tau = SUPPORT[tauSlot*N + cellI];
    if (validRushLarsenParameters(tau, inf))
    {
        STATES[idx] = rushLarsenStep(x, inf, tau, dt);
    }
    else
    {
        STATES[idx] = x + dt*RATES[idx];
    }
}


// Fast non-gate state: exponential update from the rate and the
// self-derivative, Euler without a finite self-derivative
template<int state, int slot>
__device__ inline void batchedFastStateStep
(
    double* __restrict__ STATES,
    const double* __restrict__ RATES,
    const double* __restrict__ SUPPORT,
    const double dt,
    const int N,
    const int cellI
)
{
    const int idx = state*N + cellI;
    const double dfdy = SUPPORT[slot*N + cellI];
    if (::isfinite(dfdy))
    {
        STATES[idx] = exponentialStep(STATES[idx], RATES[idx], dfdy, dt);
    }
    else
    {
        STATES[idx] += dt*RATES[idx];
    }
}


template<int a, int b, int slotAA, int slotAB, int slotBA, int slotBB>
__device__ inline void batchedCoupledPairStep
(
    double* __restrict__ STATES,
    const double* __restrict__ RATES,
    const double* __restrict__ SUPPORT,
    const double dt,
    const int N,
    const int cellI
)
{
    const int ia = a*N + cellI;
    const int ib = b*N + cellI;
    coupledPairStep
    (
        STATES[ia],
        STATES[ib],
        RATES[ia],
        RATES[ib],
        SUPPORT[slotAA*N + cellI],
        SUPPORT[slotAB*N + cellI],
        SUPPORT[slotBA*N + cellI],
        SUPPORT[slotBB*N + cellI],
        dt
    );
}


template<bool euler, int state>
__device__ inline void batchedEulerStateStep
(
    double* __restrict__ STATES,
    const double* __restrict__ RATES,
    const double dt,
    const int N,
    const bool solveVm,
    const int vmStateI,
    const int cellI
)
{
    if constexpr (euler)
    {
        if (!solveVm && state == vmStateI) return;
        const int idx = state*N + cellI;
        STATES[idx] += dt*RATES[idx];
    }
}


template
<
    class Tables,
    std::size_t... gateI,
    std::size_t... fastI,
    std::size_t... pairI,
    std::size_t... stateI
>
__device__ inline void batchedRushLarsenAdvanceCell
(
    double* __restrict__ STATES,
    const double* __restrict__ RATES,
    const double* __restrict__ SUPPORT,
    const double dt,
    const int N,
    const bool solveVm,
    const int vmStateI,
    const int cellI,
    std::index_sequence<gateI...>,
    std::index_sequence<fastI...>,
    std::index_sequence<pairI...>,
    std::index_sequence<stateI...>
)
{
    (
        batchedGateStep
        <
            Tables::gates[gateI].state,
            Tables::gates[gateI].entry.supportTauIndex,
            Tables::gates[gateI].entry.supportGInfIndex
        >(STATES, RATES, SUPPORT, dt, N, cellI),
        ...
    );
    (
        batchedFastStateStep
        <
            Tables::fastStates[fastI].state,
            Tables::fastStates[fastI].slot
        >(STATES, RATES, SUPPORT, dt, N, cellI),
        ...
    );
    (
        batchedCoupledPairStep
        <
            Tables::coupledPairs[pairI].a,
            Tables::coupledPairs[pairI].b,
            Tables::coupledPairs[pairI].slotAA,
            Tables::coupledPairs[pairI].slotAB,
            Tables::coupledPairs[pairI].slotBA,
            Tables::coupledPairs[pairI].slotBB
        >(STATES, RATES, SUPPORT, dt, N, cellI),
        ...
    );
    (
        batchedEulerStateStep
        <
            batchedEulerState<Tables, int(stateI)>::value,
            int(stateI)
        >
        (
            STATES, RATES, dt, N, solveVm, vmStateI, cellI
        ),
        ...
    );
}


//- One Rush-Larsen step of cell cellI over dt: gates, fast states and coupled
//  pairs of the state tables, Euler for the other states
template<class Tables>
__device__ inline void batchedRushLarsenAdvanceCell
(
    double* __restrict__ STATES,
    const double* __restrict__ RATES,
    const double* __restrict__ SUPPORT,
    const double dt,
    const int N,
    const bool solveVm,
    const int vmStateI,
    const int cellI
)
{
    batchedRushLarsenAdvanceCell<Tables>
    (
        STATES, RATES, SUPPORT, dt, N, solveVm, vmStateI, cellI,
        std::make_index_sequence<Tables::nGates>(),
        std::make_index_sequence<Tables::nFastStates>(),
        std::make_index_sequence<Tables::nCoupledPairs>(),
        std::make_index_sequence<Tables::nStates>()
    );
}


template<class Rates>
__global__ void batchedRushLarsenUpdateKernel
(
    double* __restrict__ STATES,
    const double* __restrict__ RATES,
    const double* __restrict__ SUPPORT,
    const double dt,
    const int N,
    const bool solveVm,
    const int vmStateI
)
{
    const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
    if (cellI >= N) return;
    batchedRushLarsenAdvanceCell<typename Rates::tables>
    (
        STATES, RATES, SUPPORT, dt, N, solveVm, vmStateI, cellI
    );
}


//- Trial time of cell cellI at the kernel's time t (native units), as
//  ionicModel::trialTime: tMs is t in ms
__device__ inline double batchedCellTrialTime
(
    const double t,
    const batchedPulseWindows& pulse,
    const int cellI
)
{
    if (!pulse.on) return t;
    const double tMs = 1000*t/pulse.timeScaleFactor;
    return pulse.on[cellI] <= tMs && tMs < pulse.off[cellI]
        ? pulse.inside : pulse.after;
}


template<class Rates, bool reuseVoltageSupport>
__global__ void batchedRatesKernel
(
    const double t,
    const double* __restrict__ CONSTANTS,
    const double* __restrict__ CELL_CONSTANTS,
    const bool useCellConstants,
    const int N,
    typename Rates::statePointer __restrict__ STATES,
    double* __restrict__ RATES,
    double* __restrict__ SUPPORT,
    const bool solveVm,
    const StimulusProtocolPOD stimulus,
    const batchedPulseWindows pulse,
    const double* __restrict__ SIGNALS,
    const int signalStride
)
{
    const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
    if (cellI >= N) return;
    Rates::template evaluate<true, reuseVoltageSupport>
    (
        batchedCellTrialTime(t, pulse, cellI),
        useCellConstants ? CELL_CONSTANTS + cellI*Rates::nConstants : CONSTANTS,
        N, cellI, STATES, RATES, SUPPORT, solveVm, stimulus,
        SIGNALS, signalStride
    );
}


template<class Rates>
__global__ void batchedFusedEulerKernel
(
    const double t,
    const double* __restrict__ CONSTANTS,
    const double* __restrict__ CELL_CONSTANTS,
    const bool useCellConstants,
    const int N,
    double* __restrict__ STATES,
    double* __restrict__ RATES,
    double* __restrict__ SUPPORT,
    const bool solveVm,
    const StimulusProtocolPOD stimulus,
    const batchedPulseWindows pulse,
    const double* __restrict__ SIGNALS,
    const int signalStride,
    const double dt,
    const int nStates,
    const int vmStateI
)
{
    const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
    if (cellI >= N) return;
    Rates::template evaluate<false, false>
    (
        batchedCellTrialTime(t, pulse, cellI),
        useCellConstants ? CELL_CONSTANTS + cellI*Rates::nConstants : CONSTANTS,
        N, cellI, STATES, RATES, SUPPORT, solveVm, stimulus,
        SIGNALS, signalStride
    );
    for (int stateI = 0; stateI < nStates; ++stateI)
    {
        if (!solveVm && stateI == vmStateI) continue;
        const int idx = stateI*N + cellI;
        STATES[idx] += dt*RATES[idx];
    }
}


template<class Rates, bool reuseVoltageSupport>
__global__ void batchedCurrentKernel
(
    const double t,
    const double* __restrict__ CONSTANTS,
    const double* __restrict__ CELL_CONSTANTS,
    const bool useCellConstants,
    const int N,
    double* __restrict__ STATES,
    double* __restrict__ RATES,
    double* __restrict__ SUPPORT,
    const bool solveVm,
    const StimulusProtocolPOD stimulus,
    const batchedPulseWindows pulse,
    const double* __restrict__ SIGNALS,
    const int signalStride,
    double* __restrict__ Im,
    const double IionScale,
    const int IionSlot
)
{
    const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
    if (cellI >= N) return;
    Rates::template evaluate<true, reuseVoltageSupport>
    (
        batchedCellTrialTime(t, pulse, cellI),
        useCellConstants ? CELL_CONSTANTS + cellI*Rates::nConstants : CONSTANTS,
        N, cellI, STATES, RATES, SUPPORT, solveVm, stimulus,
        SIGNALS, signalStride
    );
    Im[cellI] = IionScale*SUPPORT[IionSlot*N + cellI];
}


template<class Rates, bool reuseVoltageSupport>
__global__ void batchedFusedRushLarsenKernel
(
    const double t,
    const double* __restrict__ CONSTANTS,
    const double* __restrict__ CELL_CONSTANTS,
    const bool useCellConstants,
    const int N,
    double* __restrict__ STATES,
    double* __restrict__ RATES,
    double* __restrict__ SUPPORT,
    const bool solveVm,
    const StimulusProtocolPOD stimulus,
    const batchedPulseWindows pulse,
    const double* __restrict__ SIGNALS,
    const int signalStride,
    const double dt,
    const int vmStateI
)
{
    const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
    if (cellI >= N) return;
    Rates::template evaluate<true, reuseVoltageSupport>
    (
        batchedCellTrialTime(t, pulse, cellI),
        useCellConstants ? CELL_CONSTANTS + cellI*Rates::nConstants : CONSTANTS,
        N, cellI, STATES, RATES, SUPPORT, solveVm, stimulus,
        SIGNALS, signalStride
    );
    batchedRushLarsenAdvanceCell<typename Rates::tables>
    (
        STATES, RATES, SUPPORT, dt, N, solveVm, vmStateI, cellI
    );
}


//- Launch a rates-evaluating kernel of Rates with the arguments it shares
//  with the others, followed by its own
template<class Rates, class Kernel, class... Extra>
void batchedLaunchWithRates
(
    Kernel kernel,
    const batchedDeviceArgs& a,
    const Extra... extra
)
{
    const int blocks = (a.N + Rates::blockSize - 1)/Rates::blockSize;
    kernel<<<blocks, Rates::blockSize>>>
    (
        a.t, a.constants, a.cellConstants, a.cellConstants != nullptr, a.N,
        a.states, a.rates, a.support, a.solveVm, a.stimulus, a.pulse,
        a.signals, a.signalStride, extra...
    );
}


template<class Rates>
void batchedDeviceLaunch
(
    const batchedDeviceKernel kernel,
    const batchedDeviceArgs& a
)
{
    switch (kernel)
    {
        case batchedDeviceKernel::rates:
            batchedLaunchWithRates<Rates>(batchedRatesKernel<Rates, false>, a);
            break;
        case batchedDeviceKernel::ratesReusingVoltageSupport:
            if constexpr (Rates::reuseVoltageSupport)
            {
                batchedLaunchWithRates<Rates>
                (
                    batchedRatesKernel<Rates, true>, a
                );
            }
            break;
        case batchedDeviceKernel::rushLarsenUpdate:
            batchedRushLarsenUpdateKernel<Rates>
                <<<(a.N + Rates::blockSize - 1)/Rates::blockSize, Rates::blockSize>>>
            (
                a.states, a.rates, a.support, a.dt, a.N, a.solveVm, a.vmStateI
            );
            break;
        case batchedDeviceKernel::eulerStep:
            if constexpr (Rates::fusedEuler)
            {
                batchedLaunchWithRates<Rates>
                (
                    batchedFusedEulerKernel<Rates>, a, a.dt, a.nStates,
                    a.vmStateI
                );
            }
            break;
        case batchedDeviceKernel::current:
            if constexpr (Rates::fusedEuler)
            {
                batchedLaunchWithRates<Rates>
                (
                    batchedCurrentKernel<Rates, false>, a, a.Im, a.IionScale,
                    a.IionSlot
                );
            }
            break;
        case batchedDeviceKernel::currentReusingVoltageSupport:
            if constexpr (Rates::fusedEuler && Rates::reuseVoltageSupport)
            {
                batchedLaunchWithRates<Rates>
                (
                    batchedCurrentKernel<Rates, true>, a, a.Im, a.IionScale,
                    a.IionSlot
                );
            }
            break;
        case batchedDeviceKernel::rushLarsenStep:
            if constexpr (Rates::fusedRushLarsen)
            {
                batchedLaunchWithRates<Rates>
                (
                    batchedFusedRushLarsenKernel<Rates, false>, a, a.dt,
                    a.vmStateI
                );
            }
            break;
        case batchedDeviceKernel::rushLarsenStepReusingVoltageSupport:
            if constexpr
            (
                Rates::fusedRushLarsen && Rates::reuseVoltageSupport
            )
            {
                batchedLaunchWithRates<Rates>
                (
                    batchedFusedRushLarsenKernel<Rates, true>, a, a.dt,
                    a.vmStateI
                );
            }
            break;
    }
    CARDIAC_CUDA_CHECK(cudaGetLastError());
}

} // End namespace Foam

#endif

// ************************************************************************* //
