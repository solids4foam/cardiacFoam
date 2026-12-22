/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.
\*---------------------------------------------------------------------------*/

#include <cuda_runtime.h>
#include "batchedIonicCoreCUDA.H"

namespace Foam
{
namespace
{
    constexpr int blockSize = 256;

    __global__ void batchedVmExtrapolantKernel
    (
        double* states,
        const double* vmStateStart,
        const double* vmStateRate,
        const int nCells,
        const int vmStateI,
        const double modelTime,
        const double modelStartTime
    )
    {
        const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
        if (cellI >= nCells) return;

        states[static_cast<std::size_t>(vmStateI)*nCells + cellI] =
            vmStateStart[cellI]
          + vmStateRate[cellI]*(modelTime - modelStartTime);
    }
}

namespace
{
    __global__ void batchedPublishKernel
    (
        const double* states,
        const int nCells,
        const int vmStateI,
        const double span,
        const double offset,
        const int caiStateI,
        const int cai2StateI,
        const double cai1Fraction,
        double* vm,
        double* cai
    )
    {
        const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
        if (cellI >= nCells) return;

        vm[cellI] =
            states[static_cast<std::size_t>(vmStateI)*nCells + cellI]*span
          - offset;
        if (caiStateI >= 0)
        {
            const double c1 =
                states[static_cast<std::size_t>(caiStateI)*nCells + cellI];
            cai[cellI] = cai2StateI < 0 ? c1
              : cai1Fraction*c1 + (1 - cai1Fraction)
               *states[static_cast<std::size_t>(cai2StateI)*nCells + cellI];
        }
    }
}

void launchBatchedPublishKernel
(
    const double* d_states,
    const int nCells,
    const int vmStateI,
    const double span,
    const double offset,
    const int caiStateI,
    const int cai2StateI,
    const double cai1Fraction,
    double* d_vm,
    double* d_cai
)
{
    if (nCells == 0) return;
    constexpr int blockSize = 256;
    batchedPublishKernel<<<(nCells + blockSize - 1)/blockSize, blockSize>>>
    (
        d_states, nCells, vmStateI, span, offset, caiStateI, cai2StateI,
        cai1Fraction, d_vm, d_cai
    );
    CARDIAC_CUDA_CHECK(cudaGetLastError());
}

namespace
{
    __global__ void batchedMidpointRateCorrectionKernel
    (
        double* rates,
        const double* support,
        const double* statesStart,
        const double* statesMidpoint,
        const int nCells,
        const BatchedFastStateMap fastStates
    )
    {
        const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
        if (cellI >= nCells) return;

        for (int i = 0; i < fastStates.n; ++i)
        {
            const std::size_t idx =
                static_cast<std::size_t>(fastStates.state[i])*nCells + cellI;
            const double selfDerivative =
                support
                [
                    static_cast<std::size_t>(fastStates.slot[i])*nCells + cellI
                ];

            // Without a finite self-derivative the state takes an Euler
            // step with the midpoint rate, as on the host
            if (::isfinite(selfDerivative))
            {
                rates[idx] +=
                    selfDerivative*(statesStart[idx] - statesMidpoint[idx]);
            }
        }

        // Cross terms of the states that are advanced together
        for (int i = 0; i < fastStates.nCoupled; ++i)
        {
            const std::size_t idx =
                static_cast<std::size_t>(fastStates.coupledState[i])*nCells
              + cellI;
            const std::size_t other =
                static_cast<std::size_t>(fastStates.coupledOther[i])*nCells
              + cellI;
            const double crossDerivative =
                support
                [
                    static_cast<std::size_t>(fastStates.coupledSlot[i])*nCells
                  + cellI
                ];

            if (::isfinite(crossDerivative))
            {
                rates[idx] +=
                    crossDerivative
                   *(statesStart[other] - statesMidpoint[other]);
            }
        }
    }
}

namespace
{
    __global__ void batchedEulerStepKernel
    (
        double* __restrict__ STATES,
        const double* __restrict__ RATES,
        const double dt,
        const int N,
        const int nStates,
        const bool solveVm,
        const int vmStateI
    )
    {
        const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
        if (cellI >= N) return;

        for (int stateI = 0; stateI < nStates; ++stateI)
        {
            if (!solveVm && stateI == vmStateI) continue;
            const int idx = stateI*N + cellI;
            STATES[idx] += dt*RATES[idx];
        }
    }

    __global__ void batchedScaleIonKernel
    (
        const double* __restrict__ SUPPORT,
        double* __restrict__ Im,
        const double scale,
        const int N,
        const int IionSlot
    )
    {
        const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
        if (cellI >= N) return;

        Im[cellI] = scale*SUPPORT[IionSlot*N + cellI];
    }

    inline int nBlocks(const int N)
    {
        return (N + blockSize - 1)/blockSize;
    }
}


void launchBatchedEulerStepKernel(const batchedDeviceArgs& args)
{
    batchedEulerStepKernel<<<nBlocks(args.N), blockSize>>>
    (
        args.states, args.rates, args.dt, args.N, args.nStates, args.solveVm,
        args.vmStateI
    );
    CARDIAC_CUDA_CHECK(cudaGetLastError());
}


void launchBatchedScaleIonKernel(const batchedDeviceArgs& args)
{
    batchedScaleIonKernel<<<nBlocks(args.N), blockSize>>>
    (
        args.support, args.Im, args.IionScale, args.N, args.IionSlot
    );
    CARDIAC_CUDA_CHECK(cudaGetLastError());
}


void launchBatchedMidpointRateCorrectionKernel
(
    double* d_rates,
    const double* d_support,
    const double* d_statesStart,
    const double* d_statesMidpoint,
    const std::size_t nCells,
    const BatchedFastStateMap fastStates
)
{
    batchedMidpointRateCorrectionKernel<<<
        (static_cast<int>(nCells) + blockSize - 1)/blockSize,
        blockSize
    >>>
    (
        d_rates,
        d_support,
        d_statesStart,
        d_statesMidpoint,
        static_cast<int>(nCells),
        fastStates
    );
    CARDIAC_CUDA_CHECK(cudaGetLastError());
}

void launchBatchedVmExtrapolantKernel
(
    double* d_states,
    const double* d_vmStateStart,
    const double* d_vmStateRate,
    const std::size_t nCells,
    const std::size_t vmStateI,
    const double modelTime,
    const double modelStartTime
)
{
    batchedVmExtrapolantKernel<<<
        (static_cast<int>(nCells) + blockSize - 1)/blockSize,
        blockSize
    >>>
    (
        d_states,
        d_vmStateStart,
        d_vmStateRate,
        static_cast<int>(nCells),
        static_cast<int>(vmStateI),
        modelTime,
        modelStartTime
    );
    CARDIAC_CUDA_CHECK(cudaGetLastError());
}
}

// ************************************************************************* //
