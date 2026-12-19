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

namespace
{
    __global__ void batchedIonicSignalsKernel
    (
        const double* states, const int nCells, const int vmStateI,
        const double spanMv, const double offsetMv, const int caiStateI,
        double* vm, double* cai
    )
    {
        const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
        if (cellI >= nCells) return;

        vm[cellI] =
            states[static_cast<std::size_t>(vmStateI)*nCells + cellI]*spanMv
          - offsetMv;
        if (caiStateI >= 0)
        {
            cai[cellI] =
                states[static_cast<std::size_t>(caiStateI)*nCells + cellI];
        }
    }

    __global__ void batchedIonicEulerStepKernel
    (
        double* states, const double* rates, const double dt,
        const int nCells, const int nStates, const bool solveVm,
        const int vmStateI
    )
    {
        const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
        if (cellI >= nCells) return;

        for (int stateI = 0; stateI < nStates; ++stateI)
        {
            if (!solveVm && stateI == vmStateI) continue;
            const std::size_t idx =
                static_cast<std::size_t>(stateI)*nCells + cellI;
            states[idx] += dt*rates[idx];
        }
    }

    __global__ void batchedRowAxpyKernel
    (
        double* y, const double* x, const double a, const int nCells
    )
    {
        const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
        if (cellI >= nCells) return;
        y[cellI] += a*x[cellI];
    }

    inline int nBlocks(const std::size_t nCells)
    {
        return (static_cast<int>(nCells) + blockSize - 1)/blockSize;
    }
}

void launchBatchedIonicSignalsKernel
(
    const double* d_states,
    const std::size_t nCells,
    const int vmStateI,
    const double spanMv,
    const double offsetMv,
    const int caiStateI,
    double* d_vm,
    double* d_cai
)
{
    if (!nCells) return;
    batchedIonicSignalsKernel<<<nBlocks(nCells), blockSize>>>
    (
        d_states, static_cast<int>(nCells), vmStateI, spanMv, offsetMv,
        caiStateI, d_vm, d_cai
    );
    CARDIAC_CUDA_CHECK(cudaGetLastError());
}

void launchBatchedIonicEulerStepKernel
(
    double* d_states,
    const double* d_rates,
    const double dt,
    const std::size_t nCells,
    const int nStates,
    const bool solveVm,
    const int vmStateI
)
{
    if (!nCells) return;
    batchedIonicEulerStepKernel<<<nBlocks(nCells), blockSize>>>
    (
        d_states, d_rates, dt, static_cast<int>(nCells), nStates, solveVm,
        vmStateI
    );
    CARDIAC_CUDA_CHECK(cudaGetLastError());
}

void launchBatchedRowAxpyKernel
(
    double* d_y,
    const double* d_x,
    const double a,
    const std::size_t nCells
)
{
    if (!nCells) return;
    batchedRowAxpyKernel<<<nBlocks(nCells), blockSize>>>
    (
        d_y, d_x, a, static_cast<int>(nCells)
    );
    CARDIAC_CUDA_CHECK(cudaGetLastError());
}
}

// ************************************************************************* //
