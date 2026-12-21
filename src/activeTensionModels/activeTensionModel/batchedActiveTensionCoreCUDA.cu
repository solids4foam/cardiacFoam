/*---------------------------------------------------------------------------*\\
License
    This file is part of cardiacFoam.
\\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\\
License
    This file is part of cardiacFoam.
\\*---------------------------------------------------------------------------*/

#include <cuda_runtime.h>
#include "batchedActiveTensionCoreCUDA.H"

namespace Foam
{
namespace
{
constexpr int blockSize = 256;

__global__ void batchedActiveTensionEulerKernel
(
    double* states,
    const double* rates,
    const int nCells,
    const int nStates,
    const double dtModel
)
{
    const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
    if (cellI >= nCells) return;

    for (int stateI = 0; stateI < nStates; ++stateI)
    {
        const std::size_t offset = static_cast<std::size_t>(stateI)*nCells + cellI;
        states[offset] += dtModel*rates[offset];
    }
}

__global__ void batchedActiveTensionMappedEulerKernel
(
    double* states,
    const double* rates,
    const int nCells,
    const int nStates,
    const int lanes,
    const int* map,
    const double h
)
{
    const int lane = blockIdx.x*blockDim.x + threadIdx.x;
    if (lane >= lanes) return;
    const int cellI = map ? map[lane] : lane;

    for (int stateI = 0; stateI < nStates; ++stateI)
    {
        const std::size_t offset = static_cast<std::size_t>(stateI)*nCells + cellI;
        states[offset] += h*rates[offset];
    }
}
}

void launchBatchedActiveTensionMappedEulerKernel
(
    double* d_states,
    const double* d_rates,
    const int nCells,
    const int nStates,
    const int lanes,
    const int* d_map,
    const double h
)
{
    if (lanes == 0) return;
    batchedActiveTensionMappedEulerKernel<<<(lanes + blockSize - 1)/blockSize, blockSize>>>
    (
        d_states, d_rates, nCells, nStates, lanes, d_map, h
    );
    CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaGetLastError());
}

void launchBatchedActiveTensionEulerKernel
(
    double* d_states,
    const double* d_rates,
    const std::size_t nCells,
    const std::size_t nStates,
    const double dtModel
)
{
    batchedActiveTensionEulerKernel<<<
        (static_cast<int>(nCells) + blockSize - 1)/blockSize, blockSize
    >>>
    (
        d_states, d_rates, static_cast<int>(nCells), static_cast<int>(nStates),
        dtModel
    );
    CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaGetLastError());
}
} // End namespace Foam

