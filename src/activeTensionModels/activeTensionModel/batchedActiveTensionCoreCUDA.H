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

\*---------------------------------------------------------------------------*/

#ifndef batchedActiveTensionCoreCUDA_H
#define batchedActiveTensionCoreCUDA_H

#ifdef HAS_CUDA

#include <cuda_runtime.h>
#include <cstddef>
#include "error.H"

namespace Foam
{

#define CARDIAC_ACTIVE_TENSION_CUDA_CHECK(expr)                               \
    do {                                                                       \
        const cudaError_t _error = (expr);                                     \
        if (_error != cudaSuccess)                                             \
        {                                                                      \
            FatalErrorInFunction                                               \
                << "CUDA error: " << cudaGetErrorString(_error)               \
                << " at " << #expr << exit(FatalError);                       \
        }                                                                      \
    } while (0)

// Explicit Euler update for the state-major (SoA) batched active-tension
// buffers.  The model-specific wrappers only evaluate the ODE right-hand side.
void launchBatchedActiveTensionEulerKernel
(
    double* d_states,
    const double* d_rates,
    std::size_t nCells,
    std::size_t nStates,
    double dtModel
);

// Shared cell system: dst = min(max(scale*src, lower), upper) over one row
void launchBatchedActiveTensionRowKernel
(
    double* d_dst,
    const double* d_src,
    std::size_t nCells,
    double scale,
    double lower,
    double upper
);

// Shared cell system with a cell map: dst[r][j] = src[r][map[j]] (gather)
// or dst[r][map[j]] = src[r][j] (scatter) for rows r of n mapped cells of N
void launchBatchedActiveTensionGatherKernel
(
    double* d_dst, const double* d_src, const int* d_map,
    std::size_t n, std::size_t N, std::size_t rows
);
void launchBatchedActiveTensionScatterKernel
(
    double* d_dst, const double* d_src, const int* d_map,
    std::size_t n, std::size_t N, std::size_t rows
);

// The device arrays a kernel works on: all cells of the model, or the
// compact copy of the cells one block of a shared system maps
struct batchedActiveTensionDeviceCells
{
    double* states = nullptr;
    double* rates = nullptr;
    double* algebraics = nullptr;
    double* driveSignals = nullptr;
    std::size_t count = 0;
    int* map = nullptr;

    void allocate
    (
        const int* hostMap, std::size_t n, std::size_t nStates,
        std::size_t nAlgebraics
    )
    {
        count = n;
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaMalloc(&states, sizeof(double)*n*nStates));
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaMalloc(&rates, sizeof(double)*n*nStates));
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMalloc(&algebraics, sizeof(double)*n*(nAlgebraics ? nAlgebraics : 1))
        );
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaMalloc(&driveSignals, sizeof(double)*n));
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaMalloc(&map, sizeof(int)*n));
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy(map, hostMap, sizeof(int)*n, cudaMemcpyHostToDevice)
        );
    }

    void free()
    {
        cudaFree(states);
        cudaFree(rates);
        cudaFree(algebraics);
        cudaFree(driveSignals);
        cudaFree(map);
        states = rates = algebraics = driveSignals = nullptr;
        map = nullptr;
        count = 0;
    }
};

class batchedActiveTensionCoreCUDA
{
public:
    double* d_states = nullptr;
    double* d_checkpointStates = nullptr;
    double* d_rates = nullptr;
    double* d_algebraics = nullptr;
    double* d_constants = nullptr;
    double* d_driveSignals = nullptr;
    bool allocated = false;
    bool constantsUploaded = false;
    bool stateResident = false;

    batchedActiveTensionCoreCUDA() = default;
    batchedActiveTensionCoreCUDA(const batchedActiveTensionCoreCUDA&) = delete;
    batchedActiveTensionCoreCUDA& operator=(const batchedActiveTensionCoreCUDA&) = delete;

    ~batchedActiveTensionCoreCUDA()
    {
        free();
    }

    void checkpointStates(const std::size_t count)
    {
        if (!d_checkpointStates)
        {
            CARDIAC_ACTIVE_TENSION_CUDA_CHECK
            (
                cudaMalloc(&d_checkpointStates, sizeof(double)*count)
            );
        }
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy(d_checkpointStates, d_states, sizeof(double)*count,
                       cudaMemcpyDeviceToDevice)
        );
    }

    void restoreStates(const std::size_t count)
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy(d_states, d_checkpointStates, sizeof(double)*count,
                       cudaMemcpyDeviceToDevice)
        );
    }

    void allocate
    (
        const std::size_t nCells,
        const std::size_t nStates,
        const std::size_t nAlgebraics,
        const std::size_t nConstants
    )
    {
        if (allocated) return;

        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMalloc(&d_states, sizeof(double)*nCells*nStates)
        );
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMalloc(&d_rates, sizeof(double)*nCells*nStates)
        );
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMalloc(&d_algebraics, sizeof(double)*nCells*nAlgebraics)
        );
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMalloc(&d_constants, sizeof(double)*nConstants)
        );
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMalloc(&d_driveSignals, sizeof(double)*nCells)
        );
        allocated = true;
    }

    void uploadConstants(const double* host, const std::size_t nConstants)
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy
            (
                d_constants, host, sizeof(double)*nConstants,
                cudaMemcpyHostToDevice
            )
        );
        constantsUploaded = true;
    }

    void uploadInitialFields
    (
        const double* states,
        const double* algebraics,
        const double* driveSignals,
        const std::size_t nCells,
        const std::size_t nStates,
        const std::size_t nAlgebraics
    )
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy(d_states, states, sizeof(double)*nCells*nStates,
                       cudaMemcpyHostToDevice)
        );
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy(d_algebraics, algebraics,
                       sizeof(double)*nCells*nAlgebraics,
                       cudaMemcpyHostToDevice)
        );
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy(d_driveSignals, driveSignals, sizeof(double)*nCells,
                       cudaMemcpyHostToDevice)
        );
    }

    void uploadDriveSignals(const double* driveSignals, const std::size_t nCells)
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy(d_driveSignals, driveSignals, sizeof(double)*nCells,
                       cudaMemcpyHostToDevice)
        );
    }

    void uploadAlgebraicRow
    (
        const double* host,
        const std::size_t algebraicI,
        const std::size_t nCells
    )
    {
        uploadAlgebraicRows(host, algebraicI, 1, nCells);
    }

    void uploadAlgebraicRows
    (
        const double* host,
        const std::size_t firstAlgebraic,
        const std::size_t nRows,
        const std::size_t nCells
    )
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy
            (
                d_algebraics + firstAlgebraic*nCells,
                host,
                sizeof(double)*nCells*nRows,
                cudaMemcpyHostToDevice
            )
        );
    }

    void downloadOutputs
    (
        double* states,
        double* rates,
        double* algebraics,
        const std::size_t nCells,
        const std::size_t nStates,
        const std::size_t nAlgebraics
    ) const
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaDeviceSynchronize());
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy(states, d_states, sizeof(double)*nCells*nStates,
                       cudaMemcpyDeviceToHost)
        );
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy(rates, d_rates, sizeof(double)*nCells*nStates,
                       cudaMemcpyDeviceToHost)
        );
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy(algebraics, d_algebraics,
                       sizeof(double)*nCells*nAlgebraics,
                       cudaMemcpyDeviceToHost)
        );
    }

    void downloadStateRow
    (
        double* host,
        const std::size_t stateI,
        const std::size_t nCells
    ) const
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy
            (
                host,
                d_states + stateI*nCells,
                sizeof(double)*nCells,
                cudaMemcpyDeviceToHost
            )
        );
    }

    void downloadAlgebraicRow
    (
        double* host,
        const std::size_t algebraicI,
        const std::size_t nCells
    ) const
    {
        CARDIAC_ACTIVE_TENSION_CUDA_CHECK
        (
            cudaMemcpy
            (
                host,
                d_algebraics + algebraicI*nCells,
                sizeof(double)*nCells,
                cudaMemcpyDeviceToHost
            )
        );
    }

    void free()
    {
        if (d_states) cudaFree(d_states);
        if (d_checkpointStates) cudaFree(d_checkpointStates);
        if (d_rates) cudaFree(d_rates);
        if (d_algebraics) cudaFree(d_algebraics);
        if (d_constants) cudaFree(d_constants);
        if (d_driveSignals) cudaFree(d_driveSignals);
        d_states = d_rates = d_algebraics = d_constants = d_driveSignals = nullptr;
        d_checkpointStates = nullptr;
        allocated = false;
        constantsUploaded = false;
        stateResident = false;
    }
};

} // End namespace Foam

#endif
#endif
