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

//- Explicit Euler update of the cells of a mounted block: lane k advances
//  cell map[k], or cell k without a map
void launchBatchedActiveTensionMappedEulerKernel
(
    double* d_states,
    const double* d_rates,
    int nCells,
    int nStates,
    int lanes,
    const int* d_map,
    double h
);

//- Rates of the cells of a mounted block on the device. Lane k evaluates
//  cell map[k] (cell k without a map) at model time t from the signal rows
//  of the cell system, writes its rates times scale (per ms), algebraics,
//  active tension and, for a model with a troponin state, its binding rate.
struct mountedTensionArgs
{
    const double* constants = nullptr;
    int nCells = 0;
    int lanes = 0;
    const int* map = nullptr;
    const double* cai = nullptr;
    const double* vm = nullptr;
    const double* stretch = nullptr;
    const double* stretchRate = nullptr;
    double* activeTension = nullptr;
    double* troponinRate = nullptr;
    double t = 0;
    double scale = 1;
    double driveScale = 1;
    //- Stretch-rate limit (1/ms) of the Land models
    double stretchRateCap = 0;
    double* states = nullptr;
    double* rates = nullptr;
    double* algebraics = nullptr;
    //- Store the algebraics (the observation at the end of a step)
    bool writeAlgebraics = false;
};

class batchedActiveTensionCoreCUDA
{
public:
    double* d_states = nullptr;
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

    //- States and algebraics of a mounted model, which has no drive row
    void uploadStatesAndAlgebraics
    (
        const double* states,
        const double* algebraics,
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
        if (d_rates) cudaFree(d_rates);
        if (d_algebraics) cudaFree(d_algebraics);
        if (d_constants) cudaFree(d_constants);
        if (d_driveSignals) cudaFree(d_driveSignals);
        d_states = d_rates = d_algebraics = d_constants = d_driveSignals = nullptr;
        allocated = false;
        constantsUploaded = false;
        stateResident = false;
    }
};

} // End namespace Foam

#endif
#endif
