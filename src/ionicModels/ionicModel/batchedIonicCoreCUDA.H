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
    Foam::batchedIonicCoreCUDA

Description
    Shared RAII helper for the device-side mirror of a batchedIonicCore. Owns
    the state, rate, support, constant, ionic-current, and Vm-extrapolant
    double* buffers, plus the dirty flags that drive host<->device
    synchronization.

    Uniform constants remain resident while their exact host contents are
    unchanged. Freeing the device storage invalidates that snapshot.

    The shared Vm-extrapolant kernel is implemented in the CUDA translation
    unit listed by Make/files-gpu. CUDA declarations are guarded by HAS_CUDA.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef batchedIonicCoreCUDA_H
#define batchedIonicCoreCUDA_H

#ifdef HAS_CUDA

#include <cuda_runtime.h>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>
#include "error.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

//- Explicit Euler step over args.dt of every state but a prescribed voltage
void launchBatchedEulerStepKernel(const batchedDeviceArgs& args);

//- Im = IionScale*support[IionSlot]
void launchBatchedScaleIonKernel(const batchedDeviceArgs& args);

//- Voltage (mV) and calcium of every cell into the signal rows vm and cai;
//  calcium is the volume mix of cai and cai2 when cai2StateI >= 0
void launchBatchedPublishKernel
(
    const double* d_states,
    int nCells,
    int vmStateI,
    double span,
    double offset,
    int caiStateI,
    int cai2StateI,
    double cai1Fraction,
    double* d_vm,
    double* d_cai
);

//- Write the extrapolated Vm into the voltage row of the device states
void launchBatchedVmExtrapolantKernel
(
    double* d_states,
    const double* d_vmStateStart,
    const double* d_vmStateRate,
    std::size_t nCells,
    std::size_t vmStateI,
    double modelTime,
    double modelStartTime
);

//- Fast states of an RL2 full step: rate += selfDerivative*(yStart - yMid),
//  plus the cross terms of coupled states
constexpr int maxBatchedFastStates = 16;
constexpr int maxBatchedCoupledTerms = 8;

struct BatchedFastStateMap
{
    int n;
    int state[maxBatchedFastStates];
    int slot[maxBatchedFastStates];
    int nCoupled;
    int coupledState[maxBatchedCoupledTerms];
    int coupledOther[maxBatchedCoupledTerms];
    int coupledSlot[maxBatchedCoupledTerms];
};

void launchBatchedMidpointRateCorrectionKernel
(
    double* d_rates,
    const double* d_support,
    const double* d_statesStart,
    const double* d_statesMidpoint,
    std::size_t nCells,
    BatchedFastStateMap fastStates
);

#define CARDIAC_CUDA_CHECK(expr)                                               \
    do {                                                                       \
        cudaError_t _err = (expr);                                             \
        if (_err != cudaSuccess) {                                             \
            FatalErrorInFunction                                               \
                << "CUDA error: " << cudaGetErrorString(_err)                  \
                << " at " << #expr                                             \
                << exit(FatalError);                                           \
        }                                                                      \
    } while (0)

class batchedIonicCoreCUDA
{
    //- Host copy of the uploaded constants, compared by value
    std::vector<double> uploadedConstants_;
    std::size_t nConstants_ = 0;
    std::size_t nCells_ = 0;
    std::uint64_t cellConstantsRevision_ = 0;
    bool cellConstantsRevisionValid_ = false;

public:
    double* d_states    = nullptr;
    double* d_rates     = nullptr;
    double* d_support   = nullptr;
    double* d_constants = nullptr;
    double* d_cellConstants = nullptr;
    double* d_Im        = nullptr;
    double* d_vmStateStart = nullptr;
    double* d_vmStateRate = nullptr;
    //- Start state of an RL2 substep; allocated on first use
    double* d_statesStart = nullptr;
    //- State row kept during a trial evaluation; allocated on first use
    double* d_trialRow = nullptr;
    std::size_t statesBytes = 0;

    bool hostDirty   = true;
    bool deviceDirty = false;
    bool allocated   = false;

    batchedIonicCoreCUDA() = default;

    batchedIonicCoreCUDA(const batchedIonicCoreCUDA&) = delete;
    batchedIonicCoreCUDA& operator=(const batchedIonicCoreCUDA&) = delete;

    //- Mark the host states as replaced: the next device advance uploads them
    void markHostStatesModified()
    {
        hostDirty = true;
        deviceDirty = false;
    }

    ~batchedIonicCoreCUDA()
    {
        free();
    }

    void allocate
    (
        const std::size_t nCells,
        const std::size_t nStates,
        const std::size_t nSupport,
        const std::size_t nConstants
    )
    {
        if (allocated) return;
        const std::size_t Nbytes       = sizeof(double)*nStates*nCells;
        const std::size_t supportBytes = sizeof(double)*nSupport*nCells;
        const std::size_t constsBytes  = sizeof(double)*nConstants;
        const std::size_t imBytes      = sizeof(double)*nCells;

        CARDIAC_CUDA_CHECK(cudaMalloc(&d_states,    Nbytes));
        CARDIAC_CUDA_CHECK(cudaMalloc(&d_rates,     Nbytes));
        CARDIAC_CUDA_CHECK(cudaMalloc(&d_support,   supportBytes));
        CARDIAC_CUDA_CHECK(cudaMalloc(&d_constants, constsBytes));
        CARDIAC_CUDA_CHECK(cudaMalloc(&d_Im,        imBytes));
        statesBytes = Nbytes;
        nConstants_ = nConstants;
        nCells_ = nCells;
        allocated = true;
    }

    bool uploadConstants(const double* h_constants, const std::size_t nConstants)
    {
        if (!allocated || nConstants != nConstants_)
        {
            FatalErrorInFunction
                << "Constant upload does not match the allocated CUDA buffer"
                << exit(FatalError);
        }
        if
        (
            uploadedConstants_.size() == nConstants
         && std::memcmp
            (
                uploadedConstants_.data(), h_constants,
                sizeof(double)*nConstants
            ) == 0
        )
        {
            return false;
        }
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            d_constants, h_constants,
            sizeof(double)*nConstants, cudaMemcpyHostToDevice
        ));
        uploadedConstants_.assign(h_constants, h_constants + nConstants);
        return true;
    }

    void uploadCellConstants
    (
        const double* h_cellConstants,
        const std::size_t nCells,
        const std::size_t nConstants
    )
    {
        if (!allocated || nConstants != nConstants_ || nCells != nCells_)
        {
            FatalErrorInFunction
                << "Cell-constant upload does not match CUDA storage"
                << exit(FatalError);
        }
        cellConstantsRevisionValid_ = false;
        if (!d_cellConstants)
        {
            CARDIAC_CUDA_CHECK(cudaMalloc
            (
                &d_cellConstants, sizeof(double)*nCells*nConstants
            ));
        }
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            d_cellConstants, h_cellConstants,
            sizeof(double)*nCells*nConstants, cudaMemcpyHostToDevice
        ));
    }

    //- Upload per-cell constants unless the resident copy has this revision
    bool uploadCellConstants
    (
        const double* h_cellConstants,
        const std::size_t nCells,
        const std::size_t nConstants,
        const std::uint64_t revision
    )
    {
        if (!allocated || nConstants != nConstants_ || nCells != nCells_)
        {
            FatalErrorInFunction
                << "Cell-constant upload does not match CUDA storage"
                << exit(FatalError);
        }
        if (cellConstantsRevisionValid_ && cellConstantsRevision_ == revision)
        {
            return false;
        }
        uploadCellConstants(h_cellConstants, nCells, nConstants);
        cellConstantsRevision_ = revision;
        cellConstantsRevisionValid_ = true;
        return true;
    }

    void uploadVmExtrapolant
    (
        const double* h_vmStateStart,
        const double* h_vmStateRate,
        const std::size_t nCells
    )
    {
        if (!d_vmStateStart)
        {
            CARDIAC_CUDA_CHECK
            (
                cudaMalloc(&d_vmStateStart, sizeof(double)*nCells)
            );
            CARDIAC_CUDA_CHECK
            (
                cudaMalloc(&d_vmStateRate, sizeof(double)*nCells)
            );
        }
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            d_vmStateStart, h_vmStateStart,
            sizeof(double)*nCells, cudaMemcpyHostToDevice
        ));
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            d_vmStateRate, h_vmStateRate,
            sizeof(double)*nCells, cudaMemcpyHostToDevice
        ));
    }

    //- Keep the device states as the start state of an RL2 substep
    void saveStartStates()
    {
        if (!d_statesStart)
        {
            CARDIAC_CUDA_CHECK(cudaMalloc(&d_statesStart, statesBytes));
        }
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            d_statesStart, d_states, statesBytes, cudaMemcpyDeviceToDevice
        ));
    }

    //- Rates of a trial evaluation between two steps, written in the RL2
    //  start-state array so that the rates of the accepted state stay
    double* trialRates()
    {
        if (!d_statesStart)
        {
            CARDIAC_CUDA_CHECK(cudaMalloc(&d_statesStart, statesBytes));
        }
        return d_statesStart;
    }

    //- Trial evaluation at another value of one state row: the device row
    //  is kept aside and the host row takes its place
    void beginTrialRow
    (
        const double* h_row,
        const std::size_t stateI,
        const std::size_t nCells
    )
    {
        if (!d_trialRow)
        {
            CARDIAC_CUDA_CHECK(cudaMalloc(&d_trialRow, sizeof(double)*nCells));
        }
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            d_trialRow, d_states + stateI*nCells,
            sizeof(double)*nCells, cudaMemcpyDeviceToDevice
        ));
        syncStateSliceHostToDevice(h_row, stateI, nCells);
    }

    //- Return the row kept by beginTrialRow
    void endTrialRow(const std::size_t stateI, const std::size_t nCells)
    {
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            d_states + stateI*nCells, d_trialRow,
            sizeof(double)*nCells, cudaMemcpyDeviceToDevice
        ));
    }

    //- Return to the start state kept by saveStartStates
    void restoreStartStates()
    {
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            d_states, d_statesStart, statesBytes, cudaMemcpyDeviceToDevice
        ));
    }

    //- Rates of the fast states at the start state; d_states holds the
    //  midpoint state, d_rates and d_support its evaluation
    void correctMidpointRates
    (
        const BatchedFastStateMap& fastStates,
        const std::size_t nCells
    )
    {
        if (fastStates.n == 0) return;
        launchBatchedMidpointRateCorrectionKernel
        (
            d_rates, d_support, d_statesStart, d_states, nCells, fastStates
        );
    }

    void applyVmExtrapolant
    (
        const double modelTime,
        const double modelStartTime,
        const std::size_t vmStateI,
        const std::size_t nCells
    )
    {
        launchBatchedVmExtrapolantKernel
        (
            d_states,
            d_vmStateStart,
            d_vmStateRate,
            nCells,
            vmStateI,
            modelTime,
            modelStartTime
        );
    }

    void syncStatesHostToDevice(const double* h_states, const std::size_t nStates, const std::size_t nCells)
    {
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            d_states, h_states,
            sizeof(double)*nStates*nCells, cudaMemcpyHostToDevice
        ));
        hostDirty = false;
    }

    void syncStateSliceHostToDevice
    (
        const double* h_stateSlice,
        const std::size_t stateI,
        const std::size_t nCells
    )
    {
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            d_states + stateI*nCells,
            h_stateSlice,
            sizeof(double)*nCells,
            cudaMemcpyHostToDevice
        ));
    }

    void syncStatesDeviceToHost(double* h_states, const std::size_t nStates, const std::size_t nCells)
    {
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            h_states, d_states,
            sizeof(double)*nStates*nCells, cudaMemcpyDeviceToHost
        ));
        deviceDirty = false;
    }

    void syncRatesDeviceToHost
    (
        double* h_rates,
        const std::size_t nStates,
        const std::size_t nCells
    )
    {
        if (!h_rates || nStates == 0 || nCells == 0) return;
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            h_rates, d_rates,
            sizeof(double)*nStates*nCells, cudaMemcpyDeviceToHost
        ));
    }

    void downloadIm(double* h_Im, const std::size_t nCells)
    {
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            h_Im, d_Im,
            sizeof(double)*nCells, cudaMemcpyDeviceToHost
        ));
    }

    void free()
    {
        if (!allocated) return;
        auto safeFree = [](double*& p)
        {
            if (p) { cudaFree(p); p = nullptr; }
        };
        safeFree(d_states);
        safeFree(d_rates);
        safeFree(d_support);
        safeFree(d_constants);
        safeFree(d_cellConstants);
        safeFree(d_Im);
        safeFree(d_vmStateStart);
        safeFree(d_vmStateRate);
        safeFree(d_statesStart);
        safeFree(d_trialRow);
        statesBytes = 0;
        uploadedConstants_.clear();
        cellConstantsRevisionValid_ = false;
        nConstants_ = 0;
        nCells_ = 0;
        hostDirty = true;
        deviceDirty = false;
        allocated = false;
    }
};

} // End namespace Foam

#endif // HAS_CUDA

#endif

// ************************************************************************* //
