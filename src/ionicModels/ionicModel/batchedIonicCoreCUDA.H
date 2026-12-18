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

namespace Foam
{

// Apply the tissue solver's linearly extrapolated voltage to the voltage
// slice of a device-resident SoA state array before evaluating ionic rates.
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
    // Exact host snapshot: constants can change in place, so pointer identity
    // is insufficient to decide whether the device copy is current.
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

    bool hostDirty   = true;
    bool deviceDirty = false;
    bool allocated   = false;

    batchedIonicCoreCUDA() = default;

    batchedIonicCoreCUDA(const batchedIonicCoreCUDA&) = delete;
    batchedIonicCoreCUDA& operator=(const batchedIonicCoreCUDA&) = delete;

    // The host now owns a replacement state. A pending device readback must
    // never overwrite it, and the next device advance must upload every row.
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
        // Raw uploads invalidate the revision supplied by a cached caller.
        cellConstantsRevisionValid_ = false;
        // Homogeneous models never use this potentially large table.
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

    // The owner must increment revision whenever the exact table contents
    // change. Allocation and raw uploads invalidate this resident revision.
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

    void syncSupportDeviceToHost(double* h_support, const std::size_t nSupport, const std::size_t nCells)
    {
        if (!h_support || nSupport == 0) return;
        CARDIAC_CUDA_CHECK(cudaMemcpy
        (
            h_support, d_support,
            sizeof(double)*nSupport*nCells, cudaMemcpyDeviceToHost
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
