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
    Compare fused Euler kernels against the original separate GPU kernels.
\*---------------------------------------------------------------------------*/

#include "TNNP_2004Batch.H"
#include "TNNP_2004.H"
#include "batchedIonicCoreCUDA.H"
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace Foam
{
void launchTnnpBatchKernel(double, const double*, const double*, bool, int,
    double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchTnnpEulerStepKernel(double*, const double*, double, int, int, bool, int);
void launchTnnpScaleIonKernel(const double*, double*, double, int, int);
void launchTnnpFusedEulerKernel(double, double, const double*, const double*,
    bool, int, double*, double*, double*, double*, bool, bool, StimulusProtocolPOD);
}

namespace
{
void check(cudaError_t status)
{
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

struct Buffer
{
    double* data = nullptr;
    std::size_t size;
    explicit Buffer(std::size_t n) : size(n)
    {
        check(cudaMalloc(reinterpret_cast<void**>(&data), n*sizeof(double)));
        check(cudaMemset(data, 0, n*sizeof(double)));
    }
    ~Buffer() { cudaFree(data); }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    void upload(const std::vector<double>& values)
    {
        check(cudaMemcpy(data, values.data(), size*sizeof(double), cudaMemcpyHostToDevice));
    }
    std::vector<double> download() const
    {
        std::vector<double> values(size);
        check(cudaMemcpy(values.data(), data, size*sizeof(double), cudaMemcpyDeviceToHost));
        return values;
    }
};

double compare(const Buffer& reference, const Buffer& candidate)
{
    const auto a = reference.download(), b = candidate.download();
    double maximum = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        const double error = std::abs(a[i]-b[i]);
        if (!std::isfinite(a[i]) || !std::isfinite(b[i])
            || error > 1e-12 + 1e-12*std::abs(a[i]))
            throw std::runtime_error("fused Euler parity failed");
        maximum = std::max(maximum, error);
    }
    return maximum;
}
}

int main()
{
    try
    {
        {
            Foam::batchedIonicCoreCUDA core;
            core.allocate(2, NUM_STATES, Foam::NUM_TNNP_BATCH_SUPPORT, NUM_CONSTANTS);
            if (core.d_cellConstants)
                throw std::runtime_error("homogeneous storage eagerly allocated cell constants");
            std::vector<double> values(NUM_CONSTANTS, 1.0);
            if (!core.uploadConstants(values.data(), values.size())
             || core.uploadConstants(values.data(), values.size()))
                throw std::runtime_error("constant residency initial/repeated upload failed");
            auto identical = values;
            if (core.uploadConstants(identical.data(), identical.size()))
                throw std::runtime_error("constant residency depends on pointer identity");
            values[0] = 0.0;
            if (!core.uploadConstants(values.data(), values.size()))
                throw std::runtime_error("in-place constant change was ignored");
            values[0] = -0.0;
            if (!core.uploadConstants(values.data(), values.size()))
                throw std::runtime_error("constant bit-pattern change was ignored");
            std::vector<double> downloaded(values.size());
            check(cudaMemcpy(downloaded.data(), core.d_constants,
                values.size()*sizeof(double), cudaMemcpyDeviceToHost));
            if (std::memcmp(downloaded.data(), values.data(), values.size()*sizeof(double)))
                throw std::runtime_error("device constants are stale");
            std::vector<double> cellValues(2*NUM_CONSTANTS,2.0),cellReadback(cellValues.size());
            core.uploadCellConstants(cellValues.data(),2,NUM_CONSTANTS);
            if (!core.d_cellConstants) throw std::runtime_error("lazy constant allocation failed");
            cellValues[1]=3.0;
            core.uploadCellConstants(cellValues.data(),2,NUM_CONSTANTS);
            check(cudaMemcpy(cellReadback.data(),core.d_cellConstants,
                cellValues.size()*sizeof(double),cudaMemcpyDeviceToHost));
            if (cellReadback!=cellValues) throw std::runtime_error("heterogeneous constant mutation lost");
            core.hostDirty = false;
            core.deviceDirty = true;
            core.free();
            core.allocate(2, NUM_STATES, Foam::NUM_TNNP_BATCH_SUPPORT, NUM_CONSTANTS);
            if (!core.hostDirty || core.deviceDirty
             || !core.uploadConstants(values.data(), values.size()))
                throw std::runtime_error("constant residency was not reset on reallocation");
            std::cout << "CUDA_CONSTANT_RESIDENCY_PASS\n";
        }
        constexpr int cells = 257; // Includes a partially populated CUDA block.
        constexpr double dt = 0.0004; // TNNP model time is milliseconds.
        Foam::StimulusProtocolPOD stimulus{};
        for (bool heterogeneous : {false, true})
        for (bool solveVm : {false, true})
        {
            std::vector<double> constants(NUM_CONSTANTS), initial(NUM_STATES);
            std::vector<double> unusedRates(NUM_STATES);
            TNNPinitConsts(constants.data(), unusedRates.data(), initial.data(),
                           0, Foam::dictionary::null);
            std::vector<double> states(cells*NUM_STATES), cellConstants(cells*NUM_CONSTANTS);
            for (int cell = 0; cell < cells; ++cell)
            {
                std::vector<double> localConstants(NUM_CONSTANTS), localStates(NUM_STATES);
                TNNPinitConsts(localConstants.data(), unusedRates.data(), localStates.data(),
                               heterogeneous ? cell%3 : 0, Foam::dictionary::null);
                for (int state = 0; state < NUM_STATES; ++state)
                    states[state*cells+cell] = localStates[state];
                states[V*cells+cell] += 0.01*cell;
                std::copy(localConstants.begin(), localConstants.end(),
                          cellConstants.begin()+cell*NUM_CONSTANTS);
            }
            Buffer c(NUM_CONSTANTS), cc(cellConstants.size());
            Buffer sa(states.size()), sb(states.size()), ra(states.size()), rb(states.size());
            Buffer aa(cells*Foam::NUM_TNNP_BATCH_SUPPORT), ab(cells*Foam::NUM_TNNP_BATCH_SUPPORT);
            Buffer ia(cells), ib(cells);
            c.upload(constants); cc.upload(cellConstants); sa.upload(states); sb.upload(states);
            double maxState = 0, maxRate = 0, maxSupport = 0;
            for (int step = 0; step < 100; ++step)
            {
                Foam::launchTnnpBatchKernel(step*dt, c.data, cc.data, heterogeneous,
                    cells, sa.data, ra.data, aa.data, 0, solveVm, stimulus);
                Foam::launchTnnpEulerStepKernel(sa.data, ra.data, dt,
                    cells, NUM_STATES, solveVm, V);
                Foam::launchTnnpFusedEulerKernel(step*dt, dt, c.data, cc.data,
                    heterogeneous, cells, sb.data, rb.data, ab.data, ib.data,
                    true, solveVm, stimulus);
                maxState = std::max(maxState, compare(sa, sb));
                maxRate = std::max(maxRate, compare(ra, rb));
                maxSupport = std::max(maxSupport, compare(aa, ab));
                if (step == 49)
                {
                    // Exercise a host-state roundtrip used by checkpoint/restart.
                    sa.upload(sa.download()); sb.upload(sb.download());
                }
            }
            Foam::launchTnnpBatchKernel(100*dt, c.data, cc.data, heterogeneous,
                cells, sa.data, ra.data, aa.data, 0, solveVm, stimulus);
            Foam::launchTnnpScaleIonKernel(aa.data, ia.data, 1.0, cells,
                Foam::TNNP_BATCH_SUPPORT_Iion_cm);
            Foam::launchTnnpFusedEulerKernel(100*dt, 0, c.data, cc.data,
                heterogeneous, cells, sb.data, rb.data, ab.data, ib.data,
                false, solveVm, stimulus);
            compare(sa, sb); compare(ra, rb); compare(aa, ab);
            std::cout << "heterogeneous=" << heterogeneous << " solveVm=" << solveVm
                      << " maxState=" << maxState << " maxRate=" << maxRate
                      << " maxSupport=" << maxSupport << " maxCurrent=" << compare(ia, ib)
                      << '\n';
        }
        std::cout << "TNNP_EULER_FUSION_PARITY_PASS\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
