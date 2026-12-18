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

#include "BuenoOrovio_2008Batch.H"
#include "BuenoOrovio_2008.H"
#include "batchedIonicCoreCUDA.H"
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace Foam
{
void launchBuenoBatchKernel(double, const double*, const double*, bool, int,
    const double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchBuenoEulerStepKernel(double*, const double*, double, int, int, bool, int);
void launchBuenoScaleIonKernel(const double*, double*, double, int, int);
void launchBuenoFusedEulerKernel(double, double, const double*, const double*,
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
        constexpr int cells = 257; // Includes a partially populated CUDA block.
        constexpr double dt = 0.0004; // BuenoOrovio model time is milliseconds.
        Foam::StimulusProtocolPOD stimulus{};
        stimulus.stimPeriodS1=1; stimulus.nStim1=1;
        stimulus.stimDuration=0.02; stimulus.stimAmplitude=0.04;
        for (bool heterogeneous : {false, true})
        for (bool solveVm : {false, true})
        {
            std::vector<double> constants(NUM_CONSTANTS), initial(NUM_STATES);
            std::vector<double> unusedRates(NUM_STATES);
            BuenoOrovioinitConsts(constants.data(), unusedRates.data(), initial.data(),
                           0, Foam::dictionary::null);
            std::vector<double> states(cells*NUM_STATES), cellConstants(cells*NUM_CONSTANTS);
            for (int cell = 0; cell < cells; ++cell)
            {
                std::vector<double> localConstants(NUM_CONSTANTS), localStates(NUM_STATES);
                BuenoOrovioinitConsts(localConstants.data(), unusedRates.data(), localStates.data(),
                               heterogeneous ? cell%3 : 0, Foam::dictionary::null);
                for (int state = 0; state < NUM_STATES; ++state)
                    states[state*cells+cell] = localStates[state];
                states[u*cells+cell] = 0.2*(cell%7);
                std::copy(localConstants.begin(), localConstants.end(),
                          cellConstants.begin()+cell*NUM_CONSTANTS);
            }
            auto scalarStates=states;
            Buffer c(NUM_CONSTANTS), cc(cellConstants.size());
            Buffer sa(states.size()), sb(states.size()), ra(states.size()), rb(states.size());
            Buffer aa(cells*Foam::NUM_BO_BATCH_SUPPORT), ab(cells*Foam::NUM_BO_BATCH_SUPPORT);
            Buffer ia(cells), ib(cells);
            c.upload(constants); cc.upload(cellConstants); sa.upload(states); sb.upload(states);
            double maxState = 0, maxRate = 0, maxSupport = 0;
            for (int step = 0; step < 100; ++step)
            {
                Foam::launchBuenoBatchKernel(step*dt, c.data, cc.data, heterogeneous,
                    cells, sa.data, ra.data, aa.data, 0, solveVm, stimulus);
                Foam::launchBuenoEulerStepKernel(sa.data, ra.data, dt,
                    cells, NUM_STATES, solveVm, u);
                Foam::launchBuenoFusedEulerKernel(step*dt, dt, c.data, cc.data,
                    heterogeneous, cells, sb.data, rb.data, ab.data, ib.data,
                    true, solveVm, stimulus);
                std::vector<double> scalarRates(states.size()), scalarSupport(cells*Foam::NUM_BO_BATCH_SUPPORT);
                for(int cell=0;cell<cells;++cell)
                    Foam::BuenoOrovioComputeVariablesBatch(step*dt,
                        heterogeneous?cellConstants.data()+cell*NUM_CONSTANTS:constants.data(),
                        cells,cell,cell+1,scalarStates.data(),scalarRates.data(),scalarSupport.data(),solveVm,stimulus);
                for(int state=0;state<NUM_STATES;++state)
                    if(solveVm || state!=u)
                        for(int cell=0;cell<cells;++cell)
                        {const int i=state*cells+cell;scalarStates[i]+=dt*scalarRates[i];}
                const auto gpuStates=sb.download();
                for(std::size_t i=0;i<scalarStates.size();++i)
                    if(!std::isfinite(gpuStates[i]) || std::abs(gpuStates[i]-scalarStates[i])>1e-12+1e-12*std::abs(scalarStates[i]))
                        throw std::runtime_error("CPU/GPU Bueno state mismatch");
                maxState = std::max(maxState, compare(sa, sb));
                maxRate = std::max(maxRate, compare(ra, rb));
                maxSupport = std::max(maxSupport, compare(aa, ab));
                if (step == 49)
                {
                    // Exercise a host-state roundtrip used by checkpoint/restart.
                    sa.upload(sa.download()); sb.upload(sb.download());
                }
            }
            Foam::launchBuenoBatchKernel(100*dt, c.data, cc.data, heterogeneous,
                cells, sa.data, ra.data, aa.data, 0, solveVm, stimulus);
            Foam::launchBuenoScaleIonKernel(aa.data, ia.data, 85.7, cells,
                Foam::BO_BATCH_SUPPORT_Iion);
            Foam::launchBuenoFusedEulerKernel(100*dt, 0, c.data, cc.data,
                heterogeneous, cells, sb.data, rb.data, ab.data, ib.data,
                false, solveVm, stimulus);
            compare(sa, sb); compare(ra, rb); compare(aa, ab);
            std::cout << "heterogeneous=" << heterogeneous << " solveVm=" << solveVm
                      << " maxState=" << maxState << " maxRate=" << maxRate
                      << " maxSupport=" << maxSupport << " maxCurrent=" << compare(ia, ib)
                      << '\n';
        }
        std::cout << "BuenoOrovio_EULER_FUSION_PARITY_PASS\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
