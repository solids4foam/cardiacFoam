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
    Measure resident TWorld Euler GPU work without diffusion or host transfers.
\*---------------------------------------------------------------------------*/

#include "TWorld_2025Batch.H"
#include <cuda_runtime.h>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace Foam
{
void launchTWorldFusedEulerKernel(double, double, const double*, const double*, bool, int,
    double*, double*, double*, double*, bool, bool, StimulusProtocolPOD);
}

namespace
{
void check(cudaError_t error)
{
    if (error != cudaSuccess) throw std::runtime_error(cudaGetErrorString(error));
}
struct Buffer
{
    double* data = nullptr;
    std::size_t size;
    explicit Buffer(std::size_t count) : size(count)
    {
        check(cudaMalloc(reinterpret_cast<void**>(&data), count*sizeof(double)));
        check(cudaMemset(data, 0, count*sizeof(double)));
    }
    ~Buffer() { cudaFree(data); }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    void upload(const std::vector<double>& values)
    {
        if(values.size()!=size) throw std::runtime_error("buffer size mismatch");
        check(cudaMemcpy(data, values.data(), size*sizeof(double), cudaMemcpyHostToDevice));
    }
    std::vector<double> download() const
    {
        std::vector<double> result(size);
        check(cudaMemcpy(result.data(),data,size*sizeof(double),cudaMemcpyDeviceToHost));
        for(double value:result) if(!std::isfinite(value))
            throw std::runtime_error("nonfinite benchmark output");
        return result;
    }
};
struct Event
{
    cudaEvent_t event;
    Event() { check(cudaEventCreate(&event)); }
    ~Event() { cudaEventDestroy(event); }
    Event(const Event&) = delete;
    Event& operator=(const Event&) = delete;
};
}

int main(int argc, char** argv)
{
    try
    {
        if(argc!=6) throw std::runtime_error("usage: testTWorldEulerPerformance cells updates repeats warmups state-file");
        const int cells=std::stoi(argv[1]), updates=std::stoi(argv[2]);
        const int repeats=std::stoi(argv[3]), warmups=std::stoi(argv[4]);
        if(cells<1 || updates<1 || repeats<1 || warmups<0)
            throw std::runtime_error("invalid benchmark dimensions");
        constexpr int substeps=5;
        constexpr double dt=0.0004; // Model time units, as in scalar parity test.
        std::vector<double> constants(NUM_CONSTANTS), initial(NUM_STATES), unused(NUM_STATES);
        TWorldinitConsts(constants.data(),unused.data(),initial.data(),0,0,Foam::dictionary::null);
        std::vector<double> seed(std::size_t(cells)*NUM_STATES);
        for(int state=0;state<NUM_STATES;++state)
        for(int cell=0;cell<cells;++cell)
            seed[std::size_t(state)*cells+cell]=initial[state]+(state==v ? 0.01*(cell%257) : 0.0);
        Buffer c(NUM_CONSTANTS), states(seed.size()), rates(seed.size());
        Buffer support(std::size_t(cells)*Foam::NUM_TWORLD_BATCH_SUPPORT), current(cells);
        c.upload(constants);
        Foam::StimulusProtocolPOD stimulus{};
        stimulus.stimPeriodS1=1; stimulus.nStim1=1;
        stimulus.stimDuration=0.02; stimulus.stimAmplitude=1;
        Event begin,end;
        std::cout.precision(17);
        std::cout<<"cells,updates,repetition,event_seconds,host_seconds,kernel_launches\n";
        for(int repetition=-warmups;repetition<repeats;++repetition)
        {
            states.upload(seed); // Outside measurement; all repeats start identically.
            const auto started=std::chrono::steady_clock::now();
            check(cudaEventRecord(begin.event));
            for(int step=0;step<updates;++step)
            {
                for(int sub=0;sub<substeps;++sub)
                    Foam::launchTWorldFusedEulerKernel((step*substeps+sub)*dt,dt,
                        c.data,nullptr,false,cells,states.data,rates.data,support.data,
                        current.data,true,false,stimulus);
                Foam::launchTWorldFusedEulerKernel((step+1)*substeps*dt,0.0,
                    c.data,nullptr,false,cells,states.data,rates.data,support.data,
                    current.data,false,false,stimulus);
            }
            check(cudaEventRecord(end.event));
            check(cudaEventSynchronize(end.event));
            const double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
            float milliseconds=0;check(cudaEventElapsedTime(&milliseconds,begin.event,end.event));
            if(repetition>=0) std::cout<<cells<<','<<updates<<','<<repetition<<','
                <<milliseconds/1000.0<<','<<wall<<','<<updates*(substeps+1)<<'\n';
        }
        const auto output=states.download(); rates.download();support.download();current.download();
        std::ofstream file(argv[5],std::ios::binary);
        file.write(reinterpret_cast<const char*>(output.data()),output.size()*sizeof(double));
        if(!file) throw std::runtime_error("could not save benchmark states");
        return 0;
    }
    catch(const std::exception& error)
    { std::cerr<<error.what()<<'\n';return 1; }
}
