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
    Compare resident CPU, separate and fused Euler execution for ionic models.
\*---------------------------------------------------------------------------*/

#if IONIC_PERFORMANCE_MODEL == 1
#include "TNNP_2004Batch.H"
#define INIT_CONSTANTS TNNPinitConsts
#define VOLTAGE_STATE V
#define SUPPORT_COUNT Foam::NUM_TNNP_BATCH_SUPPORT
#define RHS Foam::TNNPComputeVariablesBatch
#define LAUNCH_BATCH launchTnnpBatchKernel
#define LAUNCH_STEP launchTnnpEulerStepKernel
#define LAUNCH_SCALE launchTnnpScaleIonKernel
#define LAUNCH_FUSED launchTnnpFusedEulerKernel
#define CURRENT_SLOT Foam::TNNP_BATCH_SUPPORT_Iion_cm
#define CURRENT_SCALE 1.0
constexpr const char* modelName="TNNP";
constexpr double voltagePerturbation=0.01;
#elif IONIC_PERFORMANCE_MODEL == 2
#include "BuenoOrovio_2008Batch.H"
#define INIT_CONSTANTS BuenoOrovioinitConsts
#define VOLTAGE_STATE u
#define SUPPORT_COUNT Foam::NUM_BO_BATCH_SUPPORT
#define RHS Foam::BuenoOrovioComputeVariablesBatch
#define LAUNCH_BATCH launchBuenoBatchKernel
#define LAUNCH_STEP launchBuenoEulerStepKernel
#define LAUNCH_SCALE launchBuenoScaleIonKernel
#define LAUNCH_FUSED launchBuenoFusedEulerKernel
#define CURRENT_SLOT Foam::BO_BATCH_SUPPORT_Iion
#define CURRENT_SCALE 85.7
constexpr const char* modelName="BuenoOrovio";
constexpr double voltagePerturbation=0.00001;
#elif IONIC_PERFORMANCE_MODEL == 3
#include "TWorld_2025Batch.H"
#define INIT_CONSTANTS TWorldinitConsts
#define VOLTAGE_STATE v
#define SUPPORT_COUNT Foam::NUM_TWORLD_BATCH_SUPPORT
#define LAUNCH_BATCH launchTWorldBatchKernel
#define LAUNCH_STEP launchTWorldEulerStepKernel
#define LAUNCH_SCALE launchTWorldScaleIonKernel
#define LAUNCH_FUSED launchTWorldFusedEulerKernel
#define CURRENT_SLOT Foam::TWORLD_BATCH_SUPPORT_Iion_cm
#define CURRENT_SCALE 1.0
constexpr const char* modelName="TWorld";
constexpr double voltagePerturbation=0.01;
#elif IONIC_PERFORMANCE_MODEL == 4
#include "Gaur_2021Batch.H"
#define INIT_CONSTANTS GaurinitConsts
#define VOLTAGE_STATE cell_v
#define SUPPORT_COUNT Foam::NUM_GAUR_BATCH_SUPPORT
#define RHS Foam::GaurComputeVariablesBatch
#define LAUNCH_BATCH launchGaurBatchKernel
#define LAUNCH_STEP launchGaurEulerStepKernel
#define LAUNCH_SCALE launchGaurScaleIonKernel
#define CURRENT_SLOT Foam::GAUR_BATCH_SUPPORT_Iion_cm
#define CURRENT_SCALE 1.0
constexpr const char* modelName="Gaur";
constexpr double voltagePerturbation=0.01;
#else
#error "Unsupported ionic performance model"
#endif
#include <cuda_runtime.h>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace Foam
{
#if IONIC_PERFORMANCE_MODEL == 4
void LAUNCH_BATCH(double,const double*,int,const double*,double*,double*,int,bool,StimulusProtocolPOD);
#elif IONIC_PERFORMANCE_MODEL == 1 || IONIC_PERFORMANCE_MODEL == 3
void LAUNCH_BATCH(double,const double*,const double*,bool,int,double*,double*,double*,int,bool,StimulusProtocolPOD);
#else
void LAUNCH_BATCH(double,const double*,const double*,bool,int,const double*,double*,double*,int,bool,StimulusProtocolPOD);
#endif
void LAUNCH_STEP(double*,const double*,double,int,int,bool,int);
void LAUNCH_SCALE(const double*,double*,double,int,int);
#if IONIC_PERFORMANCE_MODEL != 4
void LAUNCH_FUSED(double,double,const double*,const double*,bool,int,double*,double*,double*,double*,bool,bool,StimulusProtocolPOD);
#endif
#if IONIC_PERFORMANCE_MODEL == 3
void launchTWorldEulerRhsKernel(double,const double*,const double*,bool,int,double*,double*,double*,int,bool,StimulusProtocolPOD);
#endif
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
        if(argc!=7) throw std::runtime_error("usage: testIonicEulerPerformance cells updates repeats warmups output-file cpu|separate|fused");
        const int cells=std::stoi(argv[1]), updates=std::stoi(argv[2]);
        const int repeats=std::stoi(argv[3]), warmups=std::stoi(argv[4]);
        if(cells<1 || updates<1 || repeats<1 || warmups<0)
            throw std::runtime_error("invalid benchmark dimensions");
        const std::string mode=argv[6];
        if(mode!="cpu" && mode!="separate" && mode!="fused")
            throw std::runtime_error("invalid execution mode");

#if IONIC_PERFORMANCE_MODEL == 4
        if(mode=="fused") throw std::runtime_error("Gaur has no fused Euler kernel");
#endif
        const bool host=mode=="cpu";
        constexpr int substeps=5;
        constexpr double dt=0.0004; // Model time units, as in scalar parity test.
        std::vector<double> constants(NUM_CONSTANTS), initial(NUM_STATES), unused(NUM_STATES);
#if IONIC_PERFORMANCE_MODEL == 3
        INIT_CONSTANTS(constants.data(),unused.data(),initial.data(),0,0,Foam::dictionary::null);
#else
        INIT_CONSTANTS(constants.data(),unused.data(),initial.data(),0,Foam::dictionary::null);
#endif
        std::vector<double> seed(std::size_t(cells)*NUM_STATES);
        for(int state=0;state<NUM_STATES;++state)
        for(int cell=0;cell<cells;++cell)
            seed[std::size_t(state)*cells+cell]=initial[state]+(state==VOLTAGE_STATE ? voltagePerturbation*(cell%257) : 0.0);
        Buffer c(NUM_CONSTANTS), states(seed.size()), rates(seed.size());
        Buffer support(std::size_t(cells)*SUPPORT_COUNT), current(cells);
        c.upload(constants);
        Foam::StimulusProtocolPOD stimulus{};
        stimulus.stimPeriodS1=1; stimulus.nStim1=1;
        stimulus.stimDuration=0.02; stimulus.stimAmplitude=1;
        std::vector<double> hostStates(seed),hostRates(seed.size()),hostSupport(std::size_t(cells)*SUPPORT_COUNT),hostCurrent(cells);
        auto evaluate = [&](double time, bool advance)
        {
            if(host)
            {
#if IONIC_PERFORMANCE_MODEL == 3
                if(advance) Foam::TWorldComputeVariablesBatch<false>(time,constants.data(),cells,0,cells,hostStates.data(),hostRates.data(),hostSupport.data(),false,stimulus);
                else Foam::TWorldComputeVariablesBatch<true>(time,constants.data(),cells,0,cells,hostStates.data(),hostRates.data(),hostSupport.data(),false,stimulus);
#else
                RHS(time,constants.data(),cells,0,cells,hostStates.data(),hostRates.data(),hostSupport.data(),false,stimulus);
#endif
                if(advance)
                {
                    for(int state=0;state<NUM_STATES;++state)
                        if(state!=VOLTAGE_STATE)
                            for(int cell=0;cell<cells;++cell)
                            {const int i=state*cells+cell;hostStates[i]+=dt*hostRates[i];}
                }
                else for(int cell=0;cell<cells;++cell)
                    hostCurrent[cell]=CURRENT_SCALE*hostSupport[CURRENT_SLOT*cells+cell];
            }
#if IONIC_PERFORMANCE_MODEL != 4
            else if(mode=="fused") Foam::LAUNCH_FUSED(time,advance?dt:0.0,c.data,nullptr,false,cells,
                states.data,rates.data,support.data,current.data,advance,false,stimulus);
#endif
            else
            {
#if IONIC_PERFORMANCE_MODEL == 4
                Foam::LAUNCH_BATCH(time,c.data,cells,states.data,rates.data,support.data,0,false,stimulus);
#elif IONIC_PERFORMANCE_MODEL == 3
                if(advance) Foam::launchTWorldEulerRhsKernel(time,c.data,nullptr,false,cells,states.data,rates.data,support.data,0,false,stimulus);
                else Foam::LAUNCH_BATCH(time,c.data,nullptr,false,cells,states.data,rates.data,support.data,0,false,stimulus);
#else
                Foam::LAUNCH_BATCH(time,c.data,nullptr,false,cells,states.data,rates.data,support.data,0,false,stimulus);
#endif
                if(advance) Foam::LAUNCH_STEP(states.data,rates.data,dt,cells,NUM_STATES,false,VOLTAGE_STATE);
                else Foam::LAUNCH_SCALE(support.data,current.data,CURRENT_SCALE,cells,CURRENT_SLOT);
            }
        };
        Event begin,end;
        std::cout.precision(17);
        std::cout<<"model,mode,states,cells,updates,repetition,event_seconds,host_seconds,kernel_launches\n";
        for(int repetition=-warmups;repetition<repeats;++repetition)
        {
            if(host) hostStates=seed; else states.upload(seed); // Outside measurement; all repeats start identically.
            const auto started=std::chrono::steady_clock::now();
            if(!host) check(cudaEventRecord(begin.event));
            for(int step=0;step<updates;++step)
            {
                for(int sub=0;sub<substeps;++sub) evaluate((step*substeps+sub)*dt,true);
                evaluate((step+1)*substeps*dt,false);
            }
            if(!host) {check(cudaEventRecord(end.event));check(cudaEventSynchronize(end.event));}
            const double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
            float milliseconds=0;if(!host) check(cudaEventElapsedTime(&milliseconds,begin.event,end.event));
            if(repetition>=0) std::cout<<modelName<<','<<mode<<','<<NUM_STATES<<','<<cells<<','<<updates<<','<<repetition<<','
                <<(host?wall:milliseconds/1000.0)<<','<<wall<<','<<(host?0:updates*(mode=="fused"?substeps+1:2*substeps+2))<<'\n';
        }
        auto output=host?hostStates:states.download();
        for(const auto& values : {host?hostRates:rates.download(),host?hostSupport:support.download(),host?hostCurrent:current.download()})
            output.insert(output.end(),values.begin(),values.end());
        for(double value:output) if(!std::isfinite(value)) throw std::runtime_error("nonfinite output");
        std::ofstream file(argv[5],std::ios::binary);
        file.write(reinterpret_cast<const char*>(output.data()),output.size()*sizeof(double));
        if(!file) throw std::runtime_error("could not save benchmark states");
        return 0;
    }
    catch(const std::exception& error)
    { std::cerr<<error.what()<<'\n';return 1; }
}
