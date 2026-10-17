// Separate diagnostic harness: no production equation or kernel changes.
#include "TWorld_2025Batch.H"
#define INIT_CONSTANTS TWorldinitConsts
#define VOLTAGE_STATE v
#define SUPPORT_COUNT Foam::NUM_TWORLD_BATCH_SUPPORT
#define LAUNCH_BATCH launchTWorldBatchKernel
#define LAUNCH_SCALE launchTWorldScaleIonKernel
#define LAUNCH_FUSED launchTWorldFusedEulerKernel
#define CURRENT_SLOT Foam::TWORLD_BATCH_SUPPORT_Iion_cm
#define CURRENT_SCALE 1.0
constexpr const char* modelName="TWorld";
#include <cuda_runtime.h>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <thread>
#include <cstdlib>
#include <memory>
#include <algorithm>
#include "RLHostReference.H"

namespace Foam
{
void LAUNCH_BATCH(double,const double*,const double*,bool,int,double*,double*,double*,int,bool,StimulusProtocolPOD);
void LAUNCH_STEP(double*,const double*,double,int,int,bool,int);
void LAUNCH_SCALE(const double*,double*,double,int,int);
void LAUNCH_FUSED(double,double,const double*,const double*,bool,int,double*,double*,double*,double*,bool,bool,StimulusProtocolPOD);
void launchTWorldFusedRushLarsenKernel(double,double,const double*,const double*,bool,int,double*,double*,double*,bool,StimulusProtocolPOD);
void launchTWorldRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
void launchTWorldFusedRushLarsenDiagnostic(double,double,const double*,const double*,bool,int,double*,double*,double*,bool,StimulusProtocolPOD,cudaStream_t);
void launchTWorldFusedFinalDiagnostic(double,const double*,const double*,bool,int,double*,double*,double*,double*,bool,StimulusProtocolPOD,cudaStream_t);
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
struct Stream
{
    cudaStream_t stream{};
    Stream() { check(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking)); }
    ~Stream() { cudaStreamDestroy(stream); }
    Stream(const Stream&) = delete;
    Stream& operator=(const Stream&) = delete;
};
struct ReplayGrid
{
    int begin, cells;
    Buffer states,rates,support,current,forcing,constants;
    std::vector<double> seed,voltage,hostCurrent;
    std::unique_ptr<Stream> stream;
    bool pinnedVoltage=false,pinnedCurrent=false;
    ReplayGrid(int first,int n,int global,int updates,const std::vector<double>& globalSeed,
        const std::vector<double>& globalVoltage,const std::vector<double>& cellConstants)
    : begin(first),cells(n),states(std::size_t(n)*NUM_STATES),rates(std::size_t(n)*NUM_STATES),
      support(std::size_t(n)*SUPPORT_COUNT),current(n),forcing(std::size_t(n)*updates),
      constants(cellConstants.empty()?1:std::size_t(n)*NUM_CONSTANTS),
      seed(std::size_t(n)*NUM_STATES),voltage(std::size_t(n)*updates),hostCurrent(n)
    {
        for(int row=0;row<NUM_STATES;++row)
            std::copy_n(globalSeed.data()+std::size_t(row)*global+first,n,seed.data()+std::size_t(row)*n);
        for(int row=0;row<updates;++row)
            std::copy_n(globalVoltage.data()+std::size_t(row)*global+first,n,voltage.data()+std::size_t(row)*n);
        forcing.upload(voltage);
        if(!cellConstants.empty())
        {
            std::vector<double> local(cellConstants.begin()+std::size_t(first)*NUM_CONSTANTS,
                cellConstants.begin()+std::size_t(first+n)*NUM_CONSTANTS);
            constants.upload(local);
        }
    }
    ~ReplayGrid()
    {
        if(pinnedCurrent) cudaHostUnregister(hostCurrent.data());
        if(pinnedVoltage) cudaHostUnregister(voltage.data());
    }
};

}

int main(int argc, char** argv)
{
    try
    {
        if(argc==3 && std::string(argv[1])=="--seed")
        {
            std::vector<double> c(NUM_CONSTANTS), a(NUM_STATES), x(NUM_STATES);
            TWorldinitConsts(c.data(),a.data(),x.data(),0,0,Foam::dictionary::null);
            std::ofstream f(argv[2],std::ios::binary);
            f.write(reinterpret_cast<const char*>(x.data()),x.size()*sizeof(double));
            f.write(reinterpret_cast<const char*>(c.data()),c.size()*sizeof(double));
            if(!f) throw std::runtime_error("seed export failed");
            std::cout<<NUM_STATES<<" "<<NUM_CONSTANTS<<" "<<v<<" "<<Foam::NUM_TWORLD_BATCH_SUPPORT<<" "<<AC_GNa<<"\n";
            return 0;
        }
        if(argc!=9) throw std::runtime_error("usage: testTWorldRLReplay cells updates repeats warmups output-file separate|fused resident|service|completion fixture-prefix");
        const int cells=std::stoi(argv[1]), updates=std::stoi(argv[2]);
        const int repeats=std::stoi(argv[3]), warmups=std::stoi(argv[4]);
        if(cells<1 || updates<1 || repeats<1 || warmups<0)
            throw std::runtime_error("invalid benchmark dimensions");
        const std::string mode=argv[6];
        if(mode!="cpu" && mode!="separate" && mode!="fused")
            throw std::runtime_error("invalid execution mode");

        const bool host=mode=="cpu";
        constexpr int substeps=4;
        double dt=0.00625; // Model time units, as in scalar parity test.
        std::vector<double> constants(NUM_CONSTANTS), initial(NUM_STATES), unused(NUM_STATES);
        INIT_CONSTANTS(constants.data(),unused.data(),initial.data(),0,0,Foam::dictionary::null);
        const std::string cadence=argv[7], prefix=argv[8];
        if(cadence!="resident" && cadence!="service" && cadence!="completion") throw std::runtime_error("invalid cadence");
        std::vector<double> seed(std::size_t(cells)*NUM_STATES);
        auto load = [&](const std::string& name, std::vector<double>& values)
        {
            std::ifstream f(prefix+name,std::ios::binary);
            f.read(reinterpret_cast<char*>(values.data()),values.size()*sizeof(double));
            if(!f || f.peek()!=std::ifstream::traits_type::eof()) throw std::runtime_error("fixture dimension mismatch: "+name);
            for(double x:values) if(!std::isfinite(x)) throw std::runtime_error("nonfinite fixture");
        };
        double startSeconds=0.0, outerDt=25e-6;
        int format=0,ns=0,nc=0,vi=0,supportCount=0,steps=0;
        Foam::StimulusProtocolPOD stimulus{};
        std::ifstream contract(prefix+".contract");
        contract >> format >> ns >> nc >> vi >> supportCount >> startSeconds >> outerDt >> steps
            >> stimulus.stimStart >> stimulus.stimPeriodS1 >> stimulus.stimDuration
            >> stimulus.stimAmplitude >> stimulus.stimPeriodS2 >> stimulus.nStim1 >> stimulus.nStim2;
        if(!contract || format!=2 || ns!=NUM_STATES || nc!=NUM_CONSTANTS || vi!=v
            || supportCount!=SUPPORT_COUNT || !std::isfinite(startSeconds) || startSeconds<0
            || outerDt!=25e-6 || steps!=substeps)
            throw std::runtime_error("unsupported replay contract");
        for(double x:{stimulus.stimStart,stimulus.stimPeriodS1,stimulus.stimDuration,stimulus.stimAmplitude,stimulus.stimPeriodS2})
            if(!std::isfinite(x)) throw std::runtime_error("nonfinite stimulus");
        if(stimulus.nStim1<0 || stimulus.nStim2<0 || stimulus.stimDuration<0) throw std::runtime_error("invalid stimulus");
        dt=outerDt*1000.0/substeps;
        const double startModel=startSeconds*1000.0;

        load(".states",seed); load(".constants",constants);
        std::vector<double> voltage(std::size_t(updates)*cells); load(".voltage",voltage);
        std::vector<double> cellConstants;
        std::ifstream hetero(prefix+".cell_constants",std::ios::binary);
        const bool heterogeneous=bool(hetero);
        if(heterogeneous) {cellConstants.resize(std::size_t(cells)*NUM_CONSTANTS);load(".cell_constants",cellConstants);}
        const int gridCount=std::getenv("RL_REPLAY_GRIDS")?std::stoi(std::getenv("RL_REPLAY_GRIDS")):1;
        if(gridCount<1 || gridCount>cells || (host && gridCount!=1)) throw std::runtime_error("invalid grid organization");
        const int streamCount=std::getenv("RL_REPLAY_STREAMS")?std::stoi(std::getenv("RL_REPLAY_STREAMS")):0;
        if(streamCount!=0 && (host || mode!="fused" || gridCount!=4 || streamCount!=4))
            throw std::runtime_error("stream diagnostic requires four fused GPU grids in one process");
        Buffer c(NUM_CONSTANTS);c.upload(constants);
        std::vector<std::unique_ptr<ReplayGrid>> grids;
        int first=0;
        for(int grid=0;grid<gridCount;++grid)
        {
            const int n=cells/gridCount+(grid<cells%gridCount?1:0);
            grids.emplace_back(new ReplayGrid(first,n,cells,updates,seed,voltage,cellConstants));first+=n;
            if(streamCount)
            {
                auto& g=*grids.back();
                g.stream.reset(new Stream);
                check(cudaHostRegister(g.voltage.data(),g.voltage.size()*sizeof(double),cudaHostRegisterDefault));
                g.pinnedVoltage=true;
                check(cudaHostRegister(g.hostCurrent.data(),g.hostCurrent.size()*sizeof(double),cudaHostRegisterDefault));
                g.pinnedCurrent=true;
            }
        }
        if(streamCount) for(const auto& grid:grids)
        {
            unsigned int flags=0;check(cudaStreamGetFlags(grid->stream->stream,&flags));
            if(flags!=cudaStreamNonBlocking) throw std::runtime_error("stream flags mismatch");
            std::cerr<<"diagnostic_cuda_stream grid="<<(&grid-&grids[0])
                <<" handle="<<static_cast<void*>(grid->stream->stream)
                <<" flags="<<flags<<"\n";
        }

        std::vector<double> hostStates(seed),hostRates(seed.size()),hostSupport(std::size_t(cells)*SUPPORT_COUNT),hostCurrent(cells);
        auto evaluate = [&](double time, bool advance)
        {
            if(host)
            {
                if(heterogeneous) for(int cell=0;cell<cells;++cell)
                    Foam::TWorldComputeVariablesBatch(time,cellConstants.data()+std::size_t(cell)*NUM_CONSTANTS,cells,cell,cell+1,hostStates.data(),hostRates.data(),hostSupport.data(),false,stimulus);
                else Foam::TWorldComputeVariablesBatch(time,constants.data(),cells,0,cells,hostStates.data(),hostRates.data(),hostSupport.data(),false,stimulus);
                if(advance) for(int cell=0;cell<cells;++cell)
                    Foam::tWorldRLReplayAdvanceHost(hostStates.data(),hostRates.data(),hostSupport.data(),dt,cells,NUM_STATES,false,v,cell);
                else for(int cell=0;cell<cells;++cell) hostCurrent[cell]=hostSupport[CURRENT_SLOT*cells+cell];
            }
            else for(const auto& grid:grids)
            {
                auto& g=*grid;
                if(mode=="fused")
                {
                    if(streamCount)
                    {
                        if(advance) Foam::launchTWorldFusedRushLarsenDiagnostic(time,dt,c.data,g.constants.data,heterogeneous,g.cells,g.states.data,g.rates.data,g.support.data,false,stimulus,g.stream->stream);
                        else Foam::launchTWorldFusedFinalDiagnostic(time,c.data,g.constants.data,heterogeneous,g.cells,g.states.data,g.rates.data,g.support.data,g.current.data,false,stimulus,g.stream->stream);
                    }
                    else if(advance) Foam::launchTWorldFusedRushLarsenKernel(time,dt,c.data,g.constants.data,heterogeneous,g.cells,g.states.data,g.rates.data,g.support.data,false,stimulus);
                    else Foam::LAUNCH_FUSED(time,0.0,c.data,g.constants.data,heterogeneous,g.cells,g.states.data,g.rates.data,g.support.data,g.current.data,false,false,stimulus);
                }
                else
                {
                    Foam::LAUNCH_BATCH(time,c.data,g.constants.data,heterogeneous,g.cells,g.states.data,g.rates.data,g.support.data,0,false,stimulus);
                    if(advance) Foam::launchTWorldRushLarsenStepKernel(g.states.data,g.rates.data,g.support.data,dt,g.cells,NUM_STATES,false,v);
                    else Foam::LAUNCH_SCALE(g.support.data,g.current.data,CURRENT_SCALE,g.cells,CURRENT_SLOT);
                }
            }

        };
        auto snapshotOutput=[&]()
        {
            std::vector<double> output(std::size_t(cells)*(2*NUM_STATES+SUPPORT_COUNT+1));
            if(host)
            {
                std::size_t offset=0;
                for(const auto& values:{hostStates,hostRates,hostSupport,hostCurrent})
                {std::copy(values.begin(),values.end(),output.begin()+offset);offset+=values.size();}
            }
            else for(const auto& grid:grids)
            {
                std::size_t offset=0;
                for(const auto* buffer:{&grid->states,&grid->rates,&grid->support,&grid->current})
                {
                    const auto values=buffer->download();const int rows=buffer->size/grid->cells;
                    for(int row=0;row<rows;++row)
                        std::copy_n(values.data()+std::size_t(row)*grid->cells,grid->cells,output.data()+offset+std::size_t(row)*cells+grid->begin);
                    offset+=std::size_t(rows)*cells;
                }
            }
            for(double value:output) if(!std::isfinite(value)) throw std::runtime_error("nonfinite replay output");
            return output;
        };
        std::vector<double> firstOutput;
        Event begin,end;
        std::vector<std::unique_ptr<Event>> streamEnds;
        if(streamCount) for(int i=0;i<streamCount;++i) streamEnds.emplace_back(new Event);
        std::cout.precision(17);
        std::cout<<"model,mode,states,cells,updates,repetition,event_seconds,host_seconds,kernel_launches,cell_updates_per_s,cell_substeps_per_s,rhs_evaluations,current_evaluations,cadence,start_ns,end_ns,grids,d2d_voltage_staging_ops,h2d_voltage_staging_ops,d2h_current_ops,streams\n";
        for(int repetition=-warmups;repetition<repeats;++repetition)
        {
            if(host) hostStates=seed; else for(const auto& grid:grids) grid->states.upload(grid->seed); // Outside measurement; all repeats start identically.
            check(cudaDeviceSynchronize());
            if(repetition>=0 && std::getenv("RL_REPLAY_GATE"))
            {
                const std::string gate=std::getenv("RL_REPLAY_GATE");
                std::ofstream ready(gate+".ready."+std::getenv("RL_REPLAY_CLIENT")+"."+std::to_string(repetition)); ready<<"ready";ready.close();
                while(!std::ifstream(gate+".go."+std::to_string(repetition))) std::this_thread::sleep_for(std::chrono::milliseconds(1));
            }
            const auto started=std::chrono::steady_clock::now();
            if(!host) check(cudaEventRecord(begin.event));
            if(streamCount) for(const auto& grid:grids)
                check(cudaStreamWaitEvent(grid->stream->stream,begin.event,0));
            for(int step=0;step<updates;++step)
            {
                if(host) std::copy(voltage.begin()+std::size_t(step)*cells,voltage.begin()+std::size_t(step+1)*cells,hostStates.begin()+std::size_t(v)*cells);
                else for(const auto& grid:grids)
                {
                    auto& g=*grid;
                    if(cadence=="service" && streamCount) check(cudaMemcpyAsync(g.states.data+std::size_t(v)*g.cells,g.voltage.data()+std::size_t(step)*g.cells,g.cells*sizeof(double),cudaMemcpyHostToDevice,g.stream->stream));
                    else if(cadence=="service") check(cudaMemcpy(g.states.data+std::size_t(v)*g.cells,g.voltage.data()+std::size_t(step)*g.cells,g.cells*sizeof(double),cudaMemcpyHostToDevice));
                    else if(streamCount) check(cudaMemcpyAsync(g.states.data+std::size_t(v)*g.cells,g.forcing.data+std::size_t(step)*g.cells,g.cells*sizeof(double),cudaMemcpyDeviceToDevice,g.stream->stream));
                    else check(cudaMemcpyAsync(g.states.data+std::size_t(v)*g.cells,g.forcing.data+std::size_t(step)*g.cells,g.cells*sizeof(double),cudaMemcpyDeviceToDevice));
                }
                for(int sub=0;sub<substeps;++sub) evaluate(startModel+(step*substeps+sub)*dt,true);
                evaluate(startModel+(step+1)*substeps*dt,false);
                if(!host && cadence=="service" && streamCount)
                {
                    for(const auto& grid:grids) check(cudaMemcpyAsync(grid->hostCurrent.data(),grid->current.data,grid->cells*sizeof(double),cudaMemcpyDeviceToHost,grid->stream->stream));
                    for(const auto& grid:grids) check(cudaStreamSynchronize(grid->stream->stream));
                }
                else if(!host && cadence=="service") for(const auto& grid:grids) check(cudaMemcpy(grid->hostCurrent.data(),grid->current.data,grid->cells*sizeof(double),cudaMemcpyDeviceToHost));
                else if(!host && cadence=="completion" && streamCount) for(const auto& grid:grids) check(cudaStreamSynchronize(grid->stream->stream));
                else if(!host && cadence=="completion") check(cudaDeviceSynchronize());
            }
            if(streamCount)
            {
                for(int i=0;i<streamCount;++i) check(cudaEventRecord(streamEnds[i]->event,grids[i]->stream->stream));
                for(const auto& event:streamEnds) check(cudaEventSynchronize(event->event));
            }
            else if(!host) {check(cudaEventRecord(end.event));check(cudaEventSynchronize(end.event));}
            const auto stopped=std::chrono::steady_clock::now();
            const double wall=std::chrono::duration<double>(stopped-started).count();
            float milliseconds=0;
            if(streamCount) for(const auto& event:streamEnds)
            {
                float duration=0;check(cudaEventElapsedTime(&duration,begin.event,event->event));
                milliseconds=std::max(milliseconds,duration);
            }
            else if(!host) check(cudaEventElapsedTime(&milliseconds,begin.event,end.event));
            // Explicit repeat-reset and roundtrip controls, outside retained timing.
            const auto snapshot=snapshotOutput();
            if(firstOutput.empty()) firstOutput=snapshot;
            else for(std::size_t i=0;i<snapshot.size();++i)
                if(std::abs(snapshot[i]-firstOutput[i])>1e-12+1e-10*std::abs(firstOutput[i]))
                    throw std::runtime_error("repetition reset parity failed");
            if(!host) for(const auto& grid:grids) {const auto before=grid->states.download();grid->states.upload(before);
                if(before!=grid->states.download()) throw std::runtime_error("state roundtrip failed");}
            if(repetition>=0) std::cout<<modelName<<','<<mode<<','<<NUM_STATES<<','<<cells<<','<<updates<<','<<repetition<<','
                <<(host?wall:milliseconds/1000.0)<<','<<wall<<','<<(host?0:updates*gridCount*(mode=="fused"?substeps+1:2*substeps+2))<<','<<double(cells)*updates/wall<<','<<double(cells)*updates*substeps/wall<<','<<double(cells)*updates*5<<','<<double(cells)*updates<<','<<cadence<<','<<std::chrono::duration_cast<std::chrono::nanoseconds>(started.time_since_epoch()).count()<<','<<std::chrono::duration_cast<std::chrono::nanoseconds>(stopped.time_since_epoch()).count()<<','<<gridCount<<','<<(host || cadence=="service"?0:updates*gridCount)<<','<<(host || cadence!="service"?0:updates*gridCount)<<','<<(host || cadence!="service"?0:updates*gridCount)<<','<<streamCount<<'\n';
        }
        const auto output=snapshotOutput();
        std::ofstream file(argv[5],std::ios::binary);
        file.write(reinterpret_cast<const char*>(output.data()),output.size()*sizeof(double));
        if(!file) throw std::runtime_error("could not save benchmark states");
        return 0;
    }
    catch(const std::exception& error)
    { std::cerr<<error.what()<<'\n';return 1; }
}
