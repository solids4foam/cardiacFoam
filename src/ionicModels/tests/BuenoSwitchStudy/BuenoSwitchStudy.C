#include "BuenoOrovio_2008.H"
#include "BuenoOrovio_2008Batch.H"
#include "BuenoSwitchStudyKernels.H"
#include "BuenoSwitchReference.H"
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
namespace Foam
{
void launchBuenoBatchKernel(double,const double*,const double*,bool,int,const double*,double*,double*,int,bool,StimulusProtocolPOD);
void launchBuenoFixedVoltageBatchKernel(double,const double*,const double*,bool,int,const double*,double*,double*,int,bool,StimulusProtocolPOD);
void launchBuenoEulerStepKernel(double*,const double*,double,int,int,bool,int);
void launchBuenoRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace
{
void check(cudaError_t e) { if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e)); }
template<class T> struct Device
{
    T* data=nullptr;
    const std::size_t size;
    explicit Device(std::size_t n):size(n)
    { check(cudaMalloc(reinterpret_cast<void**>(&data),n*sizeof(T)));check(cudaMemset(data,0,n*sizeof(T))); }
    ~Device(){cudaFree(data);}
    Device(const Device&)=delete;
    void upload(const std::vector<T>& x)
    { if(x.size()!=size) throw std::runtime_error("upload shape");check(cudaMemcpy(data,x.data(),size*sizeof(T),cudaMemcpyHostToDevice)); }
    std::vector<T> download() const
    { std::vector<T> x(size);check(cudaMemcpy(x.data(),data,size*sizeof(T),cudaMemcpyDeviceToHost));return x; }
};
double near(double a,double b,const std::string& stage)
{
    const double error=std::abs(a-b);
    if(!std::isfinite(a)||!std::isfinite(b)||error>1e-12*(1+std::abs(b)))
        throw std::runtime_error(stage+" actual="+std::to_string(a)+" reference="+std::to_string(b));
    return error;
}
void compare(const std::vector<double>& x,const std::vector<double>& y,const char* stage)
{
    if(x.size()!=y.size()) throw std::runtime_error("comparison shape");
    for(std::size_t i=0;i<x.size();++i) near(x[i],y[i],std::string(stage)+" index="+std::to_string(i));
}
void init(int tissue,double* c,double* state)
{
    double rates[4]={};
    BuenoOrovioinitConsts(c,rates,state,std::min(tissue,2)+1,Foam::dictionary::null);
    if(tissue==3)
    {
        double other[NUM_CONSTANTS],os[4];
        BuenoOrovioinitConsts(other,rates,os,1,Foam::dictionary::null);
        for(int k=0;k<NUM_CONSTANTS;++k)c[k]=0.5*c[k]+0.5*other[k];
    }
}
void advanceHost(std::vector<double>& state,const std::vector<double>& rates,
    const std::vector<double>& support,double dt,int n,bool solve,bool euler)
{
    for(int k=0;k<4;++k)for(int cell=0;cell<n;++cell)
    {
        const int i=k*n+cell;
        if(k==u&&!solve) continue;
        if(k==u||euler)state[i]+=dt*rates[i];
        else
        {
            const int slot=2*(k-1);const double tau=support[slot*n+cell],inf=support[(slot+1)*n+cell];
            state[i]=tau>1e-300&&std::isfinite(tau)&&std::isfinite(inf)
                ?inf+(state[i]-inf)*std::exp(-dt/tau):state[i]+dt*rates[i];
        }
    }
}
void launchAdvance(double* state,const double* rates,const double* support,double dt,int n,bool solve,bool euler)
{
    if(euler)Foam::launchBuenoEulerStepKernel(state,rates,dt,n,4,solve,u);
    else Foam::launchBuenoRushLarsenStepKernel(state,rates,support,dt,n,4,solve,u);
}
void parity()
{
    near(bo_smoothHeaviside(0),STUDY_SHARP?0:0.5,"compiled formulation");
    int cases=0;double maximum=0;
    for(int n:{1,257})for(bool solve:{false,true})for(bool euler:{false,true})
    for(double dt:{0.0004,0.00625})for(int fixture=0;fixture<5;++fixture)
    {
        std::vector<double> c(NUM_CONSTANTS),cc(n*NUM_CONSTANTS),states(4*n),initial(4);
        init(0,c.data(),initial.data());
        for(int cell=0;cell<n;++cell)
        {
            double* local=cc.data()+cell*NUM_CONSTANTS;
            init(fixture==4?cell%4:fixture,local,initial.data());
            std::vector<double> grid={0.0,-0.0,-1e-14,1e-14,0.5,1.0};
            for(int key:{thetaV,thetaW,thetaVMinus,thetaO})
            {
                const double t=local[key];
                for(double value:{std::nextafter(t,-10.0),t,std::nextafter(t,10.0),t-1e-4,t+1e-4,t-1e-8,t+1e-8})grid.push_back(value);
            }
            initial[u]=grid[cell%grid.size()];initial[v]=0.83;initial[w]=0.55;initial[s]=0.12;
            for(int k=0;k<4;++k)states[k*n+cell]=initial[k];
        }
        Device<double> dc(c.size()),dcc(cc.size()),ds(states.size()),dr(states.size()),da(7*n),dn(states.size());
        dc.upload(c);dcc.upload(cc);ds.upload(states);
        da.upload(std::vector<double>(7*n,std::numeric_limits<double>::quiet_NaN()));
        Foam::StimulusProtocol stimulus;stimulus.stimStart=0.001;stimulus.stimPeriodS1=1;
        stimulus.nStim1=1;stimulus.stimDuration=0.01;stimulus.stimAmplitude=0.2;
        const auto pod=Foam::stimulusIO::toPOD(stimulus);
        for(int step=0;step<8;++step)
        {
            const double t=step*dt;
            const auto rhs=(!solve&&!euler&&step>0)?Foam::launchBuenoFixedVoltageBatchKernel:Foam::launchBuenoBatchKernel;
            rhs(t,dc.data,dcc.data,true,n,ds.data,dr.data,da.data,0,solve,pod);
            std::vector<double> hr(4*n),hs(7*n);
            for(int cell=0;cell<n;++cell)
            {
                double* local=cc.data()+cell*NUM_CONSTANTS;
                Foam::BuenoOrovioComputeVariablesBatch(t,local,n,cell,cell+1,states.data(),hr.data(),hs.data(),solve,pod);
                double ss[4],rr[4]={},a[NUM_ALGEBRAIC]={};
                for(int k=0;k<4;++k)ss[k]=states[k*n+cell];
                buenoStudyReference(t,local,rr,ss,a,0,solve,stimulus);
                for(int k=0;k<4;++k)maximum=std::max(maximum,near(hr[k*n+cell],rr[k],"scalar rate"));
                near(hs[Foam::BO_BATCH_SUPPORT_Iion*n+cell],a[Jion],"scalar current");
#if STUDY_SHARP
                double originalRates[4]={},originalA[NUM_ALGEBRAIC]={};
                BuenoOroviocomputeVariables(t,local,originalRates,ss,originalA,0,solve,stimulus);
                for(int k=0;k<4;++k)near(rr[k],originalRates[k],"original sharp scalar");
#endif
            }
            compare(dr.download(),hr,"host/CUDA rates");compare(da.download(),hs,"host/CUDA support");
            if(step==0)
            {
                Foam::launchBuenoBatchKernel(t,dc.data,dcc.data,true,n,ds.data,dn.data,nullptr,0,solve,pod);
                compare(dn.download(),hr,"CUDA null support");
            }
            launchAdvance(ds.data,dr.data,da.data,dt,n,solve,euler);
            advanceHost(states,hr,hs,dt,n,solve,euler);
            compare(ds.download(),states,"host/CUDA states");
        }
        ++cases;
    }
    std::cout<<"BUENO_FORMULATION_PARITY_PASS sharp="<<STUDY_SHARP<<" cases="<<cases<<" maxScalarRate="<<maximum<<std::endl;
}
void bridge()
{
    constexpr int n=4,steps=6400,stride=8;
    constexpr double dt=0.00625;
    std::vector<double> cc(n*NUM_CONSTANTS),aos(4*n),soa(4*n);
    std::vector<BuenoStudyProtocol> protocols(n);
    for(int cell=0;cell<n;++cell)
    {
        init(cell,cc.data()+cell*NUM_CONSTANTS,aos.data()+4*cell);
        for(int k=0;k<4;++k)soa[k*n+cell]=aos[4*cell+k];
        auto& p=protocols[cell];p.dt=dt;p.steps=steps;p.stride=stride;p.offset=cell*(steps/stride+1);
        p.stimulus.stimStart=20;p.stimulus.stimPeriodS1=1000;p.stimulus.nStim1=1;
        p.stimulus.stimDuration=2;p.stimulus.stimAmplitude=0.5;
    }
    Device<double> dc(cc.size()),ds(soa.size()),dr(soa.size()),da(7*n),di(aos.size()),dv(n*(steps/stride+1)),current(dv.size),finals(aos.size());
    Device<BuenoStudyProtocol> dp(n);Device<int> errors(n);
    dc.upload(cc);ds.upload(soa);di.upload(aos);dp.upload(protocols);
    launchBuenoStudyCells(dc.data,di.data,dp.data,n,dv.data,current.data,finals.data,errors.data);
    check(cudaGetLastError());check(cudaDeviceSynchronize());
    for(int e:errors.download())if(e)throw std::runtime_error("bridge persistent failure");
    for(int step=0;step<steps;++step)
    {
        Foam::launchBuenoBatchKernel(step*dt,dc.data,dc.data,true,n,ds.data,dr.data,da.data,0,true,protocols[0].stimulus);
        Foam::launchBuenoRushLarsenStepKernel(ds.data,dr.data,da.data,dt,n,4,true,u);
    }
    auto actual=ds.download(),expected=finals.download();
    for(int cell=0;cell<n;++cell)for(int k=0;k<4;++k)near(actual[k*n+cell],expected[4*cell+k],"persistent/production bridge");
    std::cout<<"BUENO_PERSISTENT_PRODUCTION_BRIDGE_PASS sharp="<<STUDY_SHARP<<" steps="<<steps<<std::endl;
}
template<class T> void binary(const std::filesystem::path& path,const std::vector<T>& data)
{
    std::ofstream stream(path,std::ios::binary);stream.write(reinterpret_cast<const char*>(data.data()),data.size()*sizeof(T));
    if(!stream)throw std::runtime_error("binary output failure");
}
void cells(const std::filesystem::path& output,double cellDt=0.00625)
{
    std::filesystem::create_directories(output);
    std::vector<BuenoStudyProtocol> protocols;
    std::vector<double> cc,initial;
    std::uint64_t samples=0;
    std::ofstream meta(output/"protocols.json");meta<<"[\n";
    const auto add=[&](int tissue,const char* kind,double period,int beats,double s2,bool euler)
    {
        double c[NUM_CONSTANTS],state[4];init(tissue,c,state);
        cc.insert(cc.end(),c,c+NUM_CONSTANTS);initial.insert(initial.end(),state,state+4);
        BuenoStudyProtocol p{};p.dt=cellDt;p.stride=static_cast<int>(std::llround(0.05/cellDt));p.euler=euler;p.offset=samples;
        p.stimulus.stimStart=20;p.stimulus.stimPeriodS1=period;p.stimulus.nStim1=beats;
        p.stimulus.stimDuration=2;p.stimulus.stimAmplitude=0.5;
        p.stimulus.stimPeriodS2=s2;p.stimulus.nStim2=s2>0?1:0;
        const double end=s2>0?20+(beats-1)*period+s2+600:20+beats*period;
        p.steps=static_cast<int>(std::llround(end/p.dt));samples+=p.steps/p.stride+1;
        if(!protocols.empty())meta<<",\n";
        meta<<"{\"id\":"<<protocols.size()<<",\"tissue\":"<<tissue<<",\"kind\":\""<<kind
            <<"\",\"period_ms\":"<<period<<",\"beats\":"<<beats<<",\"s2_ms\":"<<s2
            <<",\"euler\":"<<euler<<",\"dt_ms\":"<<p.dt<<",\"stride\":"<<p.stride
            <<",\"offset\":"<<p.offset<<",\"samples\":"<<p.steps/p.stride+1<<"}";
        protocols.push_back(p);
    };
    for(int tissue=0;tissue<4;++tissue)
    {
        for(double period:{1000,500,300,200})add(tissue,"paced",period,8,0,false);
        for(double coupling:{200,225,250,275,300,350,400,500})add(tissue,"s1s2",500,6,coupling,false);
        add(tissue,"euler-sentinel",500,8,0,true);
    }
    meta<<"\n]\n";meta.close();
    Device<double> dc(cc.size()),ds(initial.size()),dv(samples),di(samples),df(initial.size());
    Device<BuenoStudyProtocol> dp(protocols.size());Device<int> errors(protocols.size());
    dc.upload(cc);ds.upload(initial);dp.upload(protocols);
    launchBuenoStudyCells(dc.data,ds.data,dp.data,protocols.size(),dv.data,di.data,df.data,errors.data);
    check(cudaGetLastError());check(cudaDeviceSynchronize());
    for(int e:errors.download())if(e)throw std::runtime_error("nonfinite paced cell");
    binary(output/"voltage.bin",dv.download());binary(output/"current.bin",di.download());binary(output/"final-states.bin",df.download());
    std::vector<double> tc,ts;
    for(int tissue=0;tissue<4;++tissue)
    {double c[NUM_CONSTANTS],state[4];init(tissue,c,state);tc.insert(tc.end(),c,c+NUM_CONSTANTS);ts.insert(ts.end(),state,state+4);}
    Device<double> dtc(tc.size()),dts(ts.size()),brackets(8);Device<int> te(4);
    dtc.upload(tc);dts.upload(ts);
    launchBuenoStudyThresholds(dtc.data,dts.data,4,cellDt,brackets.data,te.data);
    check(cudaGetLastError());check(cudaDeviceSynchronize());
    for(int e:te.download())if(e)throw std::runtime_error("threshold bracket invalid");
    binary(output/"threshold-brackets.bin",brackets.download());
    std::cout<<"BUENO_CELL_PROTOCOLS_PASS sharp="<<STUDY_SHARP<<" protocols="<<protocols.size()<<" samples="<<samples<<std::endl;
}
}
int main(int argc,char** argv)
{
    try
    {
        parity();
        bridge();
        if(argc==3&&std::string(argv[1])=="--cells")cells(argv[2]);
        if(argc==3&&std::string(argv[1])=="--cells-fine")cells(argv[2],0.003125);
        return 0;
    }
    catch(const std::exception& error){std::cerr<<"BUENO_SWITCH_STUDY_FAIL "<<error.what()<<std::endl;return 1;}
}
