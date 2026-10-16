#include "BuenoOrovio_2008Batch.H"
#include "BuenoSwitchStudyKernels.H"
#include <cuda_runtime.h>
#include <cmath>
namespace
{
__device__ void advance(double* state,const double* rates,const double* support,
    double dt,bool euler)
{
    for(int k=0;k<4;++k)
    {
        if(k==u || euler) state[k]+=dt*rates[k];
        else
        {
            const int slot=2*(k-1);
            const double tau=support[slot],inf=support[slot+1];
            state[k]=tau>1e-300 && ::isfinite(tau) && ::isfinite(inf)
                ? inf+(state[k]-inf)*::exp(-dt/tau) : state[k]+dt*rates[k];
        }
    }
}
__global__ void cellsKernel(const double* constants,const double* initial,
    const BuenoStudyProtocol* protocols,int n,double* voltage,double* current,
    double* finalStates,int* failures)
{
    const int cell=blockIdx.x*blockDim.x+threadIdx.x;
    if(cell>=n) return;
    const auto p=protocols[cell];
    double state[4],rates[4],support[7];
    for(int k=0;k<4;++k) state[k]=initial[4*cell+k];
    const double* c=constants+cell*NUM_CONSTANTS;
    int failure=0;
    for(int step=0;step<=p.steps;++step)
    {
        Foam::BuenoOrovioComputeVariablesBatch(step*p.dt,c,1,0,1,state,rates,support,true,p.stimulus);
        for(int k=0;k<4;++k) if(!::isfinite(state[k]) || !::isfinite(rates[k])) failure=step+1;
        for(int k=0;k<7;++k) if(!::isfinite(support[k])) failure=step+1;
        if(failure) break;
        if(step%p.stride==0)
        {
            voltage[p.offset+step/p.stride]=state[u];
            current[p.offset+step/p.stride]=support[Foam::BO_BATCH_SUPPORT_Iion];
        }
        if(step<p.steps) advance(state,rates,support,p.dt,p.euler);
    }
    for(int k=0;k<4;++k) finalStates[4*cell+k]=state[k];
    failures[cell]=failure;
}
__device__ bool excited(const double* c,const double* initial,double amplitude,double dt)
{
    double state[4],rates[4],support[7];
    for(int k=0;k<4;++k) state[k]=initial[k];
    Foam::StimulusProtocolPOD stimulus{};
    stimulus.stimStart=20;stimulus.stimPeriodS1=1000;stimulus.nStim1=1;
    stimulus.stimDuration=2;stimulus.stimAmplitude=amplitude;
    bool response=false;
    const int steps=static_cast<int>(300/dt+0.5);
    for(int step=0;step<steps;++step)
    {
        const double t=step*dt;
        Foam::BuenoOrovioComputeVariablesBatch(t,c,1,0,1,state,rates,support,true,stimulus);
        advance(state,rates,support,dt,false);
        // Require a sustained post-pulse response, not only forced depolarization.
        if(t>27 && state[u]>0.8) response=true;
        if(!::isfinite(state[u])) return false;
    }
    return response;
}
__global__ void thresholdsKernel(const double* c,const double* initial,int n,
    double dt,double* brackets,int* failures)
{
    const int cell=blockIdx.x*blockDim.x+threadIdx.x;
    if(cell>=n) return;
    const double* cc=c+cell*NUM_CONSTANTS;
    const double* ss=initial+4*cell;
    double low=0,high=0.5;
    if(excited(cc,ss,low,dt) || !excited(cc,ss,high,dt)) { failures[cell]=1;return; }
    for(int iteration=0;iteration<22;++iteration)
    {
        const double middle=0.5*(low+high);
        if(excited(cc,ss,middle,dt)) high=middle; else low=middle;
    }
    brackets[2*cell]=low;brackets[2*cell+1]=high;failures[cell]=0;
}
}
void launchBuenoStudyCells(const double* c,const double* s,const BuenoStudyProtocol* p,
    int n,double* v,double* current,double* finalStates,int* failures)
{
    cellsKernel<<<(n+63)/64,64>>>(c,s,p,n,v,current,finalStates,failures);
}
void launchBuenoStudyThresholds(const double* c,const double* s,int n,double dt,
    double* brackets,int* failures)
{
    thresholdsKernel<<<(n+63)/64,64>>>(c,s,n,dt,brackets,failures);
}
