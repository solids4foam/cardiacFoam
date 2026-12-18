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
    Validate Gaur batched CPU/CUDA RHS and Euler against the scalar evaluator.
\*---------------------------------------------------------------------------*/

#include "Gaur_2021Batch.H"
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>
namespace Foam
{
void launchGaurBatchKernel(double,const double*, const double*, bool,int,const double*,double*,double*,int,bool,StimulusProtocolPOD);
void launchGaurEulerStepKernel(double*,const double*,double,int,int,bool,int);
void launchGaurScaleIonKernel(const double*,double*,double,int,int);
}
namespace
{
void check(cudaError_t status)
{
    if(status!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}
struct Buffer
{
    double* data=nullptr;
    std::size_t size;
    explicit Buffer(std::size_t n):size(n)
    {check(cudaMalloc(reinterpret_cast<void**>(&data),n*sizeof(double)));check(cudaMemset(data,0,n*sizeof(double)));}
    ~Buffer(){cudaFree(data);}
    Buffer(const Buffer&)=delete;
    Buffer& operator=(const Buffer&)=delete;
    void upload(const std::vector<double>& values)
    {check(cudaMemcpy(data,values.data(),size*sizeof(double),cudaMemcpyHostToDevice));}
    std::vector<double> download()const
    {std::vector<double> a(size);check(cudaMemcpy(a.data(),data,size*sizeof(double),cudaMemcpyDeviceToHost));return a;}
};
double compare(double reference,double candidate)
{
    const double error=std::abs(reference-candidate);
    if(!std::isfinite(reference)||!std::isfinite(candidate)||error>1e-12+1e-10*std::abs(reference))
        throw std::runtime_error("Gaur scalar/batched parity failed");
    return error;
}
std::array<double,Foam::NUM_GAUR_BATCH_SUPPORT> scalarSupport(const std::vector<double>& a,const std::vector<double>& c)
{
    // Same slot order as GAUR_BATCH_SUPPORT_INDEX; independently read scalar algebraics.
    return {{a[AV_tau_m],a[AV_m_inf],a[AV_tau_h],a[AV_h_inf],a[AV_tau_j],a[AV_j_inf],
        a[AV_tau_ml],a[AV_ml_inf],c[AC_tau_hl],a[AV_hl_inf],a[AV_tau_d],a[AV_d_inf],
        a[AV_tau_fca],a[AV_fca_inf],a[AV_tau_ff],a[AV_ff_inf],a[AV_tau_fs],a[AV_fs_inf],
        a[AV_tau_xr],a[AV_xr_inf],a[AV_tau_xs1],a[AV_xs1_inf],a[AV_tau_xs2],a[AV_xs2_inf],
        1.0/(a[AV_alpha_aa]+a[AV_beta_aa]),a[AV_alpha_aa]/(a[AV_alpha_aa]+a[AV_beta_aa]),
        a[AV_tau_Jrel1],a[AV_Jrel1_inf],a[AV_tau_Jrel2],a[AV_Jrel2_inf],a[::Iion_cm]}};
}
}
int main()
{
    try
    {
        constexpr int cells=257,steps=100;
        constexpr double dt=0.0004;
        const std::array<double,9> voltages{{-90,-80,-47.13,-40.001,-40,-39.999,0,20,40}};
        for(bool solveVm:{false,true})
        {
            std::vector<double> c(NUM_CONSTANTS),initial(NUM_STATES),unused(NUM_STATES);
            GaurinitConsts(c.data(),unused.data(),initial.data(),0,Foam::dictionary::null);
            std::vector<double> scalarStates(cells*NUM_STATES),soa(cells*NUM_STATES),scalarRates(NUM_STATES),algebraics(NUM_ALGEBRAIC);
            for(int cell=0;cell<cells;++cell)
            {
                for(int state=0;state<NUM_STATES;++state) scalarStates[cell*NUM_STATES+state]=initial[state];
                scalarStates[cell*NUM_STATES+cell_v]=voltages[cell%voltages.size()];
                if(cell%3==0)
                {
                    scalarStates[cell*NUM_STATES+CICR_A]=46;
                    scalarStates[cell*NUM_STATES+CICR_tjsrol]=cell%2 ? 4.999 : 5.001;
                    scalarStates[cell*NUM_STATES+cajsr]=1.01*c[AC_SOICR];
                }
            }
            for(int cell=0;cell<cells;++cell)
                for(int state=0;state<NUM_STATES;++state) soa[state*cells+cell]=scalarStates[cell*NUM_STATES+state];
            Buffer constants(NUM_CONSTANTS),states(soa.size()),rates(soa.size()),nullRates(soa.size());
            Buffer support(cells*Foam::NUM_GAUR_BATCH_SUPPORT),current(cells);
            constants.upload(c);states.upload(soa);
            Foam::StimulusProtocolPOD pod{};pod.stimPeriodS1=1;pod.nStim1=1;pod.stimDuration=.02;pod.stimAmplitude=1;
            Foam::StimulusProtocol stimulus;stimulus.stimPeriodS1=1;stimulus.nStim1=1;stimulus.stimDuration=.02;stimulus.stimAmplitude=1;
            std::vector<double> cpuRates(soa.size()),cpuSupport(cells*Foam::NUM_GAUR_BATCH_SUPPORT);
            double maxStates=0,maxRates=0,maxSupport=0,maxCurrent=0;
            for(int step=0;step<steps;++step)
            {
                for(int cell=0;cell<cells;++cell)
                    for(int state=0;state<NUM_STATES;++state) soa[state*cells+cell]=scalarStates[cell*NUM_STATES+state];
                Foam::GaurComputeVariablesBatch(step*dt,c.data(),cells,0,cells,soa.data(),cpuRates.data(),cpuSupport.data(),solveVm,pod);
                Foam::launchGaurBatchKernel(step*dt,constants.data,nullptr,false,cells,states.data,rates.data,support.data,0,solveVm,pod);
                Foam::launchGaurBatchKernel(step*dt,constants.data,nullptr,false,cells,states.data,nullRates.data,nullptr,0,solveVm,pod);
                Foam::launchGaurScaleIonKernel(support.data,current.data,1,cells,Foam::GAUR_BATCH_SUPPORT_Iion_cm);
                const auto gr=rates.download(),nr=nullRates.download(),gs=support.download(),gi=current.download();
                for(int cell=0;cell<cells;++cell)
                {
                    scalarRates[cell_v]=0; // Scalar evaluator leaves this slot untouched with prescribed voltage.
                    GaurcomputeVariables(step*dt,c.data(),scalarRates.data(),scalarStates.data()+cell*NUM_STATES,algebraics.data(),solveVm,stimulus);
                    const auto expected=scalarSupport(algebraics,c);
                    for(int state=0;state<NUM_STATES;++state)
                    {
                        const int i=state*cells+cell;
                        maxRates=std::max({maxRates,compare(scalarRates[state],gr[i]),compare(scalarRates[state],cpuRates[i])});
                        compare(gr[i],nr[i]);
                        if(solveVm||state!=cell_v) scalarStates[cell*NUM_STATES+state]+=dt*scalarRates[state];
                    }
                    for(int slot=0;slot<Foam::NUM_GAUR_BATCH_SUPPORT;++slot)
                    {
                        const int i=slot*cells+cell;
                        maxSupport=std::max({maxSupport,compare(expected[slot],gs[i]),compare(expected[slot],cpuSupport[i])});
                    }
                    maxCurrent=std::max(maxCurrent,compare(algebraics[::Iion_cm],gi[cell]));
                }
                Foam::launchGaurEulerStepKernel(states.data,rates.data,dt,cells,NUM_STATES,solveVm,cell_v);
                const auto advanced=states.download();
                for(int cell=0;cell<cells;++cell)
                    for(int state=0;state<NUM_STATES;++state)
                        maxStates=std::max(maxStates,compare(scalarStates[cell*NUM_STATES+state],advanced[state*cells+cell]));
                if(step==50) states.upload(advanced); // State roundtrip without changing the reference.
            }
            std::cout<<"GAUR_EULER_RHS_CASE_PASS solveVm="<<solveVm<<" states="<<maxStates<<" rates="<<maxRates<<" support="<<maxSupport<<" current="<<maxCurrent<<'\n';
        }
        std::cout<<"GAUR_EULER_RHS_PARITY_PASS\n";
        return 0;
    }
    catch(const std::exception& error){std::cerr<<error.what()<<'\n';return 1;}
}
