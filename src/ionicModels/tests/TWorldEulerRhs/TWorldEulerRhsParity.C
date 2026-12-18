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
    Compare compact/fused TWorld Euler against scalar and full-support evaluation.
\*---------------------------------------------------------------------------*/

#include "TWorld_2025Batch.H"
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace Foam
{
void launchTWorldBatchKernel(double, const double*, const double*, bool, int,
    double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchTWorldEulerRhsKernel(double, const double*, const double*, bool, int,
    double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchTWorldFusedEulerKernel(double, double, const double*, const double*, bool, int,
    double*, double*, double*, double*, bool, bool, StimulusProtocolPOD);
void launchTWorldEulerStepKernel(double*, const double*, double, int, int, bool, int);
void launchTWorldRushLarsenStepKernel(double*, const double*, const double*, double, int, int, bool, int);
void launchTWorldFusedRushLarsenKernel(double, double, const double*, const double*, bool, int,
    double*, double*, double*, bool, StimulusProtocolPOD);
void launchTWorldFixedVoltageBatchKernel(double, const double*, const double*, bool, int,
    double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchTWorldFixedVoltageRushLarsenKernel(double, double, const double*, const double*, bool, int,
    double*, double*, double*, bool, StimulusProtocolPOD);
void launchTWorldFixedVoltageCurrentKernel(double, double, const double*, const double*, bool, int,
    double*, double*, double*, double*, bool, bool, StimulusProtocolPOD);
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
            throw std::runtime_error("TWorld Euler RHS parity failed");
        maximum = std::max(maximum, error);
    }
    return maximum;
}
}

int main()
{
    try
    {
        constexpr int cells = 257; // Partial final CUDA block.
        constexpr double dt = 0.0004;
        for (bool variedStates : {false, true})
        for (bool heterogeneous : {false, true})
        for (bool solveVm : {false, true})
        {
            std::vector<double> constants(NUM_CONSTANTS), initial(NUM_STATES);
            std::vector<double> unusedRates(NUM_STATES);
            TWorldinitConsts(constants.data(), unusedRates.data(), initial.data(),
                            0, 0, Foam::dictionary::null);
            std::vector<double> states(cells*NUM_STATES), cellConstants(cells*NUM_CONSTANTS);
            for (int cell = 0; cell < cells; ++cell)
            {
                std::vector<double> localConstants(NUM_CONSTANTS), localStates(NUM_STATES);
                TWorldinitConsts(localConstants.data(), unusedRates.data(), localStates.data(),
                    heterogeneous ? cell%3 : 0, heterogeneous ? cell%3 : 0,
                    Foam::dictionary::null);
                for (int state = 0; state < NUM_STATES; ++state)
                    states[state*cells+cell] = localStates[state];
                states[v*cells+cell] += 0.01*cell;
                if (variedStates)
                {
                    // Exercise activated sodium gates and the fixed calcium/sodium powers.
                    constexpr double voltages[] = {-90, -80, -40.001, -39.999, -10, 0, 10, 40};
                    states[v*cells+cell] = voltages[cell%8];
                    states[m*cells+cell] = 0.05 + 0.9*(cell%11)/10.0;
                    states[m_P*cells+cell] = 0.05 + 0.9*(cell%13)/12.0;
                    states[caj*cells+cell] = 0.00005 + 0.0001*(cell%11);
                    states[casl*cells+cell] = 0.00005 + 0.0001*(cell%13);
                    states[naj*cells+cell] = 5.0 + cell%11;
                    states[nasl*cells+cell] = 5.0 + cell%13;
                }
                std::copy(localConstants.begin(), localConstants.end(),
                          cellConstants.begin()+cell*NUM_CONSTANTS);
            }
            Buffer c(NUM_CONSTANTS), cc(cellConstants.size());
            Buffer sa(states.size()), sb(states.size()), ra(states.size()), rb(states.size());
            Buffer aa(cells*Foam::NUM_TWORLD_BATCH_SUPPORT), ab(cells*Foam::NUM_TWORLD_BATCH_SUPPORT);
            Buffer sc(states.size()), rc(states.size());
            Buffer ac(cells*Foam::NUM_TWORLD_BATCH_SUPPORT), ion(cells);
            sc.upload(states);
            c.upload(constants); cc.upload(cellConstants); sa.upload(states); sb.upload(states);
            Foam::StimulusProtocolPOD stimulus{};
            stimulus.stimPeriodS1=1; stimulus.nStim1=1;
            stimulus.stimDuration=0.02; stimulus.stimAmplitude=1;
            Foam::StimulusProtocol scalarStimulus;
            scalarStimulus.stimPeriodS1=1; scalarStimulus.nStim1=1;
            scalarStimulus.stimDuration=0.02; scalarStimulus.stimAmplitude=1;
            std::vector<double> hostStates(states.size()), hostRates(NUM_STATES), algebraics(NUM_ALGEBRAIC);
            for(int cell=0;cell<cells;++cell)
            for(int state=0;state<NUM_STATES;++state)
                hostStates[cell*NUM_STATES+state]=states[state*cells+cell];
            double maxState=0, maxRate=0, maxCurrent=0, maxScalarState=0;
            for (int step=0; step<100; ++step)
            {
                Foam::launchTWorldBatchKernel(step*dt,c.data,cc.data,heterogeneous,
                    cells,sa.data,ra.data,aa.data,0,solveVm,stimulus);
                Foam::launchTWorldEulerRhsKernel(step*dt,c.data,cc.data,heterogeneous,
                    cells,sb.data,rb.data,ab.data,0,solveVm,stimulus);
                Foam::launchTWorldFusedEulerKernel(step*dt,dt,c.data,cc.data,heterogeneous,
                    cells,sc.data,rc.data,ac.data,ion.data,true,solveVm,stimulus);
                compare(ra,rc); compare(ab,ac);
                maxRate=std::max(maxRate,compare(ra,rb));
                auto supportA=aa.download(), supportB=ab.download();
                for(int cell=0;cell<cells;++cell)
                {
                    const auto i=Foam::TWORLD_BATCH_SUPPORT_Iion_cm*cells+cell;
                    const double error=std::abs(supportA[i]-supportB[i]);
                    if(!std::isfinite(supportB[i]) || error>1e-12+1e-12*std::abs(supportA[i]))
                        throw std::runtime_error("Euler current parity failed");
                    maxCurrent=std::max(maxCurrent,error);
                }
                const auto gpuRates=rb.download();
                for(int cell=0;cell<cells;++cell)
                {
                    TWorldcomputeVariables(step*dt,cellConstants.data()+cell*NUM_CONSTANTS,
                        hostRates.data(),hostStates.data()+cell*NUM_STATES,algebraics.data(),
                        solveVm,scalarStimulus);
                    for(int state=0;state<NUM_STATES;++state)
                    {
                        const double error=std::abs(hostRates[state]-gpuRates[state*cells+cell]);
                        if(!std::isfinite(hostRates[state]) || error>1e-12+1e-10*std::abs(hostRates[state]))
                            throw std::runtime_error("scalar/GPU rate parity failed");
                        if(solveVm || state!=v) hostStates[cell*NUM_STATES+state]+=dt*hostRates[state];
                    }
                    const double current=algebraics[::Iion_cm];
                    const double error=std::abs(current-supportB[Foam::TWORLD_BATCH_SUPPORT_Iion_cm*cells+cell]);
                    if(!std::isfinite(current) || error>1e-12+1e-10*std::abs(current))
                        throw std::runtime_error("scalar/GPU current parity failed");
                }
                // Omitted gate support must remain untouched at intermediate stages.
                for(int slot=0;slot<Foam::NUM_TWORLD_BATCH_SUPPORT;++slot)
                if(slot!=Foam::TWORLD_BATCH_SUPPORT_Iion_cm)
                for(int cell=0;cell<cells;++cell)
                    if(supportB[slot*cells+cell]!=0)
                        throw std::runtime_error("Euler RHS wrote unused gate support");
                Foam::launchTWorldEulerStepKernel(sa.data,ra.data,dt,cells,NUM_STATES,solveVm,v);
                Foam::launchTWorldEulerStepKernel(sb.data,rb.data,dt,cells,NUM_STATES,solveVm,v);
                maxState=std::max(maxState,compare(sa,sc));
                maxState=std::max(maxState,compare(sa,sb));
                const auto gpuStates=sb.download();
                for(int cell=0;cell<cells;++cell)
                for(int state=0;state<NUM_STATES;++state)
                {
                    const double expected=hostStates[cell*NUM_STATES+state];
                    const double error=std::abs(expected-gpuStates[state*cells+cell]);
                    if(error>1e-12+1e-10*std::abs(expected))
                        throw std::runtime_error("scalar/GPU state parity failed");
                    maxScalarState=std::max(maxScalarState,error);
                }
                if(step==49) { sa.upload(sa.download()); sb.upload(sb.download()); sc.upload(sc.download()); }
            }
            // Final RHS retains all support for output and other consumers.
            Foam::launchTWorldBatchKernel(100*dt,c.data,cc.data,heterogeneous,
                cells,sa.data,ra.data,aa.data,0,solveVm,stimulus);
            Foam::launchTWorldBatchKernel(100*dt,c.data,cc.data,heterogeneous,
                cells,sb.data,rb.data,ab.data,0,solveVm,stimulus);
            Foam::launchTWorldFusedEulerKernel(100*dt,0,c.data,cc.data,heterogeneous,
                cells,sc.data,rc.data,ac.data,ion.data,false,solveVm,stimulus);
            compare(ra,rc); compare(aa,ac); compare(sa,sc);
            const auto finalSupport=aa.download(), finalIon=ion.download();
            for(int cell=0;cell<cells;++cell)
                if(finalIon[cell]!=finalSupport[Foam::TWORLD_BATCH_SUPPORT_Iion_cm*cells+cell])
                    throw std::runtime_error("fused final current parity failed");
            compare(ra,rb); compare(aa,ab);
            // A full first RHS refreshes voltage support each outer update.
            // Subsequent fixed-V calls must still refresh every state-dependent
            // rate and support value. Check both production execution paths.
            if (!solveVm)
            for (bool fused : {false, true})
            {
                sa.upload(states); sb.upload(states); sc.upload(states);
                for (int outer=0; outer<12; ++outer)
                {
                    if (outer == 6)
                    {
                        // A new outer voltage invalidates the prior support.
                        auto a=sa.download(), b=sb.download(), f=sc.download();
                        for (int cell=0; cell<cells; ++cell)
                            a[v*cells+cell]=b[v*cells+cell]=f[v*cells+cell]=states[v*cells+cell]+3.0;
                        sa.upload(a); sb.upload(b); sc.upload(f);
                    }
                    if (outer == 8)
                    {
                        // Constant changes are also refreshed by the first RHS.
                        constants[AC_GNa] *= 1.01;
                        for (int cell=0; cell<cells; ++cell)
                            cellConstants[cell*NUM_CONSTANTS+AC_GNa] *= 1.01;
                        c.upload(constants); cc.upload(cellConstants);
                    }
                    for (int sub=0; sub<4; ++sub)
                    {
                        const double time=(4*outer+sub)*0.00625;
                        Foam::launchTWorldBatchKernel(time,c.data,cc.data,heterogeneous,
                            cells,sa.data,ra.data,aa.data,0,false,stimulus);
                        if (fused)
                        {
                            const auto launch=sub ? Foam::launchTWorldFixedVoltageRushLarsenKernel
                                : Foam::launchTWorldFusedRushLarsenKernel;
                            launch(time,0.00625,c.data,cc.data,heterogeneous,cells,
                                sc.data,rc.data,ac.data,false,stimulus);
                            compare(ra,rc); compare(aa,ac);
                        }
                        else
                        {
                            const auto launch=sub ? Foam::launchTWorldFixedVoltageBatchKernel
                                : Foam::launchTWorldBatchKernel;
                            launch(time,c.data,cc.data,heterogeneous,cells,sb.data,rb.data,ab.data,0,false,stimulus);
                            compare(ra,rb); compare(aa,ab);
                            Foam::launchTWorldRushLarsenStepKernel(sb.data,rb.data,ab.data,
                                0.00625,cells,NUM_STATES,false,v);
                        }
                        Foam::launchTWorldRushLarsenStepKernel(sa.data,ra.data,aa.data,
                            0.00625,cells,NUM_STATES,false,v);
                        compare(sa,fused ? sc : sb);
                    }
                    Foam::launchTWorldBatchKernel((outer+1)*0.025,c.data,cc.data,heterogeneous,
                        cells,sa.data,ra.data,aa.data,0,false,stimulus);
                    if (fused)
                        Foam::launchTWorldFixedVoltageCurrentKernel((outer+1)*0.025,0,c.data,cc.data,
                            heterogeneous,cells,sc.data,rc.data,ac.data,ion.data,false,false,stimulus);
                    else
                        Foam::launchTWorldFixedVoltageBatchKernel((outer+1)*0.025,c.data,cc.data,
                            heterogeneous,cells,sb.data,rb.data,ab.data,0,false,stimulus);
                    compare(ra,fused ? rc : rb); compare(aa,fused ? ac : ab);
                    if (fused)
                    {
                        const auto support=aa.download(), current=ion.download();
                        for (int cell=0; cell<cells; ++cell)
                            if (current[cell] != support[Foam::TWORLD_BATCH_SUPPORT_Iion_cm*cells+cell])
                                throw std::runtime_error("fixed-voltage final current mismatch");
                    }
                }
            }
            // Compare actual separate/fused execution, including activated states,
            // partial blocks, heterogeneous constants and the selected ionic step.
            for (double rlDt : {0.0004, 0.00625})
            {
                sa.upload(states); sc.upload(states);
                for (int step = 0; step < 100; ++step)
                {
                    Foam::launchTWorldBatchKernel(step*rlDt, c.data, cc.data, heterogeneous,
                        cells, sa.data, ra.data, aa.data, 0, solveVm, stimulus);
                    Foam::launchTWorldRushLarsenStepKernel(sa.data, ra.data, aa.data,
                        rlDt, cells, NUM_STATES, solveVm, v);
                    Foam::launchTWorldFusedRushLarsenKernel(step*rlDt, rlDt,
                        c.data, cc.data, heterogeneous, cells, sc.data, rc.data,
                        ac.data, solveVm, stimulus);
                    compare(sa, sc); compare(ra, rc); compare(aa, ac);
                    if (step == 49)
                    {
                        sa.upload(sa.download()); sc.upload(sc.download());
                    }
                }
                Foam::launchTWorldBatchKernel(100*rlDt, c.data, cc.data, heterogeneous,
                    cells, sa.data, ra.data, aa.data, 0, solveVm, stimulus);
                Foam::launchTWorldFusedEulerKernel(100*rlDt, 0, c.data, cc.data,
                    heterogeneous, cells, sc.data, rc.data, ac.data, ion.data,
                    false, solveVm, stimulus);
                compare(sa, sc); compare(ra, rc); compare(aa, ac);
                const auto finalRL = aa.download(), currentRL = ion.download();
                for (int cell = 0; cell < cells; ++cell)
                    if (currentRL[cell] != finalRL[Foam::TWORLD_BATCH_SUPPORT_Iion_cm*cells+cell])
                        throw std::runtime_error("fused Rush-Larsen final current parity failed");
            }
            std::cout<<"variedStates="<<variedStates<<" heterogeneous="<<heterogeneous<<" solveVm="<<solveVm
                <<" maxState="<<maxState<<" maxRate="<<maxRate<<" maxCurrent="<<maxCurrent<<" maxScalarState="<<maxScalarState<<'\n';
        }
        std::cout<<"TWORLD_EULER_RHS_PARITY_PASS\nTWORLD_RUSH_LARSEN_FUSION_PARITY_PASS\n";
        return 0;
    }
    catch(const std::exception& error)
    { std::cerr<<error.what()<<'\n'; return 1; }
}
