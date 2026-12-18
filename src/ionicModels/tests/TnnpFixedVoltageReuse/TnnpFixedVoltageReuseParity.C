/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.

Description
    Compare full and fixed-voltage TNNP RHS throughout RL updates.
\*---------------------------------------------------------------------------*/

#include "TNNP_2004Batch.H"
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace Foam
{
void launchTnnpBatchKernel(double, const double*, const double*, bool, int,
    double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchTnnpFixedVoltageBatchKernel(double, const double*, const double*, bool, int,
    double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchTnnpRushLarsenStepKernel(double*, const double*, const double*,
    double, int, int, bool, int);
void launchTnnpScaleIonKernel(const double*, double*, double, int, int);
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
    const std::size_t size;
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
        if (values.size() != size) throw std::runtime_error("upload shape mismatch");
        check(cudaMemcpy(data, values.data(), size*sizeof(double), cudaMemcpyHostToDevice));
    }
    std::vector<double> download() const
    {
        std::vector<double> values(size);
        check(cudaMemcpy(values.data(), data, size*sizeof(double), cudaMemcpyDeviceToHost));
        return values;
    }
};

double compare(const std::vector<double>& a, const std::vector<double>& b,
    const char* stage, bool& exact)
{
    if (a.size() != b.size()) throw std::runtime_error("comparison shape mismatch");
    exact = exact && std::memcmp(a.data(), b.data(), a.size()*sizeof(double)) == 0;
    double maximum = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        const double error = std::abs(a[i]-b[i]);
        if (!std::isfinite(a[i]) || !std::isfinite(b[i])
            || error > 1e-12 + 1e-12*std::abs(a[i]))
            throw std::runtime_error(std::string(stage) + " parity failed at " + std::to_string(i));
        maximum = std::max(maximum, error);
    }
    return maximum;
}

double compare(const Buffer& a, const Buffer& b, const char* stage, bool& exact)
{
    return compare(a.download(), b.download(), stage, exact);
}

// Check the default host batch evaluation and independent scalar equations.
// The scalar equations have their own algebraic storage and no reuse variant.
void checkHostReference(double t, int cells, bool heterogeneous,
    std::vector<double>& constants, std::vector<double>& cellConstants,
    const Buffer& states, const Buffer& rates, const Buffer& support,
    const Foam::StimulusProtocolPOD& stimulus, double& maximum)
{
    const auto soaStates = states.download();
    std::vector<double> hostRates(cells*NUM_STATES), nullSupportRates(cells*NUM_STATES);
    std::vector<double> hostSupport(cells*Foam::NUM_TNNP_BATCH_SUPPORT);
    std::vector<double> scalarRates(cells*NUM_STATES), scalarCurrent(cells), hostCurrent(cells);
    std::vector<double> localState(NUM_STATES), localRate(NUM_STATES), algebraics(NUM_ALGEBRAIC);
    Foam::StimulusProtocol scalarStimulus;
    scalarStimulus.stimStart = stimulus.stimStart;
    scalarStimulus.stimPeriodS1 = stimulus.stimPeriodS1;
    scalarStimulus.stimDuration = stimulus.stimDuration;
    scalarStimulus.stimAmplitude = stimulus.stimAmplitude;
    scalarStimulus.nStim1 = stimulus.nStim1;
    for (int cell = 0; cell < cells; ++cell)
    {
        double* localConstants = heterogeneous
            ? cellConstants.data()+cell*NUM_CONSTANTS : constants.data();
        Foam::TNNPComputeVariablesBatch
        (
            t, localConstants, cells, cell, cell+1,
            soaStates.data(), hostRates.data(), hostSupport.data(), false, stimulus
        );
        Foam::TNNPComputeVariablesBatch
        (
            t, localConstants, cells, cell, cell+1,
            soaStates.data(), nullSupportRates.data(), nullptr, false, stimulus
        );
        for (int state = 0; state < NUM_STATES; ++state)
            localState[state] = soaStates[state*cells+cell];
        TNNPcomputeRates(t, localConstants, localRate.data(), localState.data(),
            algebraics.data(), false, scalarStimulus);
        TNNPcomputeVariables(t, localConstants, localRate.data(), localState.data(),
            algebraics.data(), false, scalarStimulus);
        for (int state = 0; state < NUM_STATES; ++state)
            scalarRates[state*cells+cell] = localRate[state];
        scalarCurrent[cell] = algebraics[Iion_cm];
        hostCurrent[cell] = hostSupport[Foam::TNNP_BATCH_SUPPORT_Iion_cm*cells+cell];
    }
    bool unusedExact = true;
    compare(hostRates, nullSupportRates, "host null-support rate", unusedExact);
    compare(scalarCurrent, hostCurrent, "scalar/batch current", unusedExact);
    maximum = std::max(maximum, compare(scalarRates, hostRates, "scalar/batch rate", unusedExact));
    maximum = std::max(maximum, compare(hostRates, rates.download(), "host/CUDA rate", unusedExact));
    compare(hostSupport, support.download(), "host/CUDA support", unusedExact);
}
}

int main()
{
    try
    {
        constexpr int substeps = 4;
        // Small diagnostic and production substep durations in model milliseconds.
        for (double dt : {0.0004, 0.00625})
        for (int cells : {1, 257}) // One cell and a partial final CUDA block.
        for (bool variedStates : {false, true})
        for (bool heterogeneous : {false, true})
        {
            std::vector<double> constants(NUM_CONSTANTS), initial(NUM_STATES), unusedRates(NUM_STATES);
            TNNPinitConsts(constants.data(), unusedRates.data(), initial.data(),
                0, Foam::dictionary::null);
            std::vector<double> states(cells*NUM_STATES), cellConstants(cells*NUM_CONSTANTS);
            for (int cell = 0; cell < cells; ++cell)
            {
                std::vector<double> localConstants(NUM_CONSTANTS), localStates(NUM_STATES);
                TNNPinitConsts(localConstants.data(), unusedRates.data(), localStates.data(),
                    heterogeneous ? cell%3 : 0, Foam::dictionary::null);
                if (heterogeneous && cell%4 == 3)
                {
                    // A blended region also participates in cached gate expressions.
                    std::vector<double> endoConstants(NUM_CONSTANTS), endoStates(NUM_STATES);
                    TNNPinitConsts(endoConstants.data(), unusedRates.data(), endoStates.data(),
                        1, Foam::dictionary::null);
                    for (int ci = 0; ci < NUM_CONSTANTS; ++ci)
                        localConstants[ci] = 0.4*localConstants[ci] + 0.6*endoConstants[ci];
                }
                for (int state = 0; state < NUM_STATES; ++state)
                    states[state*cells+cell] = localStates[state];
                if (variedStates)
                {
                    const double below40=std::nextafter(-40.0,-100.0);
                    const double above40=std::nextafter(-40.0,0.0);
                    const double below60=std::nextafter(-60.0,-100.0);
                    const double above60=std::nextafter(-60.0,0.0);
                    const double voltage[] = {-90,-80,below60,-60,above60,
                        below40,-40,above40,-10,-1e-10,0,1e-10,10,40};
                    states[V*cells+cell] = voltage[cell%14];
                    states[m*cells+cell] = 0.05 + 0.9*(cell%11)/10.0;
                    states[d*cells+cell] = 0.02 + 0.5*(cell%7)/6.0;
                    states[Ca_i*cells+cell] = 0.00005 + 0.00005*(cell%11);
                    states[Na_i*cells+cell] = 8.0 + cell%9;
                    states[K_i*cells+cell] = 130.0 + cell%11;
                }
                std::copy(localConstants.begin(), localConstants.end(),
                    cellConstants.begin()+cell*NUM_CONSTANTS);
            }
            Buffer c(constants.size()), cc(cellConstants.size());
            Buffer sa(states.size()), sb(states.size()), ra(states.size()), rb(states.size()), rn(states.size());
            Buffer aa(cells*Foam::NUM_TNNP_BATCH_SUPPORT);
            Buffer ab(cells*Foam::NUM_TNNP_BATCH_SUPPORT), ia(cells), ib(cells);
            c.upload(constants); cc.upload(cellConstants); sa.upload(states); sb.upload(states);
            Foam::StimulusProtocolPOD stimulus{};
            stimulus.stimStart = 0.004; stimulus.stimPeriodS1 = 1; stimulus.nStim1 = 1;
            stimulus.stimDuration = 0.004; stimulus.stimAmplitude = 1;
            double maxRate = 0, maxSupport = 0, maxState = 0, maxCurrent = 0, maxHostRate = 0;
            bool exact = true;
            for (int outer = 0; outer < 12; ++outer)
            {
                if (outer == 6 || outer == 10)
                {
                    auto values = sa.download();
                    for (int cell = 0; cell < cells; ++cell)
                    {
                        if (outer == 6) values[V*cells+cell] += 3.0;
                        else
                        {
                            values[Ca_i*cells+cell] *= 1.05;
                            values[Ca_SR*cells+cell] *= 0.95;
                            values[m*cells+cell] *= 0.9;
                        }
                    }
                    sa.upload(values); sb.upload(values);
                }
                if (outer == 8)
                {
                    const auto update = [](double* values)
                    {
                        values[sInfShift] += 0.5;
                        values[tauSGaussShift] += 0.7;
                        values[tauSOffset] += 0.1;
                        values[g_Na] *= 1.01;
                    };
                    update(constants.data());
                    for (int cell = 0; cell < cells; ++cell)
                        update(cellConstants.data()+cell*NUM_CONSTANTS);
                    c.upload(constants); cc.upload(cellConstants);
                }
                // A full first evaluation must replace every poisoned support output.
                ab.upload(std::vector<double>(ab.size, std::numeric_limits<double>::quiet_NaN()));
                for (int sub = 0; sub < substeps; ++sub)
                {
                    const double t = (outer*substeps+sub)*dt;
                    Foam::launchTnnpBatchKernel(t,c.data,cc.data,heterogeneous,cells,
                        sa.data,ra.data,aa.data,0,false,stimulus);
                    const auto launch = sub == 0 ? Foam::launchTnnpBatchKernel
                        : Foam::launchTnnpFixedVoltageBatchKernel;
                    launch(t,c.data,cc.data,heterogeneous,cells,sb.data,rb.data,ab.data,0,false,stimulus);
                    maxRate = std::max(maxRate,compare(ra,rb,"RHS rate",exact));
                    maxSupport = std::max(maxSupport,compare(aa,ab,"RHS support",exact));
                    if (sub == 0)
                    {
                        Foam::launchTnnpBatchKernel(t,c.data,cc.data,heterogeneous,cells,
                            sa.data,rn.data,nullptr,0,false,stimulus);
                        compare(ra,rn,"null-support rate",exact);
                        checkHostReference(t,cells,heterogeneous,constants,cellConstants,
                            sa,ra,aa,stimulus,maxHostRate);
                    }
                    Foam::launchTnnpRushLarsenStepKernel(sa.data,ra.data,aa.data,
                        dt,cells,NUM_STATES,false,V);
                    Foam::launchTnnpRushLarsenStepKernel(sb.data,rb.data,ab.data,
                        dt,cells,NUM_STATES,false,V);
                    maxState = std::max(maxState,compare(sa,sb,"RL state",exact));
                }
                const double endpoint = (outer+1)*substeps*dt;
                Foam::launchTnnpBatchKernel(endpoint,c.data,cc.data,heterogeneous,cells,
                    sa.data,ra.data,aa.data,0,false,stimulus);
                Foam::launchTnnpFixedVoltageBatchKernel(endpoint,c.data,cc.data,heterogeneous,cells,
                    sb.data,rb.data,ab.data,0,false,stimulus);
                maxRate = std::max(maxRate,compare(ra,rb,"endpoint rate",exact));
                maxSupport = std::max(maxSupport,compare(aa,ab,"endpoint support",exact));
                Foam::launchTnnpScaleIonKernel(aa.data,ia.data,1.0,cells,
                    Foam::TNNP_BATCH_SUPPORT_Iion_cm);
                Foam::launchTnnpScaleIonKernel(ab.data,ib.data,1.0,cells,
                    Foam::TNNP_BATCH_SUPPORT_Iion_cm);
                maxCurrent = std::max(maxCurrent,compare(ia,ib,"endpoint current",exact));
            }
            std::cout << "dt=" << dt << " cells=" << cells << " varied=" << variedStates << " heterogeneous=" << heterogeneous
                << " maxState=" << maxState << " maxRate=" << maxRate << " maxSupport=" << maxSupport
                << " maxCurrent=" << maxCurrent << " maxHostRate=" << maxHostRate << " exact=" << exact << '\n';
        }
        std::cout << "TNNP_FIXED_VOLTAGE_REUSE_PARITY_PASS\n";
        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
