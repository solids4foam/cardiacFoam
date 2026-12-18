/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.

Description
    Compare full and fixed-voltage ToRORd-dynCl RHS throughout RL updates.
\*---------------------------------------------------------------------------*/

#include "ToRORd_dynCl_2020Batch.H"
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
void launchToRORd_dynClBatchKernel(double, const double*, const double*, bool, int,
    const double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchToRORd_dynClFixedVoltageBatchKernel(double, const double*, const double*, bool, int,
    const double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchToRORd_dynClRushLarsenStepKernel(double*, const double*, const double*,
    double, int, int, bool, int);
void launchToRORd_dynClScaleIonKernel(const double*, double*, double, int, int);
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
    std::vector<double> hostSupport(cells*Foam::NUM_TORORD_DYNCL_BATCH_SUPPORT);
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
        Foam::ToRORd_dynClComputeVariablesBatch
        (
            t, localConstants, cells, cell, cell+1,
            soaStates.data(), hostRates.data(), hostSupport.data(), false, stimulus
        );
        Foam::ToRORd_dynClComputeVariablesBatch
        (
            t, localConstants, cells, cell, cell+1,
            soaStates.data(), nullSupportRates.data(), nullptr, false, stimulus
        );
        for (int state = 0; state < NUM_STATES; ++state)
            localState[state] = soaStates[state*cells+cell];
        ToRORd_dynClcomputeVariables(t, localConstants, localRate.data(), localState.data(),
            algebraics.data(), false, scalarStimulus);
        for (int state = 0; state < NUM_STATES; ++state)
            scalarRates[state*cells+cell] = localRate[state];
        scalarCurrent[cell] = algebraics[Iion_cm];
        hostCurrent[cell] = hostSupport[Foam::TORORD_DYNCL_BATCH_SUPPORT_Iion_cm*cells+cell];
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
            ToRORd_dynClinitConsts(constants.data(), unusedRates.data(), initial.data(),
                0, Foam::dictionary::null);
            std::vector<double> states(cells*NUM_STATES), cellConstants(cells*NUM_CONSTANTS);
            for (int cell = 0; cell < cells; ++cell)
            {
                std::vector<double> localConstants(NUM_CONSTANTS), localStates(NUM_STATES);
                ToRORd_dynClinitConsts(localConstants.data(), unusedRates.data(), localStates.data(),
                    heterogeneous ? cell%3 : 0, Foam::dictionary::null);
                if (heterogeneous && cell%4 == 3)
                {
                    // A blended region also participates in cached gate expressions.
                    std::vector<double> endoConstants(NUM_CONSTANTS), endoStates(NUM_STATES);
                    ToRORd_dynClinitConsts(endoConstants.data(), unusedRates.data(), endoStates.data(),
                        1, Foam::dictionary::null);
                    for (int ci = 0; ci < NUM_CONSTANTS; ++ci)
                        localConstants[ci] = 0.4*localConstants[ci] + 0.6*endoConstants[ci];
                }
                for (int state = 0; state < NUM_STATES; ++state)
                    states[state*cells+cell] = localStates[state];
                if (variedStates)
                {
                    constexpr double voltage[] =
                        {-90, -80, -40.001, -40, -39.999, -10, 0, 10, 31.497799, 31.4978, 31.497801, 40};
                    states[V*cells+cell] = voltage[cell%12];
                    states[INa_m*cells+cell] = 0.05 + 0.9*(cell%11)/10.0;
                    states[ICaL_d*cells+cell] = 0.02 + 0.5*(cell%7)/6.0;
                    states[Cai*cells+cell] = 0.00005 + 0.00005*(cell%11);
                    states[Cass*cells+cell] = 0.00005 + 0.0001*(cell%13);
                    states[Nai*cells+cell] = 8.0 + cell%9;
                    states[Nass*cells+cell] = 8.0 + cell%11;
                    states[CaMKt*cells+cell] = 0.01 + 0.01*(cell%7);
                    states[IKr_C1*cells+cell] = 0.8;
                    states[IKr_C2*cells+cell] = 0.1;
                    states[IKr_C3*cells+cell] = 0.04;
                    states[IKr_I*cells+cell] = 0.02;
                    states[IKr_O*cells+cell] = 0.04;
                }
                std::copy(localConstants.begin(), localConstants.end(),
                    cellConstants.begin()+cell*NUM_CONSTANTS);
            }
            Buffer c(constants.size()), cc(cellConstants.size());
            Buffer sa(states.size()), sb(states.size()), ra(states.size()), rb(states.size()), rn(states.size());
            Buffer aa(cells*Foam::NUM_TORORD_DYNCL_BATCH_SUPPORT);
            Buffer ab(cells*Foam::NUM_TORORD_DYNCL_BATCH_SUPPORT), ia(cells), ib(cells);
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
                            values[Cai*cells+cell] *= 1.05;
                            values[Cass*cells+cell] *= 0.95;
                            values[INa_m*cells+cell] *= 0.9;
                        }
                    }
                    sa.upload(values); sb.upload(values);
                }
                if (outer == 8)
                {
                    const auto update = [](double* values)
                    {
                        values[AC_EKshift] += 0.7;
                        values[AC_vShift] += 0.5;
                        values[AC_offset] += 0.1;
                        values[deltaEpiAmp] *= 0.9;
                        values[AC_GNa] *= 1.01;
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
                    Foam::launchToRORd_dynClBatchKernel(t,c.data,cc.data,heterogeneous,cells,
                        sa.data,ra.data,aa.data,0,false,stimulus);
                    const auto launch = sub == 0 ? Foam::launchToRORd_dynClBatchKernel
                        : Foam::launchToRORd_dynClFixedVoltageBatchKernel;
                    launch(t,c.data,cc.data,heterogeneous,cells,sb.data,rb.data,ab.data,0,false,stimulus);
                    maxRate = std::max(maxRate,compare(ra,rb,"RHS rate",exact));
                    maxSupport = std::max(maxSupport,compare(aa,ab,"RHS support",exact));
                    if (sub == 0)
                    {
                        Foam::launchToRORd_dynClBatchKernel(t,c.data,cc.data,heterogeneous,cells,
                            sa.data,rn.data,nullptr,0,false,stimulus);
                        compare(ra,rn,"null-support rate",exact);
                        checkHostReference(t,cells,heterogeneous,constants,cellConstants,
                            sa,ra,aa,stimulus,maxHostRate);
                    }
                    Foam::launchToRORd_dynClRushLarsenStepKernel(sa.data,ra.data,aa.data,
                        dt,cells,NUM_STATES,false,V);
                    Foam::launchToRORd_dynClRushLarsenStepKernel(sb.data,rb.data,ab.data,
                        dt,cells,NUM_STATES,false,V);
                    maxState = std::max(maxState,compare(sa,sb,"RL state",exact));
                }
                const double endpoint = (outer+1)*substeps*dt;
                Foam::launchToRORd_dynClBatchKernel(endpoint,c.data,cc.data,heterogeneous,cells,
                    sa.data,ra.data,aa.data,0,false,stimulus);
                Foam::launchToRORd_dynClFixedVoltageBatchKernel(endpoint,c.data,cc.data,heterogeneous,cells,
                    sb.data,rb.data,ab.data,0,false,stimulus);
                maxRate = std::max(maxRate,compare(ra,rb,"endpoint rate",exact));
                maxSupport = std::max(maxSupport,compare(aa,ab,"endpoint support",exact));
                Foam::launchToRORd_dynClScaleIonKernel(aa.data,ia.data,1.0,cells,
                    Foam::TORORD_DYNCL_BATCH_SUPPORT_Iion_cm);
                Foam::launchToRORd_dynClScaleIonKernel(ab.data,ib.data,1.0,cells,
                    Foam::TORORD_DYNCL_BATCH_SUPPORT_Iion_cm);
                maxCurrent = std::max(maxCurrent,compare(ia,ib,"endpoint current",exact));
            }
            std::cout << "dt=" << dt << " cells=" << cells << " varied=" << variedStates << " heterogeneous=" << heterogeneous
                << " maxState=" << maxState << " maxRate=" << maxRate << " maxSupport=" << maxSupport
                << " maxCurrent=" << maxCurrent << " maxHostRate=" << maxHostRate << " exact=" << exact << '\n';
        }
        std::cout << "TORORD_FIXED_VOLTAGE_REUSE_PARITY_PASS\n";
        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
