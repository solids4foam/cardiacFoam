/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.

Description
    Independent stimulus-delta checks shared by separate model translation units.
\*---------------------------------------------------------------------------*/
#pragma once

#include "StimulusProtocolPOD.H"
#include "stimulusIO.H"
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace stimulusOrderingTest
{
inline void near(double actual, double expected, const std::string& stage)
{
    if (!std::isfinite(actual) || !std::isfinite(expected)
        || std::abs(actual-expected) > 1e-12*(1.0+std::abs(expected)))
    {
        std::ostringstream message;
        message.precision(17);
        message << stage << " actual=" << actual << " expected=" << expected;
        throw std::runtime_error(message.str());
    }
}

inline void compare(const std::vector<double>& a, const std::vector<double>& b,
    const std::string& stage)
{
    if (a.size() != b.size()) throw std::runtime_error(stage+" shape mismatch");
    for (std::size_t i = 0; i < a.size(); ++i)
        near(a[i],b[i],stage+" index="+std::to_string(i));
}

inline Foam::StimulusProtocol protocol()
{
    Foam::StimulusProtocol stimulus;
    stimulus.stimStart = 1.0;
    stimulus.stimPeriodS1 = 2.0;
    stimulus.stimDuration = 0.25;
    stimulus.stimAmplitude = 2.0;
    stimulus.nStim1 = 2;
    stimulus.stimPeriodS2 = 1.0;
    stimulus.nStim2 = 1;
    return stimulus;
}

inline std::vector<double> sampleTimes()
{
    // Exact pulse boundaries, clear interior/exterior samples and adjacent doubles.
    // Expected boundary amplitude comes from the existing scalar helper below.
    return {1.0, std::nextafter(1.0,0.0), 1.125, 1.25,
        std::nextafter(1.25,2.0), 1.5, 3.0, 3.25,
        std::nextafter(3.25,4.0), 4.0, 4.25, std::nextafter(4.25,5.0)};
}

inline double expectedStimulus(double t, const Foam::StimulusProtocol& stimulus)
{
    const double value = Foam::stimulusIO::computeStimulus(t,stimulus);
    const double podValue = Foam::computeStimulusPOD(t,Foam::stimulusIO::toPOD(stimulus));
    near(podValue,value,"scalar/POD pulse helper");
    if (t == 1.125) near(value,-stimulus.stimAmplitude,"pulse interior");
    if (t == 1.5) near(value,0.0,"pulse exterior");
    return value;
}

inline std::string caseLabel(const char* model, const char* backend, double t, int cells, bool solveVm)
{
    std::ostringstream message;
    message.precision(17);
    message << model << ' ' << backend << " t=" << t << " solveVm=" << solveVm << " cells=" << cells;
    return message.str();
}

struct ScalarResult
{
    std::vector<double> rates, current, stimulus;
};

template<class Model>
ScalarResult scalarEvaluation(double t, int cells, bool solveVm,
    std::vector<double>& constants, const std::vector<double>& soaStates,
    const Foam::StimulusProtocol& stimulus, double previousStimulus=0.0)
{
    ScalarResult result{std::vector<double>(cells*Model::nStates),
        std::vector<double>(cells),std::vector<double>(cells)};
    for (int cell = 0; cell < cells; ++cell)
    {
        std::vector<double> states(Model::nStates), rates(Model::nStates,0.0);
        std::vector<double> algebraics(Model::nAlgebraics,0.0);
        algebraics[Model::stimulusIndex] = previousStimulus;
        for (int state = 0; state < Model::nStates; ++state)
            states[state] = soaStates[state*cells+cell];
        Model::scalar(t,constants.data(),rates.data(),states.data(),algebraics.data(),solveVm,stimulus);
        for (int state = 0; state < Model::nStates; ++state)
            result.rates[state*cells+cell] = rates[state];
        result.current[cell] = algebraics[Model::currentIndex];
        result.stimulus[cell] = algebraics[Model::stimulusIndex];
    }
    return result;
}

template<class Model>
void initialData(int cells, std::vector<double>& constants, std::vector<double>& states)
{
    std::vector<double> initial(Model::nStates), rates(Model::nStates);
    constants.resize(Model::nConstants);
    Model::init(constants.data(),rates.data(),initial.data());
    states.resize(cells*Model::nStates);
    for (int cell = 0; cell < cells; ++cell)
    for (int state = 0; state < Model::nStates; ++state)
        states[state*cells+cell] = initial[state];
    // Keep ordinary nonzero resting voltage; avoid unrelated GHK limits.
    for (int cell = 0; cell < cells; ++cell)
        states[Model::voltageIndex*cells+cell] += 0.001*(cell%7);
}

template<class Model>
void analyticDelta(const std::vector<double>& active, const std::vector<double>& off,
    int cells, bool solveVm, double stimulus, double potassiumFactor, const std::string& stage)
{
    for (int cell = 0; cell < cells; ++cell)
    {
        // Derived independently from the model's concentration conversion factor.
        const int potassium = Model::potassiumIndex*cells+cell;
        near(active[potassium]-off[potassium],-stimulus*potassiumFactor,stage+" potassium delta");
        for (int state = 0; state < Model::nStates; ++state)
        {
            const double expected = state == Model::potassiumIndex ? -stimulus*potassiumFactor
                : state == Model::voltageIndex && solveVm ? -stimulus : 0.0;
            near(active[state*cells+cell]-off[state*cells+cell],expected,
                stage+" rate delta state="+std::to_string(state));
        }
        if (!solveVm)
        {
            near(active[Model::voltageIndex*cells+cell],0.0,stage+" prescribed voltage rate");
            near(off[Model::voltageIndex*cells+cell],0.0,stage+" prescribed off voltage rate");
        }
    }
}

template<class Model>
void hostChecks()
{
    const auto stimulus = protocol();
    auto off = stimulus;
    off.stimAmplitude = 0.0;
    const auto pod = Foam::stimulusIO::toPOD(stimulus);
    const auto offPod = Foam::stimulusIO::toPOD(off);
    int cases = 0;
    for (int cells : {1,257})
    for (bool solveVm : {false,true})
    {
        std::vector<double> constants, states;
        initialData<Model>(cells,constants,states);
        const double potassiumFactor = Model::potassiumFactor(constants.data());
        for (double t : sampleTimes())
        {
            const double applied = expectedStimulus(t,stimulus);
            const std::string stage = caseLabel(Model::name(),"host",t,cells,solveVm);
            const auto a = scalarEvaluation<Model>(t,cells,solveVm,constants,states,stimulus);
            const auto b = scalarEvaluation<Model>(t,cells,solveVm,constants,states,off);
            analyticDelta<Model>(a.rates,b.rates,cells,solveVm,applied,potassiumFactor,stage+" scalar");
            compare(a.current,b.current,stage+" scalar current unaffected");
            for (double value : a.stimulus) near(value,applied,stage+" fresh scalar stimulus");
            for (double stale : {37.0,std::numeric_limits<double>::quiet_NaN()})
            {
                const auto poisoned = scalarEvaluation<Model>(t,cells,solveVm,constants,states,stimulus,stale);
                compare(a.rates,poisoned.rates,stage+" stale scratch rate");
                compare(a.current,poisoned.current,stage+" stale scratch current");
                compare(a.stimulus,poisoned.stimulus,stage+" stale scratch stimulus");
            }
            std::vector<double> ratesA(cells*Model::nStates), ratesB(ratesA.size());
            std::vector<double> supportA(cells*Model::nSupport), supportB(supportA.size());
            Model::hostBatch(t,constants.data(),cells,states.data(),ratesA.data(),supportA.data(),solveVm,pod);
            Model::hostBatch(t,constants.data(),cells,states.data(),ratesB.data(),supportB.data(),solveVm,offPod);
            analyticDelta<Model>(ratesA,ratesB,cells,solveVm,applied,potassiumFactor,stage+" batch");
            compare(a.rates,ratesA,stage+" scalar/batch active rates");
            compare(b.rates,ratesB,stage+" scalar/batch off rates");
            compare(supportA,supportB,stage+" batch support unaffected");
            for (int cell = 0; cell < cells; ++cell)
                near(supportA[Model::currentSupport*cells+cell],a.current[cell],stage+" scalar/batch current");
            ++cases;
        }
    }
    std::cout << "IONIC_STIMULUS_HOST_PASS model=" << Model::name() << " cases=" << cases << '\n';
}

inline void cudaCheck(cudaError_t status)
{
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

class DeviceBuffer
{
    const std::size_t size_;
public:
    double* data = nullptr;
    explicit DeviceBuffer(std::size_t size) : size_(size)
    {
        cudaCheck(cudaMalloc(reinterpret_cast<void**>(&data),size_*sizeof(double)));
        cudaCheck(cudaMemset(data,0,size_*sizeof(double)));
    }
    ~DeviceBuffer() { cudaFree(data); }
    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;
    void upload(const std::vector<double>& values)
    {
        if (values.size()!=size_) throw std::runtime_error("device upload shape mismatch");
        cudaCheck(cudaMemcpy(data,values.data(),size_*sizeof(double),cudaMemcpyHostToDevice));
    }
    std::vector<double> download() const
    {
        std::vector<double> result(size_);
        cudaCheck(cudaMemcpy(result.data(),data,size_*sizeof(double),cudaMemcpyDeviceToHost));
        return result;
    }
};

template<class Model>
void cudaChecks()
{
    const auto stimulus = protocol();
    auto off = stimulus;
    off.stimAmplitude = 0.0;
    const auto pod = Foam::stimulusIO::toPOD(stimulus);
    const auto offPod = Foam::stimulusIO::toPOD(off);
    int cases = 0;
    for (int cells : {1,257})
    for (bool solveVm : {false,true})
    {
        std::vector<double> constants, states;
        initialData<Model>(cells,constants,states);
        const double potassiumFactor = Model::potassiumFactor(constants.data());
        DeviceBuffer c(constants.size()), s(states.size()), ra(states.size()), rb(states.size());
        DeviceBuffer aa(cells*Model::nSupport), ab(cells*Model::nSupport);
        c.upload(constants); s.upload(states);
        for (double t : sampleTimes())
        {
            const double applied = expectedStimulus(t,stimulus);
            const std::string stage = caseLabel(Model::name(),"CUDA",t,cells,solveVm);
            Model::cuda(t,c.data,cells,s.data,ra.data,aa.data,solveVm,pod);
            Model::cuda(t,c.data,cells,s.data,rb.data,ab.data,solveVm,offPod);
            const auto ratesA = ra.download(), ratesB = rb.download();
            const auto supportA = aa.download(), supportB = ab.download();
            analyticDelta<Model>(ratesA,ratesB,cells,solveVm,applied,potassiumFactor,stage);
            compare(supportA,supportB,stage+" support/current unaffected");
            std::vector<double> hostRates(states.size()), hostSupport(cells*Model::nSupport);
            Model::hostBatch(t,constants.data(),cells,states.data(),hostRates.data(),hostSupport.data(),solveVm,pod);
            compare(hostRates,ratesA,stage+" host/CUDA rates");
            compare(hostSupport,supportA,stage+" host/CUDA support");
            ++cases;
        }
    }
    std::cout << "IONIC_STIMULUS_CUDA_PASS model=" << Model::name() << " cases=" << cases << '\n';
}
} // End namespace stimulusOrderingTest
