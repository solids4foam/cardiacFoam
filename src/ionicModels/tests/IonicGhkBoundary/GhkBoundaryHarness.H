#include <array>
#include <utility>
/*---------------------------------------------------------------------------*\
    Independent long-double GHK reference and complete RHS/RL path checks.
\*---------------------------------------------------------------------------*/
#pragma once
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

namespace ghkBoundaryTest
{
// Independent reference: no production helper or truncated series.
inline long double reference(double voltage, double faraday, double gasConstant,
    double temperature, int charge, double inside, double outside)
{
    const long double x = charge*static_cast<long double>(voltage)*faraday
        /(static_cast<long double>(gasConstant)*temperature);
    const long double em1 = std::expm1(x);
    const long double ratio = x == 0 ? 1 : x/em1;
    return charge*static_cast<long double>(faraday)*ratio
        *(static_cast<long double>(inside)*em1
            + (static_cast<long double>(inside)-outside));
}

inline void near(double actual, long double expected, const std::string& label,
    long double tolerance=2e-12L)
{
    if (!std::isfinite(actual) || !std::isfinite(expected)
        || std::abs(static_cast<long double>(actual)-expected)
            > tolerance*(1+std::abs(expected)))
    {
        std::ostringstream message;
        message.precision(17);
        message << label << " actual=" << actual << " expected=" << expected;
        throw std::runtime_error(message.str());
    }
}

inline void finite(const std::vector<double>& values, const std::string& label)
{
    for (std::size_t i=0; i<values.size(); ++i)
        if (!std::isfinite(values[i]))
            throw std::runtime_error(label+" nonfinite index="+std::to_string(i));
}

inline void compare(const std::vector<double>& actual,
    const std::vector<double>& expected, const std::string& label)
{
    if (actual.size()!=expected.size()) throw std::runtime_error(label+" shape");
    for (std::size_t i=0; i<actual.size(); ++i)
    {
        // Existing direct parity tolerance, distinct from analytic reference.
        near(actual[i], expected[i], label+" index="+std::to_string(i),1e-12L);
    }
}

inline void cudaCheck(cudaError_t status)
{
    if (status!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

class Buffer
{
    std::size_t size_;
public:
    double* data = nullptr;
    explicit Buffer(std::size_t size) : size_(size)
    {
        cudaCheck(cudaMalloc(reinterpret_cast<void**>(&data),size*sizeof(double)));
        cudaCheck(cudaMemset(data,0,size*sizeof(double)));
    }
    ~Buffer() { cudaFree(data); }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    void upload(const std::vector<double>& values)
    {
        if (values.size()!=size_) throw std::runtime_error("upload shape");
        cudaCheck(cudaMemcpy(data,values.data(),size_*sizeof(double),cudaMemcpyHostToDevice));
    }
    std::vector<double> download() const
    {
        std::vector<double> values(size_);
        cudaCheck(cudaMemcpy(values.data(),data,size_*sizeof(double),cudaMemcpyDeviceToHost));
        return values;
    }
};

template<class Model>
void run(int backend, const std::vector<double>& extraVoltages={})
{
    const std::string label = std::string(Model::name())+" backend="+std::to_string(backend);
    Foam::StimulusProtocol stimulus;
    stimulus.stimAmplitude = 0;
    const auto pod = Foam::stimulusIO::toPOD(stimulus);
    std::vector<double> constants(Model::nConstants), initial(Model::nStates);
    std::vector<double> scratch(Model::nStates);
    Model::init(constants.data(),scratch.data(),initial.data(),0);
    const double boundary = 1e-4*Model::rtOverF(constants.data());
    std::vector<double> voltages = {0.0,-0.0,-1e-14,1e-14,-1e-10,1e-10,
        -1e-6,1e-6,-0.01,0.01,-85.0,-40.0,20.0,50.0};
    voltages.insert(voltages.begin(),extraVoltages.begin(),extraVoltages.end());
    // Both valences, both signs, and adjacent doubles around branch boundaries.
    for (double scale : {-1.0,-0.5,0.5,1.0})
    {
        const double v = scale*boundary;
        voltages.push_back(std::nextafter(v,-std::numeric_limits<double>::infinity()));
        voltages.push_back(v);
        voltages.push_back(std::nextafter(v,std::numeric_limits<double>::infinity()));
    }
    int cases = 0;
    for (int cells : {1,257})
    for (bool solveVm : {false,true})
    for (bool varied : {false,true})
    for (int hetero=0; hetero<Model::constantFixtures; ++hetero)
    {
        std::vector<double> cellConstants(cells*Model::nConstants);
        std::vector<double> states(cells*Model::nStates);
        for (int cell=0; cell<cells; ++cell)
        {
            Model::init(cellConstants.data()+cell*Model::nConstants,
                scratch.data(),initial.data(),hetero ? cell%3 : 0);
            if (varied) Model::vary(initial.data(),1+0.05*(cell%5));
            for (int state=0; state<Model::nStates; ++state)
                states[state*cells+cell]=initial[state];
        }
        // Only device mode creates a CUDA context; host reproduction needs none.
        for (double voltage : voltages)
        {
            for (int cell=0; cell<cells; ++cell)
                states[Model::voltage*cells+cell]=voltage;
            std::ostringstream context;
            context.precision(17);
            context << label << " V=" << voltage << " cells=" << cells
                << " solveVm=" << solveVm << " varied=" << varied << " hetero=" << hetero;
            const std::string stage=context.str();
            std::vector<double> rates(cells*Model::nStates), support(cells*Model::nSupport);
            if (backend==2)
            {
                Buffer dc(constants.size()), dcc(cellConstants.size()), ds(states.size());
                Buffer dr(rates.size()), da(support.size());
                dc.upload(constants); dcc.upload(cellConstants); ds.upload(states);
                Model::cuda(dc.data,dcc.data,hetero,cells,ds.data,dr.data,da.data,solveVm,pod);
                // Prove RL cannot rescue a nonfinite GHK RHS on the old library.
                Model::advance(ds.data,dr.data,da.data,0.00625,cells,solveVm);
                finite(ds.download(),stage+" Rush-Larsen states");
                rates=dr.download(); support=da.download();
                std::vector<double> hostRates(rates.size()), hostSupport(support.size());
                for (int cell=0; cell<cells; ++cell)
                    Model::batch(cellConstants.data()+cell*Model::nConstants,cells,cell,
                        states.data(),hostRates.data(),hostSupport.data(),solveVm,pod);
                compare(rates,hostRates,stage+" CUDA/host rates");
                compare(support,hostSupport,stage+" CUDA/host support");
                auto expected=states;
                Model::hostAdvance(expected,hostRates,hostSupport,0.00625,cells,solveVm);
                compare(ds.download(),expected,stage+" CUDA/host RL states");
            }
            else if (backend==1)
            {
                for (int cell=0; cell<cells; ++cell)
                    Model::batch(cellConstants.data()+cell*Model::nConstants,cells,cell,
                        states.data(),rates.data(),support.data(),solveVm,pod);
            }
            if (backend!=0)
            {
                finite(rates,stage+" rates");
                finite(support,stage+" support");
                std::vector<double> nullRates(rates.size());
                for (int cell=0; cell<cells; ++cell)
                    Model::batch(cellConstants.data()+cell*Model::nConstants,cells,cell,
                        states.data(),nullRates.data(),nullptr,solveVm,pod);
                compare(nullRates,rates,stage+" null-support rates");
            }
            for (int cell=0; cell<cells; ++cell)
            {
                std::vector<double> s(Model::nStates), r(Model::nStates,0.0);
                std::vector<double> a(Model::nAlgebraics,0.0);
                for (int state=0; state<Model::nStates; ++state) s[state]=states[state*cells+cell];
                double* c=cellConstants.data()+cell*Model::nConstants;
                Model::scalar(c,r.data(),s.data(),a.data(),solveVm,stimulus);
                Model::analytic(c,s.data(),a.data(),stage);
                finite(r,stage+" scalar rates");
                if (backend!=0)
                {
                    for (int state=0; state<Model::nStates; ++state)
                        near(rates[state*cells+cell],r[state],stage+" scalar/batch rates",1e-12L);
                    near(support[Model::current*cells+cell],a[Model::scalarCurrent],stage+" current",1e-12L);
                }
                Model::extraScalar(c,r,s,a,solveVm,stimulus,stage);
            }
            ++cases;
        }
    }
    std::cout << "GHK_BOUNDARY_PASS " << label << " cases=" << cases << '\n';
}

// Gate slots are contiguous tau/steady-state pairs in both compact layouts.
// fast: (state, support slot of its self-derivative) of the non-gate states
// that take the exponential update.
inline void advance(std::vector<double>& states, const std::vector<double>& rates,
    const std::vector<double>& support, double dt, int cells, bool solveVm,
    int voltage, const std::vector<int>& gates,
    const std::vector<std::pair<int,int>>& fast={},
    // {state a, state b, slots of d ra/d a, d ra/d b, d rb/d a, d rb/d b}:
    // pairs advanced together by a linearly implicit Euler step
    const std::vector<std::array<int,6>>& pairs={})
{
    const std::vector<double> start=states;
    for (std::size_t state=0; state<states.size()/cells; ++state)
    for (int cell=0; cell<cells; ++cell)
    {
        const int i=state*cells+cell;
        const auto found=std::find(gates.begin(),gates.end(),state);
        const auto exponential=std::find_if(fast.begin(),fast.end(),
            [&](const std::pair<int,int>& f){ return f.first==static_cast<int>(state); });
        if (found!=gates.end())
        {
            const int slot=2*std::distance(gates.begin(),found);
            const double tau=support[slot*cells+cell], inf=support[(slot+1)*cells+cell];
            if (tau>=0 && std::isfinite(inf))
                states[i]=tau>0 ? inf+(states[i]-inf)*std::exp(-dt/tau) : inf;
            else states[i]+=dt*rates[i];
        }
        else if (exponential!=fast.end())
        {
            const double dfdy=support[exponential->second*cells+cell];
            const double z=dfdy*dt;
            const double phi=std::fabs(z)<1e-8 ? 1+0.5*z : std::expm1(z)/z;
            states[i]+=std::isfinite(dfdy) ? dt*rates[i]*phi : dt*rates[i];
        }
        else if (solveVm || static_cast<int>(state)!=voltage) states[i]+=dt*rates[i];
    }
    for (const auto& p : pairs)
    for (int cell=0; cell<cells; ++cell)
    {
        const int ia=p[0]*cells+cell, ib=p[1]*cells+cell;
        const double jaa=support[p[2]*cells+cell], jab=support[p[3]*cells+cell];
        const double jba=support[p[4]*cells+cell], jbb=support[p[5]*cells+cell];
        const double A=1-dt*jaa, B=-dt*jab, C=-dt*jba, D=1-dt*jbb, det=A*D-B*C;
        const bool solvable=std::isfinite(det) && det!=0;
        states[ia]=start[ia]+(solvable ? dt*(D*rates[ia]-B*rates[ib])/det : dt*rates[ia]);
        states[ib]=start[ib]+(solvable ? dt*(A*rates[ib]-C*rates[ia])/det : dt*rates[ib]);
    }
}
}
