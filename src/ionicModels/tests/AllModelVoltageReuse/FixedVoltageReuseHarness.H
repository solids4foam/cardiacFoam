#pragma once
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include "stimulusIO.H"
namespace voltageReuseTest
{
inline void check(cudaError_t status)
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

inline double compare(const std::vector<double>& a, const std::vector<double>& b,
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

inline double compare(const Buffer& a, const Buffer& b, const char* stage, bool& exact)
{
    return compare(a.download(), b.download(), stage, exact);
}

template<class Model>
void run()
{
    int cases=0;
    double maxRate=0,maxSupport=0,maxState=0,maxCurrent=0,maxHost=0;
    bool exact=true;
    for (double dt : {0.0004,0.00625})
    for (int cells : {1,257})
    for (bool varied : {false,true})
    for (int fixture=0; fixture<Model::fixtures; ++fixture)
    {
        std::vector<double> constants(Model::nConstants), cellConstants(cells*Model::nConstants);
        std::vector<double> initial(Model::nStates), unused(Model::nStates), states(cells*Model::nStates);
        Model::init(constants.data(),unused.data(),initial.data(),0);
        Model::configure(constants.data(),fixture,dt);
        for (int cell=0;cell<cells;++cell)
        {
            std::vector<double> cc(Model::nConstants);
            Model::init(cc.data(),unused.data(),initial.data(),Model::nativeTissues && fixture ? cell%3 : 0);
            Model::configure(cc.data(),fixture,dt);
            if (Model::nativeTissues && fixture && cell%4==3)
                for (int k=0;k<Model::nConstants;++k) cc[k]=0.4*cc[k]+0.6*constants[k];
            if (varied) Model::vary(initial.data(),cell,constants.data());
            for (int state=0;state<Model::nStates;++state) states[state*cells+cell]=initial[state];
            std::copy(cc.begin(),cc.end(),cellConstants.begin()+cell*Model::nConstants);
        }
        Buffer c(constants.size()),cc(cellConstants.size()),sa(states.size()),sb(states.size());
        Buffer ra(states.size()),rb(states.size()),rn(states.size());
        Buffer aa(cells*Model::nSupport),ab(cells*Model::nSupport);
        c.upload(constants);cc.upload(cellConstants);sa.upload(states);sb.upload(states);
        Foam::StimulusProtocol stimulus;
        stimulus.stimStart=0.004;stimulus.stimPeriodS1=1;stimulus.nStim1=1;
        stimulus.stimDuration=0.004;stimulus.stimAmplitude=1;
        const auto pod=Foam::stimulusIO::toPOD(stimulus);
        std::vector<double> hostSupport(cells*Model::nSupport);
        for (int outer=0;outer<12;++outer)
        {
            if (outer==6 || outer==10)
            {
                auto values=sa.download();
                for (int cell=0;cell<cells;++cell)
                {
                    if (outer==6) values[Model::voltage*cells+cell]+=Model::nativeTissues ? 0.03 : 3.0;
                    else Model::replaceState(values,cells,cell);
                }
                sa.upload(values);sb.upload(values);
            }
            if (outer==8)
            {
                Model::update(constants.data());
                for (int cell=0;cell<cells;++cell) Model::update(cellConstants.data()+cell*Model::nConstants);
                c.upload(constants);cc.upload(cellConstants);
            }
            ab.upload(std::vector<double>(ab.size,std::numeric_limits<double>::quiet_NaN()));
            std::fill(hostSupport.begin(),hostSupport.end(),std::numeric_limits<double>::quiet_NaN());
            for (int sub=0;sub<4;++sub)
            {
                const double t=(outer*4+sub)*dt;
                Model::cuda(false,t,c.data,cc.data,fixture,cells,sa.data,ra.data,aa.data,pod);
                Model::cuda(sub>0,t,c.data,cc.data,fixture,cells,sb.data,rb.data,ab.data,pod);
                maxRate=std::max(maxRate,compare(ra,rb,"CUDA RHS rates",exact));
                maxSupport=std::max(maxSupport,compare(aa,ab,"CUDA RHS support",exact));
                auto soa=sa.download();
                std::vector<double> hr(states.size()),fr(states.size()),fs(hostSupport.size());
                for (int cell=0;cell<cells;++cell)
                {
                    double* local=Model::nativeTissues && fixture ? cellConstants.data()+cell*Model::nConstants : constants.data();
                    Model::batch(sub>0,t,local,cells,cell,soa.data(),hr.data(),hostSupport.data(),pod);
                    Model::batch(false,t,local,cells,cell,soa.data(),fr.data(),fs.data(),pod);
                    std::vector<double> s(Model::nStates),r(Model::nStates,0),a(Model::nAlgebraics,0);
                    for (int state=0;state<Model::nStates;++state) s[state]=soa[state*cells+cell];
                    Model::scalar(t,local,r.data(),s.data(),a.data(),stimulus);
                    for (int state=0;state<Model::nStates;++state)
                    {
                        const double error=std::abs(r[state]-fr[state*cells+cell]);
                        if (!std::isfinite(r[state]) || error>1e-12*(1+std::abs(r[state])))
                            throw std::runtime_error(std::string(Model::name())+" scalar rate state="+std::to_string(state)+" t="+std::to_string(t));
                        maxHost=std::max(maxHost,error);
                    }
                    if (!std::isfinite(a[Model::scalarCurrent]) || std::abs(a[Model::scalarCurrent]-fs[Model::current*cells+cell])>1e-12*(1+std::abs(a[Model::scalarCurrent])))
                        throw std::runtime_error(std::string(Model::name())+" scalar current");
                }
                bool hostExact=true;
                maxHost=std::max(maxHost,compare(fr,hr,"host full/reuse rates",hostExact));
                compare(fs,hostSupport,"host full/reuse support",hostExact);
                compare(hr,rb.download(),"host/CUDA rates",hostExact);
                compare(hostSupport,ab.download(),"host/CUDA support",hostExact);
                if (sub==0)
                {
                    Model::cuda(false,t,c.data,cc.data,fixture,cells,sa.data,rn.data,nullptr,pod);
                    compare(ra,rn,"null support CUDA",hostExact);
                    std::vector<double> nullRates(states.size());
                    for (int cell=0;cell<cells;++cell)
                    {
                        const double* local=Model::nativeTissues && fixture ? cellConstants.data()+cell*Model::nConstants : constants.data();
                        Model::batch(false,t,local,cells,cell,soa.data(),nullRates.data(),nullptr,pod);
                    }
                    compare(fr,nullRates,"null support host",hostExact);
                }
                Model::advance(sa.data,ra.data,aa.data,dt,cells);
                Model::advance(sb.data,rb.data,ab.data,dt,cells);
                maxState=std::max(maxState,compare(sa,sb,"RL states",exact));
            }
            const double endpoint=(outer+1)*4*dt;
            Model::cuda(false,endpoint,c.data,cc.data,fixture,cells,sa.data,ra.data,aa.data,pod);
            Model::cuda(true,endpoint,c.data,cc.data,fixture,cells,sb.data,rb.data,ab.data,pod);
            maxRate=std::max(maxRate,compare(ra,rb,"endpoint rates",exact));
            maxSupport=std::max(maxSupport,compare(aa,ab,"endpoint support",exact));
            auto va=aa.download(),vb=ab.download();
            for (int cell=0;cell<cells;++cell) maxCurrent=std::max(maxCurrent,std::abs(va[Model::current*cells+cell]-vb[Model::current*cells+cell]));
        }
        ++cases;
    }
    std::cout<<"MODEL_VOLTAGE_REUSE_PASS model="<<Model::name()<<" cases="<<cases
        <<" maxRate="<<maxRate<<" maxSupport="<<maxSupport<<" maxState="<<maxState
        <<" maxCurrent="<<maxCurrent<<" maxHost="<<maxHost<<" exact="<<exact<<'\n';
}
} // namespace voltageReuseTest
