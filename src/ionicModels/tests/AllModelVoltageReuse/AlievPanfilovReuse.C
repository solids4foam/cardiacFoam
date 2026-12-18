#include "AlievPanfilov_1996Batch.H"
#include "FixedVoltageReuseHarness.H"
namespace Foam
{
void launchAlievPanfilovBatchKernel(double,const double*, const double*, bool,int,const double*,double*,double*,bool,StimulusProtocolPOD);
}
void checkAlievPanfilovReuse()
{
    using namespace voltageReuseTest;
    int cases=0;
    for (int n:{1,257})
    for (bool solve:{false,true})
    {
        std::vector<double> c(NUM_CONSTANTS),r(NUM_STATES),s(NUM_STATES);
        AlievPanfilovinitConsts(c.data(),r.data(),s.data(),0,Foam::dictionary::null);
        std::vector<double> soa(n*NUM_STATES),rates(soa.size()),support(n*Foam::NUM_ALIEVPANFILOV_BATCH_SUPPORT);
        Foam::StimulusProtocol stimulus;
        const auto pod=Foam::stimulusIO::toPOD(stimulus);
        Buffer dc(c.size()),ds(soa.size()),dr(soa.size()),da(support.size());
        dc.upload(c);
        double previousTau=0;
        for (double recovery:{0.1,0.2})
        {
            for (int cell=0;cell<n;++cell)
            {
                soa[u*n+cell]=0.2;soa[recovery_r*n+cell]=recovery;
            }
            ds.upload(soa);
            Foam::launchAlievPanfilovBatchKernel(0,dc.data,nullptr,false,n,ds.data,dr.data,da.data,solve,pod);
            Foam::AlievPanfilovComputeVariablesBatch(0,c.data(),n,0,n,soa.data(),rates.data(),support.data(),solve,pod);
            bool exact=true;
            compare(rates,dr.download(),"Aliev host/CUDA rates",exact);
            compare(support,da.download(),"Aliev host/CUDA support",exact);
            const double tau=1/(c[AC_epsilon]+c[AC_mu1]*recovery/(c[AC_mu2]+0.2));
            if (std::abs(support[Foam::ALIEVPANFILOV_BATCH_SUPPORT_tau_recovery_r*n]-tau)>1e-12)
                throw std::runtime_error("Aliev recovery tau reference");
            if (previousTau && tau==previousTau) throw std::runtime_error("Aliev tau unexpectedly invariant");
            previousTau=tau;
            s[u]=0.2;s[recovery_r]=recovery;
            std::vector<double> algebraic(NUM_ALGEBRAIC);
            AlievPanfilovcomputeVariables(0,c.data(),r.data(),s.data(),algebraic.data(),0,solve,stimulus);
            for (int state=0;state<NUM_STATES;++state)
                if (std::abs(r[state]-rates[state*n])>1e-12*(1+std::abs(r[state])))
                    throw std::runtime_error("Aliev scalar rates");
            ++cases;
        }
    }
    std::cout<<"ALIEV_FULL_EVALUATION_PASS cases="<<cases<<" recovery_tau_changes_at_fixed_voltage=1\n";
}
