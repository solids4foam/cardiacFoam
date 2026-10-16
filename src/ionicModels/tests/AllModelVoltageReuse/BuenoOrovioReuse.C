// Model bindings keep generated global enums in separate translation units.
#include "BuenoOrovio_2008.H"
#include "BuenoOrovio_2008Batch.H"
#include "FixedVoltageReuseHarness.H"
namespace Foam
{
void launchBuenoBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchBuenoFixedVoltageBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchBuenoRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace
{
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_BO_BATCH_SUPPORT,voltage=u,current=Foam::BO_BATCH_SUPPORT_Iion;
    static constexpr int scalarCurrent=Jion,fixtures=2;
    static constexpr bool nativeTissues=true;
    static const char* name() { return "BuenoOrovio"; }
    static void init(double* c,double* r,double* s,int tissue)
    { BuenoOrovioinitConsts(c,r,s,tissue+1,Foam::dictionary::null); }
    static void update(double* c) { c[tauW1Minus]*=1.01; }
    static void configure(double* c,int fixture,double dt)
    {
        (void)dt;
        (void)c;(void)fixture;(void)dt;
    }
    static void vary(double* s,int cell,const double*)
    {
        const double voltages[]={0.0,0.1,0.2,0.3,0.6,1.0};
        s[voltage]=voltages[cell%(sizeof(voltages)/sizeof(voltages[0]))];
        const int gates[]={::v,::w,::s};
        for (int gate:gates) s[gate]=std::min(0.99,std::max(1e-8,s[gate]*(1+0.002*(cell%7))));

    }
    static void replaceState(std::vector<double>& s,int n,int cell)
    {
        s[v*n+cell]=std::min(0.99,s[v*n+cell]*1.03+1e-6);

    }
    static void cuda(bool reuse,double t,const double* c,const double* cc,int fixture,int n,
        double* s,double* r,double* a,Foam::StimulusProtocolPOD p)
    {
        (void)cc;(void)fixture;
        const auto launch=reuse ? Foam::launchBuenoFixedVoltageBatchKernel : Foam::launchBuenoBatchKernel;
        launch(t,c,cc,fixture!=0,n,s,r,a,0,false,p);
    }
    static void batch(bool reuse,double t,const double* c,int n,int cell,const double* s,
        double* r,double* a,const Foam::StimulusProtocolPOD& p)
    {
        if (reuse) Foam::BuenoOrovioComputeVariablesBatch<true>(t,c,n,cell,cell+1,s,r,a,false,p);
        else Foam::BuenoOrovioComputeVariablesBatch(t,c,n,cell,cell+1,s,r,a,false,p);
    }
    static void scalar(double t,double* c,double* r,double* s,double* a,const Foam::StimulusProtocol& p)
    {
        // The existing batched model explicitly smooths the scalar model's
        // sharp switches. Use the original scalar rate form with that switch,
        // independently of the batch evaluator's effective tau/steady form.
        const auto h=[](double x) { return 0.5*(1+std::tanh(x/1e-4)); };
        const double hv=h(s[::u]-c[thetaV]),hw=h(s[::u]-c[thetaW]);
        const double hvm=h(s[::u]-c[thetaVMinus]),ho=h(s[::u]-c[thetaO]);
        const double tv=(1-hvm)*c[tauV1Minus]+hvm*c[tauV2Minus];
        const double tw=c[tauW1Minus]+(c[tauW2Minus]-c[tauW1Minus])
            *(1+std::tanh(c[kWMinus]*(s[::u]-c[uWMinus])))/2;
        const double ts=(1-hw)*c[tauS1]+hw*c[tauS2];
        const double vi=h(c[thetaVMinus]-s[::u]);
        const double wi=(1-ho)*(1-s[::u]/c[tauWInfty])+ho*c[wInftyStar];
        r[::v]=(1-hv)*(vi-s[::v])/tv-hv*s[::v]/c[tauVPlus];
        r[::w]=(1-hw)*(wi-s[::w])/tw-hw*s[::w]/c[tauWPlus];
        r[::s]=((1+std::tanh(c[kS]*(s[::u]-c[uS])))/2-s[::s])/ts;
        r[::u]=0;
        const double to=(1-ho)*c[tauO1]+ho*c[tauO2];
        const double tso=c[tauSo1]+(c[tauSo2]-c[tauSo1])
            *(1+std::tanh(c[kSo]*(s[::u]-c[uSo])))/2;
        a[Jion]=-s[::v]*hv*(s[::u]-c[thetaV])*(c[uU]-s[::u])/c[tauFi]
            +(s[::u]-c[uO])*(1-hw)/to+hw/tso-hw*s[::w]*s[::s]/c[tauSi];
        // Require the actual sharp scalar model too wherever all switches are
        // exactly saturated. At thresholds the two existing models differ.
        if ((hv==0 || hv==1) && (hw==0 || hw==1) && (hvm==0 || hvm==1)
            && (ho==0 || ho==1) && (vi==0 || vi==1))
        {
            double sr[NUM_STATES]={},sa[NUM_ALGEBRAIC]={};
            BuenoOroviocomputeVariables(t,c,sr,s,sa,0,false,p);
            for (int k=0;k<NUM_STATES;++k)
                if (std::abs(sr[k]-r[k])>1e-12*(1+std::abs(sr[k])))
                    throw std::runtime_error("Bueno sharp/smoothed scalar away from switches");
            if (std::abs(sa[Jion]-a[Jion])>1e-12*(1+std::abs(sa[Jion])))
                throw std::runtime_error("Bueno scalar current away from switches");
        }
    }
    static void advance(double* s,const double* r,const double* a,double dt,int n)
    { Foam::launchBuenoRushLarsenStepKernel(s,r,a,dt,n,nStates,false,voltage); }
};
}
void checkBuenoOrovioReuse() { voltageReuseTest::run<Model>(); }
