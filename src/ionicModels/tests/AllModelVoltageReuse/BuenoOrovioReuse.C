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
        BuenoOroviocomputeVariables(t,c,r,s,a,0,false,p);
        r[::u]=0;
    }
    static void advance(double* s,const double* r,const double* a,double dt,int n)
    { Foam::launchBuenoRushLarsenStepKernel(s,r,a,dt,n,nStates,false,voltage); }
};
}
void checkBuenoOrovioReuse() { voltageReuseTest::run<Model>(); }
