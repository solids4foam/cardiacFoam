// Model bindings keep generated global enums in separate translation units.
#include "PerisYague_2022Batch.H"
#include "FixedVoltageReuseHarness.H"
namespace Foam
{
void launchPerisYagueBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, bool, StimulusProtocolPOD);
void launchPerisYagueFixedVoltageBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, bool, StimulusProtocolPOD);
void launchPerisYagueRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace
{
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_PERISYAGUE_BATCH_SUPPORT,voltage=membrane_V,current=Foam::PERISYAGUE_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,fixtures=2;
    static constexpr bool nativeTissues=false;
    static const char* name() { return "PerisYague"; }
    static void init(double* c,double* r,double* s,int tissue)
    { PerisYagueinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static void update(double* c) { c[AC_KQ10]*=1.01; }
    static void configure(double* c,int fixture,double dt)
    {
        (void)dt;
        if (fixture) update(c);
    }
    static void vary(double* s,int cell,const double*)
    {
        const double voltages[]={-85.0,-60.0,-40.0,-10.0,-9.0,-47.13,0.0,20.0};
        s[voltage]=voltages[cell%(sizeof(voltages)/sizeof(voltages[0]))];
        const int gates[]={ina_m,ina_h,ina_j,ikr_xr,iks_xs,ikur_ua,ikur_uif,ikur_uis,ical_d,ical_f,ical_fCa,iclca_qCa,ryr_u,ryr_w,ryr_v};
        for (int gate:gates) s[gate]=std::min(0.99,std::max(1e-8,s[gate]*(1+0.002*(cell%7))));
        s[calcium_Cai]*=1.0+0.005*(cell%5);
    }
    static void replaceState(std::vector<double>& s,int n,int cell)
    {
        s[ina_m*n+cell]=std::min(0.99,s[ina_m*n+cell]*1.03+1e-6);
        s[calcium_Cai*n+cell]*=1.01;
    }
    static void cuda(bool reuse,double t,const double* c,const double* cc,int fixture,int n,
        double* s,double* r,double* a,Foam::StimulusProtocolPOD p)
    {
        (void)cc;(void)fixture;
        const auto launch=reuse ? Foam::launchPerisYagueFixedVoltageBatchKernel : Foam::launchPerisYagueBatchKernel;
        launch(t,c,nullptr,false,n,s,r,a,false,p);
    }
    static void batch(bool reuse,double t,const double* c,int n,int cell,const double* s,
        double* r,double* a,const Foam::StimulusProtocolPOD& p)
    {
        if (reuse) Foam::PerisYagueComputeVariablesBatch<true>(t,c,n,cell,cell+1,s,r,a,false,p);
        else Foam::PerisYagueComputeVariablesBatch(t,c,n,cell,cell+1,s,r,a,false,p);
    }
    static void scalar(double t,double* c,double* r,double* s,double* a,const Foam::StimulusProtocol& p)
    { PerisYaguecomputeVariables(t,c,r,s,a,0,false,p); }
    static void advance(double* s,const double* r,const double* a,double dt,int n)
    { Foam::launchPerisYagueRushLarsenStepKernel(s,r,a,dt,n,nStates,false,voltage); }
};
}
void checkPerisYagueReuse() { voltageReuseTest::run<Model>(); }
