// Model bindings keep generated global enums in separate translation units.
#include "Grandi_2011Batch.H"
#include "FixedVoltageReuseHarness.H"
namespace Foam
{
void launchGrandiBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, bool, StimulusProtocolPOD);
void launchGrandiFixedVoltageBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, bool, StimulusProtocolPOD);
void launchGrandiRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace
{
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_GRANDI_BATCH_SUPPORT,voltage=membrane_V,current=Foam::GRANDI_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,fixtures=2;
    static constexpr bool nativeTissues=false;
    static const char* name() { return "Grandi"; }
    static void init(double* c,double* r,double* s,int tissue)
    { GrandiinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static void update(double* c) { c[AC_ISO]+=0.05; }
    static void configure(double* c,int fixture,double dt)
    {
        (void)dt;
        if (fixture) update(c);
    }
    static void vary(double* s,int cell,const double*)
    {
        const double voltages[]={-85.0,-60.0,-40.0,-10.0,-9.0,-47.13,0.0,20.0};
        s[voltage]=voltages[cell%(sizeof(voltages)/sizeof(voltages[0]))];
        const int gates[]={Ikr_xr,Iks_xs,Ikur_ikur_r,Ikur_s,Ina_h,Ina_j,Ina_m,Inal_hl,Inal_ml,Ical_d,Ical_f,Ical_fCaB_jn,Ical_fCaB_sl,Ito_x,Ito_y};
        for (int gate:gates) s[gate]=std::min(0.99,std::max(1e-8,s[gate]*(1+0.002*(cell%7))));
        s[Ca_i]*=1.0+0.005*(cell%5);
    }
    static void replaceState(std::vector<double>& s,int n,int cell)
    {
        s[Ikr_xr*n+cell]=std::min(0.99,s[Ikr_xr*n+cell]*1.03+1e-6);
        s[Ca_i*n+cell]*=1.01;
    }
    static void cuda(bool reuse,double t,const double* c,const double* cc,int fixture,int n,
        double* s,double* r,double* a,Foam::StimulusProtocolPOD p)
    {
        (void)cc;(void)fixture;
        const auto launch=reuse ? Foam::launchGrandiFixedVoltageBatchKernel : Foam::launchGrandiBatchKernel;
        launch(t,c,nullptr,false,n,s,r,a,false,p);
    }
    static void batch(bool reuse,double t,const double* c,int n,int cell,const double* s,
        double* r,double* a,const Foam::StimulusProtocolPOD& p)
    {
        if (reuse) Foam::GrandiComputeVariablesBatch<true>(t,c,n,cell,cell+1,s,r,a,false,p);
        else Foam::GrandiComputeVariablesBatch(t,c,n,cell,cell+1,s,r,a,false,p);
    }
    static void scalar(double t,double* c,double* r,double* s,double* a,const Foam::StimulusProtocol& p)
    { GrandicomputeVariables(t,c,r,s,a,0,false,p); }
    static void advance(double* s,const double* r,const double* a,double dt,int n)
    { Foam::launchGrandiRushLarsenStepKernel(s,r,a,dt,n,nStates,false,voltage); }
};
}
void checkGrandiReuse() { voltageReuseTest::run<Model>(); }
