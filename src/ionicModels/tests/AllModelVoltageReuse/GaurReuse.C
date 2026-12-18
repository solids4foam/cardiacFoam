// Model bindings keep generated global enums in separate translation units.
#include "Gaur_2021Batch.H"
#include "FixedVoltageReuseHarness.H"
namespace Foam
{
void launchGaurBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchGaurFixedVoltageBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, int, bool, StimulusProtocolPOD);
void launchGaurRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace
{
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_GAUR_BATCH_SUPPORT,voltage=cell_v,current=Foam::GAUR_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,fixtures=2;
    static constexpr bool nativeTissues=false;
    static const char* name() { return "Gaur"; }
    static void init(double* c,double* r,double* s,int tissue)
    { GaurinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static void update(double* c) { c[AC_vhalf_d]+=0.5; }
    static void configure(double* c,int fixture,double dt)
    {
        (void)dt;
        if (fixture) update(c);
    }
    static void vary(double* s,int cell,const double*)
    {
        const double voltages[]={-85.0,-60.0,-40.0,-10.0,-9.0,-47.13,0.0,20.0,-1e-14,1e-14};
        s[voltage]=voltages[cell%(sizeof(voltages)/sizeof(voltages[0]))];
        const int gates[]={I_Na_m,I_Na_h,I_Na_j,INaL_ml,INaL_hl,ICaL_d,ICaL_fca,ICaL_ff,ICaL_fs,IKr_xr,IKs_xs1,IKs_xs2,CICR_Jrel1,CICR_Jrel2,ITo_aa};
        for (int gate:gates) s[gate]=std::min(0.99,std::max(1e-8,s[gate]*(1+0.002*(cell%7))));
        s[cass]*=1.0+0.005*(cell%5);
    }
    static void replaceState(std::vector<double>& s,int n,int cell)
    {
        s[I_Na_m*n+cell]=std::min(0.99,s[I_Na_m*n+cell]*1.03+1e-6);
        s[cass*n+cell]*=1.01;
    }
    static void cuda(bool reuse,double t,const double* c,const double* cc,int fixture,int n,
        double* s,double* r,double* a,Foam::StimulusProtocolPOD p)
    {
        (void)cc;(void)fixture;
        const auto launch=reuse ? Foam::launchGaurFixedVoltageBatchKernel : Foam::launchGaurBatchKernel;
        launch(t,c,nullptr,false,n,s,r,a,0,false,p);
    }
    static void batch(bool reuse,double t,const double* c,int n,int cell,const double* s,
        double* r,double* a,const Foam::StimulusProtocolPOD& p)
    {
        if (reuse) Foam::GaurComputeVariablesBatch<true>(t,c,n,cell,cell+1,s,r,a,false,p);
        else Foam::GaurComputeVariablesBatch(t,c,n,cell,cell+1,s,r,a,false,p);
    }
    static void scalar(double t,double* c,double* r,double* s,double* a,const Foam::StimulusProtocol& p)
    { GaurcomputeVariables(t,c,r,s,a,false,p); }
    static void advance(double* s,const double* r,const double* a,double dt,int n)
    { Foam::launchGaurRushLarsenStepKernel(s,r,a,dt,n,nStates,false,voltage); }
};
}
void checkGaurReuse() { voltageReuseTest::run<Model>(); }
