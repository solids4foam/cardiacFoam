// Model bindings keep generated global enums in separate translation units.
#include "Stewart_2009Batch.H"
#include "FixedVoltageReuseHarness.H"
namespace Foam
{
void launchStewartBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, bool, StimulusProtocolPOD);
void launchStewartFixedVoltageBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, bool, StimulusProtocolPOD);
void launchStewartRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace
{
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_STEWART_BATCH_SUPPORT,voltage=membrane_V,current=Foam::STEWART_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,fixtures=2;
    static constexpr bool nativeTissues=false;
    static const char* name() { return "Stewart"; }
    static void init(double* c,double* r,double* s,int tissue)
    { StewartinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static void update(double* c) { c[AC_K_o]*=1.01; }
    static void configure(double* c,int fixture,double dt)
    {
        (void)dt;
        if (fixture) update(c);
    }
    static void vary(double* s,int cell,const double*)
    {
        const double voltages[]={-85.0,-60.0,-40.0,-10.0,-9.0,-47.13,0.0,20.0,15.0};
        s[voltage]=voltages[cell%(sizeof(voltages)/sizeof(voltages[0]))];
        const int gates[]={Ihyperpolarization_activated_current_y_gate_y,Irapid_time_dependent_potassium_current_Xr1_gate_Xr1,Irapid_time_dependent_potassium_current_Xr2_gate_Xr2,Islow_time_dependent_potassium_current_Xs_gate_Xs,Ifast_sodium_current_m_gate_m,Ifast_sodium_current_h_gate_h,Ifast_sodium_current_j_gate_j,IL_type_Ca_current_d_gate_d,IL_type_Ca_current_f_gate_f,IL_type_Ca_current_f2_gate_f2,IL_type_Ca_current_fCass_gate_fCass,Itransient_outward_current_s_gate_s,Itransient_outward_current_r_gate_r};
        for (int gate:gates) s[gate]=std::min(0.99,std::max(1e-8,s[gate]*(1+0.002*(cell%7))));
        s[Ca_ss]*=1.0+0.005*(cell%5);
    }
    static void replaceState(std::vector<double>& s,int n,int cell)
    {
        s[Ihyperpolarization_activated_current_y_gate_y*n+cell]=std::min(0.99,s[Ihyperpolarization_activated_current_y_gate_y*n+cell]*1.03+1e-6);
        s[Ca_ss*n+cell]*=1.01;
    }
    static void cuda(bool reuse,double t,const double* c,const double* cc,int fixture,int n,
        double* s,double* r,double* a,Foam::StimulusProtocolPOD p)
    {
        (void)cc;(void)fixture;
        const auto launch=reuse ? Foam::launchStewartFixedVoltageBatchKernel : Foam::launchStewartBatchKernel;
        launch(t,c,nullptr,false,n,s,r,a,false,p);
    }
    static void batch(bool reuse,double t,const double* c,int n,int cell,const double* s,
        double* r,double* a,const Foam::StimulusProtocolPOD& p)
    {
        if (reuse) Foam::StewartComputeVariablesBatch<true>(t,c,n,cell,cell+1,s,r,a,false,p);
        else Foam::StewartComputeVariablesBatch(t,c,n,cell,cell+1,s,r,a,false,p);
    }
    static void scalar(double t,double* c,double* r,double* s,double* a,const Foam::StimulusProtocol& p)
    { StewartcomputeVariables(t,c,r,s,a,0,false,p); }
    static void advance(double* s,const double* r,const double* a,double dt,int n)
    { Foam::launchStewartRushLarsenStepKernel(s,r,a,dt,n,nStates,false,voltage); }
};
}
void checkStewartReuse() { voltageReuseTest::run<Model>(); }
