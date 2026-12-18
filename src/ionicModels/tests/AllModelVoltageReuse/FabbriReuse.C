// Model bindings keep generated global enums in separate translation units.
#include "Fabbri_2017Batch.H"
#include "FixedVoltageReuseHarness.H"
namespace Foam
{
void launchFabbriBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, bool, StimulusProtocolPOD);
void launchFabbriFixedVoltageBatchKernel(double, const double*, const double*, bool, int, const double*, double*, double*, bool, StimulusProtocolPOD);
void launchFabbriRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace
{
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_FABBRI_BATCH_SUPPORT,voltage=membrane_V,current=Foam::FABBRI_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,fixtures=3;
    static constexpr bool nativeTissues=false;
    static const char* name() { return "Fabbri"; }
    static void init(double* c,double* r,double* s,int tissue)
    { FabbriinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static void update(double* c) { c[AC_alpha_a]+=0.01; }
    static void configure(double* c,int fixture,double dt)
    {
        (void)dt;
        if (fixture) update(c);
        c[AC_clamp_mode]=fixture==2 ? 1.0 : 0.0;
        c[AC_t_holding]=8*dt;c[AC_t_test]=8*dt;c[AC_V_holding]=-80;c[AC_V_test]=-35;
    }
    static void vary(double* s,int cell,const double*)
    {
        const double voltages[]={-85.0,-60.0,-40.0,-10.0,-9.0,-47.13,0.0,20.0};
        s[voltage]=voltages[cell%(sizeof(voltages)/sizeof(voltages[0]))];
        const int gates[]={If_y_gate_y,INa_m_gate_m,INa_h_gate_h,ICaL_dL_gate_dL,ICaL_fL_gate_fL,ICaL_fCa_gate_fCa,ICaT_dT_gate_dT,ICaT_fT_gate_fT,IKur_rKur_gate_r_Kur,IKur_sKur_gate_s_Kur,Ito_q_gate_q,Ito_r_gate_r,IKr_pa_gate_paS,IKr_pa_gate_paF,IKr_pi_gate_piy,IKs_n_gate_n,IKACh_a_gate_a};
        for (int gate:gates) s[gate]=std::min(0.99,std::max(1e-8,s[gate]*(1+0.002*(cell%7))));
        s[Ca_sub]*=1.0+0.005*(cell%5);
    }
    static void replaceState(std::vector<double>& s,int n,int cell)
    {
        s[If_y_gate_y*n+cell]=std::min(0.99,s[If_y_gate_y*n+cell]*1.03+1e-6);
        s[Ca_sub*n+cell]*=1.01;
    }
    static void cuda(bool reuse,double t,const double* c,const double* cc,int fixture,int n,
        double* s,double* r,double* a,Foam::StimulusProtocolPOD p)
    {
        (void)cc;(void)fixture;
        const auto launch=reuse ? Foam::launchFabbriFixedVoltageBatchKernel : Foam::launchFabbriBatchKernel;
        launch(t,c,nullptr,false,n,s,r,a,false,p);
    }
    static void batch(bool reuse,double t,const double* c,int n,int cell,const double* s,
        double* r,double* a,const Foam::StimulusProtocolPOD& p)
    {
        if (reuse) Foam::FabbriComputeVariablesBatch<true>(t,c,n,cell,cell+1,s,r,a,false,p);
        else Foam::FabbriComputeVariablesBatch(t,c,n,cell,cell+1,s,r,a,false,p);
    }
    static void scalar(double t,double* c,double* r,double* s,double* a,const Foam::StimulusProtocol& p)
    { FabbricomputeVariables(t,c,r,s,a,0,false,p); }
    static void advance(double* s,const double* r,const double* a,double dt,int n)
    { Foam::launchFabbriRushLarsenStepKernel(s,r,a,dt,n,nStates,false,voltage); }
};
}
void checkFabbriReuse() { voltageReuseTest::run<Model>(); }
