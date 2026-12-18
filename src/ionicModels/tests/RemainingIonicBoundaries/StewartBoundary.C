#include "Stewart_2009Batch.H"
#include "../IonicGhkBoundary/GhkBoundaryHarness.H"
namespace Foam
{
void launchStewartBatchKernel(double,const double*, const double*, bool,int,const double*,double*,double*,bool,StimulusProtocolPOD);
void launchStewartRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace
{
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_STEWART_BATCH_SUPPORT;
    static constexpr int voltage=membrane_V,current=Foam::STEWART_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,constantFixtures=1;
    static const char* name() { return "Stewart"; }
    static void init(double* c,double* r,double* s,int tissue)
    { StewartinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static double rtOverF(const double* c) { return c[AC_R]*c[AC_T]/c[AC_F]; }
    static void vary(double* s,double scale)
    { s[IL_type_Ca_current_d_gate_d]=0.35;s[IL_type_Ca_current_f_gate_f]=0.7; s[Ca_ss]*=scale; }
    static void scalar(double* c,double* r,double* s,double* a,bool solve,const Foam::StimulusProtocol& p)
    { StewartcomputeVariables(0,c,r,s,a,0,solve,p); }
    static void analytic(const double* c,const double* s,const double* a,const std::string& label)
    {
        using ghkBoundaryTest::near;
        const double g=c[AC_g_CaL]*s[IL_type_Ca_current_d_gate_d]*s[IL_type_Ca_current_f_gate_f]
            *s[IL_type_Ca_current_f2_gate_f2]*s[IL_type_Ca_current_fCass_gate_fCass];
        near(a[AV_i_CaL],g*ghkBoundaryTest::reference(s[membrane_V]-15,c[AC_F],c[AC_R],c[AC_T],2,0.25*s[Ca_ss],c[AC_Ca_o]),label+" shifted calcium");
    }
    static void extraScalar(double*,const std::vector<double>&,std::vector<double>&,
        const std::vector<double>&,bool,const Foam::StimulusProtocol&,const std::string&) {}
    static void batch(const double* c,int n,int cell,const double* s,double* r,double* a,bool solve,const Foam::StimulusProtocolPOD& p)
    { Foam::StewartComputeVariablesBatch(0,c,n,cell,cell+1,s,r,a,solve,p); }
    static void cuda(const double* c,const double*,bool,int n,double* s,double* r,double* a,bool solve,Foam::StimulusProtocolPOD p)
    { Foam::launchStewartBatchKernel(0,c,nullptr,false,n,s,r,a,solve,p); }
    static void advance(double* s,const double* r,const double* a,double dt,int n,bool solve)
    { Foam::launchStewartRushLarsenStepKernel(s,r,a,dt,n,nStates,solve,voltage); }
    static void hostAdvance(std::vector<double>& s,const std::vector<double>& r,const std::vector<double>& a,double dt,int n,bool solve)
    { ghkBoundaryTest::advance(s,r,a,dt,n,solve,voltage,{Ihyperpolarization_activated_current_y_gate_y,Irapid_time_dependent_potassium_current_Xr1_gate_Xr1,Irapid_time_dependent_potassium_current_Xr2_gate_Xr2,Islow_time_dependent_potassium_current_Xs_gate_Xs,Ifast_sodium_current_m_gate_m,Ifast_sodium_current_h_gate_h,Ifast_sodium_current_j_gate_j,IL_type_Ca_current_d_gate_d,IL_type_Ca_current_f_gate_f,IL_type_Ca_current_f2_gate_f2,IL_type_Ca_current_fCass_gate_fCass,Itransient_outward_current_s_gate_s,Itransient_outward_current_r_gate_r}); }
};
}
int checkStewartBoundaries()
{
    int failures=0;
    double constants[NUM_CONSTANTS],rates[NUM_STATES],states[NUM_STATES];
    Model::init(constants,rates,states,0);
    const double center=15;
    const double width=1e-4*Model::rtOverF(constants);
    std::vector<double> points={center,std::nextafter(center,-100.0),std::nextafter(center,100.0),center-1e-14,center+1e-14,center-1e-10,center+1e-10};
    for (double scale:{-1.0,-0.5,0.5,1.0})
    {
        const double v=center+scale*width;
        points.insert(points.end(),{std::nextafter(v,-100.0),v,std::nextafter(v,100.0)});
    }
    for (int backend=0;backend<3;++backend)
    {
        try { ghkBoundaryTest::run<Model>(backend,points); }
        catch(const std::exception& error)
        { std::cerr<<"REMAINING_BOUNDARY_FAIL model=Stewart backend="<<backend<<" "<<error.what()<<'\n';++failures; }
    }
    return failures;
}
