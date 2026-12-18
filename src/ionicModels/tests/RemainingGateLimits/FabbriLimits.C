#include "Fabbri_2017Batch.H"
#include "Reference.H"
namespace Foam {
void launchFabbriBatchKernel(double,const double*, const double*, bool,int,const double*,double*,double*,bool,StimulusProtocolPOD);
void launchFabbriRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace {
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_FABBRI_BATCH_SUPPORT;
    static constexpr int voltage=membrane_V,current=Foam::FABBRI_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,constantFixtures=1;
    static const char* name(){return "Fabbri";}
    static void init(double*c,double*r,double*s,int tissue){FabbriinitConsts(c,r,s,tissue,Foam::dictionary::null);}
    static double rtOverF(const double*c){return c[AC_RTONF];}
    static void vary(double*s,double scale){s[ICaL_dL_gate_dL]=.35;s[ICaL_fL_gate_fL]=.7;s[ICaL_fCa_gate_fCa]=.6;s[ICaT_dT_gate_dT]=.3;s[ICaT_fT_gate_fT]=.5;s[Ca_sub]*=scale;}
    static void scalar(double*c,double*r,double*s,double*a,bool solve,const Foam::StimulusProtocol&p){FabbricomputeVariables(0,c,r,s,a,0,solve,p);}
    static void analytic(const double*c,const double*s,const double*a,const std::string&label)
    {
        using gateLimitTest::ratio;using ghkBoundaryTest::near;
        const long double v=a[AV_V],rtf=c[AC_RTONF];
        const long double alpha=.02839L*2.5L*ratio(-(v+static_cast<long double>(41.8))/2.5L)+.0849L*4.8L*ratio(-(v+static_cast<long double>(6.8))/4.8L);
        const long double beta=.01143L*2.5L*ratio((v+static_cast<long double>(1.8))/2.5L);
        near(a[AV_alpha_dL],alpha,label+" dL alpha");near(a[AV_beta_dL],beta,label+" dL beta");near(a[AV_tau_dL],1/(alpha+beta),label+" dL tau");
        const long double am=2000*ratio(-.1L*(v+41)),bm=8000*std::exp(-.056L*(v+66));
        near(a[AV_alpha_m],am,label+" sodium alpha");near(a[AV_tau_m],1000/(am+bm),label+" sodium tau");
        const long double shift=static_cast<long double>(c[AC_ACh_shift])+c[AC_i_f_y_gate_Iso_shift];
        const long double t1=(.36L/.066L)*ratio(.066L*(v+static_cast<long double>(148.8)-shift));
        const long double t2=.5L*ratio(-.2L*(v+static_cast<long double>(87.3)-shift));
        const long double ty=1000*(1/(t1+t2)-.054L);
        near(a[AV_tau_y],ty>1?ty:1,label+" funny-current tau");
        const long double gate=static_cast<long double>(s[ICaL_dL_gate_dL])*s[ICaL_fL_gate_fL]*s[ICaL_fCa_gate_fCa];
        const auto driving=[&](int z,long double inside,long double outside){const long double x=-z*v/rtf;return ratio(x)*(inside-outside*std::exp(x));};
        near(a[AV_i_siCa],c[AC_P_CaL]*driving(2,s[Ca_sub],c[AC_Cao])*gate,label+" calcium GHK");
        near(a[AV_i_siK],.000365L*c[AC_P_CaL]*driving(1,c[AC_Ki],c[AC_Ko])*gate,label+" potassium GHK");
        near(a[AV_i_siNa],1.85e-5L*c[AC_P_CaL]*driving(1,s[Na_i],c[AC_Nao])*gate,label+" sodium GHK");
        near(a[AV_i_CaT_i_CaT],c[AC_P_CaT]*driving(2,s[Ca_sub],c[AC_Cao])*s[ICaT_dT_gate_dT]*s[ICaT_fT_gate_fT],label+" T-type GHK");
    }
    static void extraScalar(double*,const std::vector<double>&,std::vector<double>&,const std::vector<double>&,bool,const Foam::StimulusProtocol&,const std::string&){}
    static void batch(const double*c,int n,int cell,const double*s,double*r,double*a,bool solve,const Foam::StimulusProtocolPOD&p){Foam::FabbriComputeVariablesBatch(0,c,n,cell,cell+1,s,r,a,solve,p);}
    static void cuda(const double*c,const double*,bool,int n,double*s,double*r,double*a,bool solve,Foam::StimulusProtocolPOD p){Foam::launchFabbriBatchKernel(0,c,nullptr,false,n,s,r,a,solve,p);}
    static void advance(double*s,const double*r,const double*a,double dt,int n,bool solve){Foam::launchFabbriRushLarsenStepKernel(s,r,a,dt,n,nStates,solve,voltage);}
    static void hostAdvance(std::vector<double>&s,const std::vector<double>&r,const std::vector<double>&a,double dt,int n,bool solve){ghkBoundaryTest::advance(s,r,a,dt,n,solve,voltage,{If_y_gate_y,INa_m_gate_m,INa_h_gate_h,ICaL_dL_gate_dL,ICaL_fL_gate_fL,ICaL_fCa_gate_fCa,ICaT_dT_gate_dT,ICaT_fT_gate_fT,IKur_rKur_gate_r_Kur,IKur_sKur_gate_s_Kur,Ito_q_gate_q,Ito_r_gate_r,IKr_pa_gate_paS,IKr_pa_gate_paF,IKr_pi_gate_piy,IKs_n_gate_n,IKACh_a_gate_a},
            {{Ca_i,Foam::FABBRI_BATCH_SUPPORT_dfdy_Ca_i},{Ca_sub,Foam::FABBRI_BATCH_SUPPORT_dfdy_Ca_sub}});}
};
}
int checkFabbriGateLimits()
{
    double c[NUM_CONSTANTS],r[NUM_STATES],s[NUM_STATES];Model::init(c,r,s,0);
    const double shift=c[AC_ACh_shift]+c[AC_i_f_y_gate_Iso_shift];
    return gateLimitTest::run<Model>(gateLimitTest::points({{-41.8,2.5},{-6.8,4.8},{-1.8,2.5},{-41,10},{-148.8+shift,1/.066},{-87.3+shift,5},{0,c[AC_RTONF]},{0,c[AC_RTONF]/2}}));
}
