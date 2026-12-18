#include "Gaur_2021Batch.H"
#include "Reference.H"
namespace Foam
{
void launchGaurBatchKernel(double,const double*, const double*, bool,int,const double*,double*,double*,int,bool,StimulusProtocolPOD);
void launchGaurRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace
{
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_GAUR_BATCH_SUPPORT;
    static constexpr int voltage=cell_v,current=Foam::GAUR_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,constantFixtures=1;
    static const char* name() { return "Gaur"; }
    static void init(double* c,double* r,double* s,int tissue)
    { GaurinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static double rtOverF(const double* c) { return c[AC_R]*c[AC_T]/c[AC_F]; }
    static void vary(double* s,double scale)
    { s[ICaL_d]=0.35;s[ICaL_ff]=0.7;s[ICaL_fs]=0.7; s[cass]*=scale; }
    static void scalar(double* c,double* r,double* s,double* a,bool solve,const Foam::StimulusProtocol& p)
    { GaurcomputeVariables(0,c,r,s,a,solve,p); }
    static void analytic(const double*,const double*s,const double*a,const std::string&label)
    {
        const long double voltage=s[cell_v];
        const long double alpha=3.2L*gateLimitTest::ratio(-.1L*(voltage+static_cast<long double>(47.13)));
        const long double beta=.08L*std::exp(-voltage/11);
        ghkBoundaryTest::near(a[AV_aml],alpha,label+" late sodium alpha");
        ghkBoundaryTest::near(a[AV_ml_inf],alpha/(alpha+beta),label+" late sodium infinity");
        ghkBoundaryTest::near(a[AV_tau_ml],1/(alpha+beta),label+" late sodium tau");
    }
    static void extraScalar(double*,const std::vector<double>&,std::vector<double>&,
        const std::vector<double>&,bool,const Foam::StimulusProtocol&,const std::string&) {}
    static void batch(const double* c,int n,int cell,const double* s,double* r,double* a,bool solve,const Foam::StimulusProtocolPOD& p)
    { Foam::GaurComputeVariablesBatch(0,c,n,cell,cell+1,s,r,a,solve,p); }
    static void cuda(const double* c,const double*,bool,int n,double* s,double* r,double* a,bool solve,Foam::StimulusProtocolPOD p)
    { Foam::launchGaurBatchKernel(0,c,nullptr,false,n,s,r,a,0,solve,p); }
    static void advance(double* s,const double* r,const double* a,double dt,int n,bool solve)
    { Foam::launchGaurRushLarsenStepKernel(s,r,a,dt,n,nStates,solve,voltage); }
    static void hostAdvance(std::vector<double>& s,const std::vector<double>& r,const std::vector<double>& a,double dt,int n,bool solve)
    { ghkBoundaryTest::advance(s,r,a,dt,n,solve,voltage,{I_Na_m,I_Na_h,I_Na_j,INaL_ml,INaL_hl,ICaL_d,ICaL_fca,ICaL_ff,ICaL_fs,IKr_xr,IKs_xs1,IKs_xs2,ITo_aa,CICR_Jrel1,CICR_Jrel2}); }
};
}
int checkGaurGateLimits(){return gateLimitTest::run<Model>(gateLimitTest::points({{-47.13,10}}));}
