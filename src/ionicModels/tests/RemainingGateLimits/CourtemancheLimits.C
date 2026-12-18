#include "Courtemanche_1998Batch.H"
#include "Reference.H"
namespace Foam {
void launchCourtemancheBatchKernel(double,const double*, const double*, bool,int,const double*,double*,double*,bool,StimulusProtocolPOD);
void launchCourtemancheRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace {
using gateLimitTest::ratio;
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_COURTEMANCHE_BATCH_SUPPORT;
    static constexpr int voltage=membrane_V,current=Foam::COURTEMANCHE_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,constantFixtures=1;
    static const char* name() { return "Courtemanche"; }
    static void init(double*c,double*r,double*s,int tissue)
    { CourtemancheinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static double rtOverF(const double*c) { return c[AC_RTF]; }
    static void vary(double*s,double scale)
    { s[ina_m]=0.35;s[ikr_xr]=0.45;s[iks_xs]=0.25;s[ical_d]=0.4;s[cajsr_w]=0.6;s[calcium_Cai]*=scale; }
    static void scalar(double*c,double*r,double*s,double*a,bool solve,const Foam::StimulusProtocol&p)
    { CourtemanchecomputeVariables(0,c,r,s,a,0,solve,p); }
    static void analytic(const double*,const double*s,const double*a,const std::string&label)
    {
        using ghkBoundaryTest::near;
        const long double v=s[membrane_V];
        const long double am=3.2L*ratio(-.1L*(v+static_cast<long double>(47.13)));
        const long double bm=.08L*std::exp(-v/11);
        near(a[AV_ina_m_inf],am/(am+bm),label+" sodium m infinity");
        near(a[AV_ina_m_tau],1/(am+bm),label+" sodium m tau");
        const long double axr=.0003L*5*ratio(-(v+static_cast<long double>(14.1))/5);
        const long double bxr=7.3898e-5L*5.1237L*ratio((v-static_cast<long double>(3.3328))/5.1237L);

        near(a[AV_ikr_xr_tau],1/(axr+bxr),label+" xr tau");
        const long double dxs=v-static_cast<long double>(19.9);
        const long double axs=4e-5L*17*ratio(-dxs/17),bxs=3.5e-5L*9*ratio(dxs/9);
        near(a[AV_iks_xs_tau],.5L/(axs+bxs),label+" xs tau");
        const long double dd=v+10;
        const long double td=dd==0 ? 1/(.035L*12.48L) : std::tanh(dd/12.48L)/(.035L*dd);
        near(a[AV_ical_d_tau],td,label+" calcium d tau");
        const long double dw=v-static_cast<long double>(7.9);
        near(a[AV_cajsr_w_tau],6/(5*(ratio(-dw/5)+.3L*ratio(dw/5))),label+" release w tau");
    }
    static void extraScalar(double*,const std::vector<double>&,std::vector<double>&,
        const std::vector<double>&,bool,const Foam::StimulusProtocol&,const std::string&) {}
    static void batch(const double*c,int n,int cell,const double*s,double*r,double*a,bool solve,const Foam::StimulusProtocolPOD&p)
    { Foam::CourtemancheComputeVariablesBatch(0,c,n,cell,cell+1,s,r,a,solve,p); }
    static void cuda(const double*c,const double*,bool,int n,double*s,double*r,double*a,bool solve,Foam::StimulusProtocolPOD p)
    { Foam::launchCourtemancheBatchKernel(0,c,nullptr,false,n,s,r,a,solve,p); }
    static void advance(double*s,const double*r,const double*a,double dt,int n,bool solve)
    { Foam::launchCourtemancheRushLarsenStepKernel(s,r,a,dt,n,nStates,solve,voltage); }
    static void hostAdvance(std::vector<double>&s,const std::vector<double>&r,const std::vector<double>&a,double dt,int n,bool solve)
    { ghkBoundaryTest::advance(s,r,a,dt,n,solve,voltage,{ina_m,ina_h,ina_j,ical_d,ical_f,ical_fCa,ito_oa,ito_oi,ikur_ua,ikur_ui,ikr_xr,iks_xs,cajsr_u,cajsr_v,cajsr_w}); }
};
}
int checkCourtemancheGateLimits(){return gateLimitTest::run<Model>(gateLimitTest::points({{-47.13,10},{-14.1,5},{3.3328,5.1237},{19.9,17},{19.9,9},{-10,6.24},{7.9,5}}));}
