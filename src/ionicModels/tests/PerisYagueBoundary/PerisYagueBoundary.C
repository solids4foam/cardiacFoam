#include "PerisYague_2022Batch.H"
#include "../IonicGhkBoundary/GhkBoundaryHarness.H"
namespace Foam
{
void launchPerisYagueBatchKernel(double,const double*, const double*, bool,int,const double*,double*,double*,bool,StimulusProtocolPOD);
void launchPerisYagueRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace
{
// Independent reference evaluates expm1/tanh in long double, without the
// production helper, voltage nudges, constant-width limits or a series.
long double ratio(long double x) { return x==0 ? 1 : x/std::expm1(x); }
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_PERISYAGUE_BATCH_SUPPORT;
    static constexpr int voltage=membrane_V,current=Foam::PERISYAGUE_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,constantFixtures=1;
    static const char* name() { return "PerisYague"; }
    static void init(double*c,double*r,double*s,int tissue)
    { PerisYagueinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static double rtOverF(const double*c) { return c[AC_RTF]; }
    static void vary(double*s,double scale)
    { s[ina_m]=0.35;s[ikr_xr]=0.45;s[iks_xs]=0.25;s[ical_d]=0.4;s[ryr_w]=0.6;s[calcium_Cai]*=scale; }
    static void scalar(double*c,double*r,double*s,double*a,bool solve,const Foam::StimulusProtocol&p)
    { PerisYaguecomputeVariables(0,c,r,s,a,0,solve,p); }
    static void analytic(const double*,const double*s,const double*a,const std::string&label)
    {
        using ghkBoundaryTest::near;
        const long double v=s[membrane_V];
        const long double am=3.2L*ratio(-.1L*(v+static_cast<long double>(47.13)));
        const long double bm=.08L*std::exp(-v/11);
        // Steady states follow the published supplement (S24, S44); the rates set the time constants
        near(a[AV_ina_m_inf],1/(1+std::exp(-(v+43)/7.7L)),label+" sodium m infinity");
        near(a[AV_ina_m_tau],1.7L/(am+bm),label+" sodium m tau");
        const long double axr=.0003L*5*ratio(-(v+static_cast<long double>(14.1))/5);
        const long double bxr=7.3898e-5L*5.1237L*ratio((v-static_cast<long double>(3.3328))/5.1237L);
        near(a[AV_ikr_xr_inf],1/(1+std::exp(-(v-static_cast<long double>(4.445095))/9.33047L)),label+" xr infinity");
        near(a[AV_ikr_xr_tau],1/(axr+bxr),label+" xr tau");
        const long double dxs=v-static_cast<long double>(18.80816);
        const long double axs=4e-5L*17*ratio(-dxs/17),bxs=3.5e-5L*9*ratio(dxs/9);
        near(a[AV_iks_xs_tau],.5L/(axs+bxs),label+" xs tau");
        const long double dd=v+5;
        const long double td=dd==0 ? 1/(.035L*12.48L) : std::tanh(dd/12.48L)/(.035L*dd);
        near(a[AV_ical_d_tau],td,label+" calcium d tau");
        const long double dw=v-static_cast<long double>(7.9);
        near(a[AV_ryr_w_tau],6/(5*(ratio(-dw/5)+.3L*ratio(dw/5))),label+" release w tau");
    }
    static void extraScalar(double*,const std::vector<double>&,std::vector<double>&,
        const std::vector<double>&,bool,const Foam::StimulusProtocol&,const std::string&) {}
    static void batch(const double*c,int n,int cell,const double*s,double*r,double*a,bool solve,const Foam::StimulusProtocolPOD&p)
    { Foam::PerisYagueComputeVariablesBatch(0,c,n,cell,cell+1,s,r,a,solve,p); }
    static void cuda(const double*c,const double*,bool,int n,double*s,double*r,double*a,bool solve,Foam::StimulusProtocolPOD p)
    { Foam::launchPerisYagueBatchKernel(0,c,nullptr,false,n,s,r,a,solve,p); }
    static void advance(double*s,const double*r,const double*a,double dt,int n,bool solve)
    { Foam::launchPerisYagueRushLarsenStepKernel(s,r,a,dt,n,nStates,solve,voltage); }
    static void hostAdvance(std::vector<double>&s,const std::vector<double>&r,const std::vector<double>&a,double dt,int n,bool solve)
    { ghkBoundaryTest::advance(s,r,a,dt,n,solve,voltage,{ina_m,ina_h,ina_j,ikr_xr,iks_xs,ikur_ua,ikur_uif,ikur_uis,ical_d,ical_f,ical_fCa,iclca_qCa,ryr_u,ryr_v,ryr_w}); }
};
}
int main()
{
    std::vector<double> points={-5};
    for(const auto centerScale:std::vector<std::pair<double,double>>{{-47.13,10},{-14.1,5},{3.3328,5.1237},{18.80816,17},{18.80816,9},{-5,6.24},{7.9,5}})
    {
        const double center=centerScale.first,width=1e-4*centerScale.second;
        points.push_back(center);
        for(double direction:{-1.0,1.0})
        {
            points.push_back(std::nextafter(center,center+direction));
            for(double offset:{1e-14,1e-10,1e-8,1e-6})points.push_back(center+direction*offset);
            const double boundary=center+direction*width;
            points.insert(points.end(),{std::nextafter(boundary,-100.0),boundary,std::nextafter(boundary,100.0)});
        }
    }
    int failures=0;
    for(int backend=0;backend<3;++backend)
    {
        try { ghkBoundaryTest::run<Model>(backend,points); }
        catch(const std::exception&error)
        { std::cerr<<"PERISYAGUE_BOUNDARY_FAIL backend="<<backend<<" "<<error.what()<<'\n';++failures; }
    }
    std::cout<<"PERISYAGUE_BOUNDARY failures="<<failures<<'\n';
    return failures ? 1 : 0;
}
