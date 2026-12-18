#include "Gaur_2021Batch.H"
#include "../IonicGhkBoundary/GhkBoundaryHarness.H"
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
    static void analytic(const double* c,const double* s,const double* a,const std::string& label)
    {
        using ghkBoundaryTest::near;
        const auto ref=[&](int z,double in,double outside)
        { return ghkBoundaryTest::reference(s[cell_v],c[AC_F],c[AC_R],c[AC_T],z,in,outside); };
        near(a[AV_PhiCaK],ref(1,0.75*s[kss],0.75*c[AC_ko]),label+" calcium-channel potassium");
        near(a[AV_PhiCaL],ref(2,s[cass],0.341*c[AC_cao]),label+" calcium-channel calcium");
        near(a[AV_PhiCaNa],ref(1,0.75*s[nass],0.75*c[AC_nao]),label+" calcium-channel sodium");
        near(a[AV_INab_INab],c[AC_PNab]*ref(1,s[nai],c[AC_nao]),label+" background sodium");
        near(a[AV_ICab_ICab],c[AC_PCab]*ref(2,s[cai],0.341*c[AC_cao]),label+" background calcium");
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
int checkGaurBoundaries()
{
    int failures=0;
    double constants[NUM_CONSTANTS],rates[NUM_STATES],states[NUM_STATES];
    Model::init(constants,rates,states,0);
    const double center=0;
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
        { std::cerr<<"REMAINING_BOUNDARY_FAIL model=Gaur backend="<<backend<<" "<<error.what()<<'\n';++failures; }
    }
    return failures;
}
