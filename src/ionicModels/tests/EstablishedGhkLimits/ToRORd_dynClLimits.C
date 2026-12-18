#include "ToRORd_dynCl_2020Batch.H"
#include "../IonicGhkBoundary/GhkBoundaryHarness.H"
namespace Foam {
void launchToRORd_dynClBatchKernel(double,const double*,const double*,bool,int,const double*,double*,double*,int,bool,StimulusProtocolPOD);
void launchToRORd_dynClRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace {
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_TORORD_DYNCL_BATCH_SUPPORT,voltage=V,current=Foam::TORORD_DYNCL_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,constantFixtures=2;
    static const char* name(){return "ToRORd_dynCl";}
    static void init(double*c,double*r,double*s,int tissue){ToRORd_dynClinitConsts(c,r,s,tissue+1,Foam::dictionary::null);}
    static double rtOverF(const double*c){return c[AC_R]*c[AC_T]/c[AC_F];}
    static void vary(double*s,double scale){s[Cai]*=scale;s[Cass]*=scale;}
    static void scalar(double*c,double*r,double*s,double*a,bool solve,const Foam::StimulusProtocol&p){ToRORd_dynClcomputeVariables(0,c,r,s,a,solve,p);}
    static void analytic(const double*c,const double*s,const double*a,const std::string&label)
    {
        using ghkBoundaryTest::near;
        const auto ref=[&](int z,double inside,double outside){return ghkBoundaryTest::reference(s[V],c[AC_F],c[AC_R],c[AC_T],z,inside,outside);};
        near(a[AV_PhiCaK_i],ref(1,a[AV_gamma_ki]*s[Ki],c[AC_gamma_ko]*c[AC_ko]),label+" K_i GHK");
        near(a[AV_PhiCaK_ss],ref(1,a[AV_gamma_kss]*s[Kss],c[AC_gamma_ko]*c[AC_ko]),label+" K_ss GHK");
        near(a[AV_PhiCaL_i],ref(2,a[AV_gamma_cai]*s[Cai],c[AC_gamma_cao]*c[AC_cao]),label+" L_i GHK");
        near(a[AV_PhiCaL_ss],ref(2,a[AV_gamma_cass]*s[Cass],c[AC_gamma_cao]*c[AC_cao]),label+" L_ss GHK");
        near(a[AV_PhiCaNa_i],ref(1,a[AV_gamma_nai]*s[Nai],c[AC_gamma_nao]*c[AC_nao]),label+" Na_i GHK");
        near(a[AV_PhiCaNa_ss],ref(1,a[AV_gamma_nass]*s[Nass],c[AC_gamma_nao]*c[AC_nao]),label+" Na_ss GHK");
        near(a[AV_ICab_ICab],c[AC_PCab]*ref(2,a[AV_gamma_cai]*s[Cai],c[AC_gamma_cao]*c[AC_cao]),label+" background calcium GHK");
        near(a[AV_INab_INab],c[AC_PNab]*ref(1,s[Nai],c[AC_nao]),label+" background sodium GHK");
    }
    static void extraScalar(double*,const std::vector<double>&,std::vector<double>&,const std::vector<double>&,bool,const Foam::StimulusProtocol&,const std::string&){}
    static void batch(const double*c,int n,int cell,const double*s,double*r,double*a,bool solve,const Foam::StimulusProtocolPOD&p){Foam::ToRORd_dynClComputeVariablesBatch(0,c,n,cell,cell+1,s,r,a,solve,p);}
    static void cuda(const double*c,const double*cc,bool mixed,int n,double*s,double*r,double*a,bool solve,Foam::StimulusProtocolPOD p){Foam::launchToRORd_dynClBatchKernel(0,c,cc,mixed,n,s,r,a,0,solve,p);}
    static void advance(double*s,const double*r,const double*a,double dt,int n,bool solve){Foam::launchToRORd_dynClRushLarsenStepKernel(s,r,a,dt,n,nStates,solve,voltage);}
    static void hostAdvance(std::vector<double>&s,const std::vector<double>&r,const std::vector<double>&a,double dt,int n,bool solve){ghkBoundaryTest::advance(s,r,a,dt,n,solve,voltage,{INa_m,INa_h,INa_j,INa_hp,INa_jp,INaL_mL,INaL_hL,INaL_hLp,Ito_a,Ito_iF,Ito_iS,Ito_ap,Ito_iFp,Ito_iSp,ICaL_d,ICaL_ff,ICaL_fs,ICaL_fcaf,ICaL_fcas,ICaL_jca,ICaL_ffp,ICaL_fcafp,IKs_xs1,IKs_xs2,Jrel_np,Jrel_p},
            {{IKr_C1,Foam::TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C1},{IKr_C2,Foam::TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C2},{IKr_C3,Foam::TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C3},{IKr_O,Foam::TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_O},{IKr_I,Foam::TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_I}});}
};
}
int checkToRORdGhkLimits()
{
    int failures=0;
    for(int backend=0;backend<3;++backend)
    {
        try { ghkBoundaryTest::run<Model>(backend,{-40,std::nextafter(-40.0,-100.0),std::nextafter(-40.0,100.0),31.4978,std::nextafter(31.4978,0.0),std::nextafter(31.4978,100.0)}); }
        catch(const std::exception&error){std::cerr<<"ESTABLISHED_GHK_FAIL model="<<Model::name()<<" backend="<<backend<<" "<<error.what()<<'\n';++failures;}
    }
    return failures;
}
