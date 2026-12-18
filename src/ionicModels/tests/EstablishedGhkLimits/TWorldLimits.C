#include "TWorld_2025Batch.H"
#include "../IonicGhkBoundary/GhkBoundaryHarness.H"
namespace Foam {
void launchTWorldBatchKernel(double,const double*,const double*,bool,int,double*,double*,double*,int,bool,StimulusProtocolPOD);
void launchTWorldRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}
namespace {
int sex=0;
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS,nStates=NUM_STATES,nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_TWORLD_BATCH_SUPPORT,voltage=v,current=Foam::TWORLD_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm,constantFixtures=2;
    static const char* name(){return "TWorld";}
    static void init(double*c,double*r,double*s,int tissue){TWorldinitConsts(c,r,s,tissue+1,sex,Foam::dictionary::null);}
    static double rtOverF(const double*c){return c[AC_R]*c[AC_T]/c[AC_F];}
    static void vary(double*s,double scale){s[cai]*=scale;s[casl]*=scale;}
    static void scalar(double*c,double*r,double*s,double*a,bool solve,const Foam::StimulusProtocol&p){TWorldcomputeVariables(0,c,r,s,a,solve,p);}
    static void analytic(const double*c,const double*s,const double*a,const std::string&label)
    {
        using ghkBoundaryTest::near;
        const auto ref=[&](int z,double inside,double outside){return ghkBoundaryTest::reference(s[v],c[AC_F],c[AC_R],c[AC_T],z,inside,outside);};
        near(a[AV_PhiCaK_i],ref(1,a[AV_gamma_ki]*s[ki],c[AC_gamma_ko]*c[AC_ko]),label+" K_i GHK");
        near(a[AV_PhiCaK_ss],ref(1,a[AV_gamma_kss]*s[ki],c[AC_gamma_ko]*c[AC_ko]),label+" K_ss GHK");
        near(a[AV_PhiCaL_i],ref(2,a[AV_gamma_cai]*s[cai],c[AC_gamma_cao]*c[AC_cao]),label+" L_i GHK");
        near(a[AV_PhiCaL_ss],ref(2,a[AV_gamma_cass]*s[casl],c[AC_gamma_cao]*c[AC_cao]),label+" L_ss GHK");
        near(a[AV_PhiCaNa_i],ref(1,a[AV_gamma_nai]*s[nai],c[AC_gamma_nao]*c[AC_nao]),label+" Na_i GHK");
        near(a[AV_PhiCaNa_ss],ref(1,a[AV_gamma_nass]*s[nasl],c[AC_gamma_nao]*c[AC_nao]),label+" Na_ss GHK");
    }
    static void extraScalar(double*,const std::vector<double>&,std::vector<double>&,const std::vector<double>&,bool,const Foam::StimulusProtocol&,const std::string&){}
    static void batch(const double*c,int n,int cell,const double*s,double*r,double*a,bool solve,const Foam::StimulusProtocolPOD&p)
    {
        if(a)Foam::TWorldComputeVariablesBatch(0,c,n,cell,cell+1,s,r,a,solve,p);
        else
        {
            // TWorld's production rates-only path still writes the current slot.
            // Its evaluator requires a valid buffer even when gate writes stop.
            static thread_local std::vector<double> scratch;
            scratch.resize(n*nSupport);
            Foam::TWorldComputeVariablesBatch<false>(0,c,n,cell,cell+1,s,r,scratch.data(),solve,p);
        }
    }
    static void cuda(const double*c,const double*cc,bool mixed,int n,double*s,double*r,double*a,bool solve,Foam::StimulusProtocolPOD p){Foam::launchTWorldBatchKernel(0,c,cc,mixed,n,s,r,a,0,solve,p);}
    static void advance(double*s,const double*r,const double*a,double dt,int n,bool solve){Foam::launchTWorldRushLarsenStepKernel(s,r,a,dt,n,nStates,solve,voltage);}
    static void hostAdvance(std::vector<double>&s,const std::vector<double>&r,const std::vector<double>&a,double dt,int n,bool solve){ghkBoundaryTest::advance(s,r,a,dt,n,solve,voltage,{camk_f_ICaL,camk_f_PLB,camk_f_RyR,m,m_P,h,h_P,hp,hp_P,j,j_P,jp,jp_P,mL,hL,hLp,d,ff,fs,fcaf,fcas,jca,ffp,fcafp,d_P,ff_P,fs_P,fcaf_P,fcas_P,fBPf,fcaBPf,xtos,xtos_p,xtof,xtof_p,ytos,ytos_p,ytof,ytof_p,xs_junc,xs_sl,jrel_icaldep_act,jrel_icaldep_f1,jrel_icaldep_f2},
            {{caj,Foam::TWORLD_BATCH_SUPPORT_dfdy_caj},{casl,Foam::TWORLD_BATCH_SUPPORT_dfdy_casl},{casr,Foam::TWORLD_BATCH_SUPPORT_dfdy_casr},{buffers_Csqn,Foam::TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn},{C0,Foam::TWORLD_BATCH_SUPPORT_dfdy_C0},{C1,Foam::TWORLD_BATCH_SUPPORT_dfdy_C1},{C2,Foam::TWORLD_BATCH_SUPPORT_dfdy_C2},{::O,Foam::TWORLD_BATCH_SUPPORT_dfdy_O},{::I,Foam::TWORLD_BATCH_SUPPORT_dfdy_I}},
            {{casr,buffers_Csqn,Foam::TWORLD_BATCH_SUPPORT_dfdy_casr,Foam::TWORLD_BATCH_SUPPORT_dfdy_casr_buffers_Csqn,Foam::TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn_casr,Foam::TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn}});}
};
}
int checkTWorldGhkLimits()
{
    int failures=0;
    for(sex=0;sex<3;++sex)
    for(int backend=0;backend<3;++backend)
    {
        try { ghkBoundaryTest::run<Model>(backend,{-40,std::nextafter(-40.0,-100.0),std::nextafter(-40.0,100.0),31.4978,std::nextafter(31.4978,0.0),std::nextafter(31.4978,100.0)}); }
        catch(const std::exception&error){std::cerr<<"ESTABLISHED_GHK_FAIL model="<<Model::name()<<" backend="<<backend<<" "<<error.what()<<'\n';++failures;}
    }
    return failures;
}
