/*---------------------------------------------------------------------------*\
    Trovato 2020 zero-voltage GHK driving-force and leak regressions.
\*---------------------------------------------------------------------------*/
#include "Trovato_2020Batch.H"
#include "GhkBoundaryHarness.H"

namespace Foam
{
void launchTrovatoBatchKernel(double,const double*, const double*, bool,int,const double*,double*,double*,bool,StimulusProtocolPOD);
void launchTrovatoRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}

namespace
{
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS, nStates=NUM_STATES;
    static constexpr int nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_TROVATO_BATCH_SUPPORT;
    static constexpr int voltage=membrane_v, current=Foam::TROVATO_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm, constantFixtures=1;
    static const char* name() { return "Trovato"; }
    static void init(double* c,double* r,double* s,int tissue)
    { TrovatoinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static double rtOverF(const double* c) { return c[AC_R]*c[AC_T]/c[AC_F]; }
    static void vary(double* s,double scale)
    {
        s[ICaL_d]=0.35; s[ICaL_ff]=0.7; s[ICaL_fs]=0.6;
        for (int state : {Cai,Casl,Cass,Nai,Nasl,Nass}) s[state]*=scale;
        for (int state : {Ki,Ksl,Kss}) s[state]/=scale;
    }
    static void scalar(double* c,double* r,double* s,double* a,bool solve,
        const Foam::StimulusProtocol& stimulus)
    { TrovatocomputeVariables(0,c,r,s,a,0,solve,stimulus); }
    static void analytic(const double* c,const double* s,const double* a,const std::string& label)
    {
        using ghkBoundaryTest::near;
        const auto ref=[&](int z,double inside,double outside)
        { return ghkBoundaryTest::reference(s[membrane_v],c[AC_F],c[AC_R],c[AC_T],z,inside,outside); };
        near(a[AV_PhiCaK],ref(1,0.75*s[Kss],0.75*c[AC_ko]),label+" analytic PhiCaK");
        near(a[AV_PhiCaL],ref(2,s[Cass],0.341*c[AC_cao]),label+" analytic PhiCaL");
        near(a[AV_PhiCaNa],ref(1,0.75*s[Nass],0.75*c[AC_nao]),label+" analytic PhiCaNa");
        near(a[AV_ICab_ICab],c[AC_PCab]*ref(2,s[Casl],0.341*c[AC_cao]),label+" analytic ICab");
        near(a[AV_INab_INab],c[AC_PNab]*ref(1,s[Nasl],c[AC_nao]),label+" analytic INab");
    }
    static void extraScalar(double*,const std::vector<double>&,std::vector<double>&,
        const std::vector<double>&,bool,const Foam::StimulusProtocol&,const std::string&) {}
    static void batch(const double* c,int n,int cell,const double* s,double* r,
        double* a,bool solve,const Foam::StimulusProtocolPOD& stimulus)
    { Foam::TrovatoComputeVariablesBatch(0,c,n,cell,cell+1,s,r,a,solve,stimulus); }
    static void cuda(const double* c,const double*,bool,int n,double* s,
        double* r,double* a,bool solve,Foam::StimulusProtocolPOD stimulus)
    { Foam::launchTrovatoBatchKernel(0,c,nullptr,false,n,s,r,a,solve,stimulus); }
    static void advance(double* s,const double* r,const double* a,double dt,int n,bool solve)
    { Foam::launchTrovatoRushLarsenStepKernel(s,r,a,dt,n,nStates,solve,membrane_v); }
    static void hostAdvance(std::vector<double>& s,const std::vector<double>& r,
        const std::vector<double>& a,double dt,int n,bool solve)
    {
        ghkBoundaryTest::advance(s,r,a,dt,n,solve,membrane_v,
            {ICaT_b,ICaT_g,IK1_xk1,IKr_xrf,IKr_xrs,IKs_xs1,IKs_xs2,
             INa_hf,INa_hs,INa_hsp,INa_m,INa_j,INa_jp,If_y,Ito_a,Ito_i1,Ito_i2,
             INaL_hL,INaL_mL,INaL_hLp,ICaL_d,ICaL_ff,ICaL_fs,ICaL_fcaf,
             ICaL_fcafp,ICaL_fcas,ICaL_ffp,ICaL_jca,ryr_Jrel1,ryr_Jrel2});
    }
};
}
void checkTrovatoGhk(int backend) { ghkBoundaryTest::run<Model>(backend); }
