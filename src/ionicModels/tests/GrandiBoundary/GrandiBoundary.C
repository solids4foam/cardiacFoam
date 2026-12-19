/*---------------------------------------------------------------------------*\
    Grandi 2020 zero-voltage GHK driving-force and leak regressions.
\*---------------------------------------------------------------------------*/
#include "Grandi_2011Batch.H"
#include "../IonicGhkBoundary/GhkBoundaryHarness.H"

namespace Foam
{
void launchGrandiBatchKernel(double,const double*, const double*, bool,int,const double*,double*,double*,bool,StimulusProtocolPOD);
void launchGrandiRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}

namespace
{
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS, nStates=NUM_STATES;
    static constexpr int nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_GRANDI_BATCH_SUPPORT;
    static constexpr int voltage=membrane_V, current=Foam::GRANDI_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm, constantFixtures=1;
    static const char* name() { return "Grandi"; }
    static void init(double* c,double* r,double* s,int tissue)
    { GrandiinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static double rtOverF(const double* c) { return 1/c[AC_FRT]; }
    static void vary(double* s,double scale)
    {
        s[Ical_d]=0.35; s[Ical_f]=0.7;
        for (int state : {Ca_i,Ca_jn,Ca_sl,Na_i,Na_jn,Na_sl}) s[state]*=scale;
    }
    static void scalar(double* c,double* r,double* s,double* a,bool solve,
        const Foam::StimulusProtocol& stimulus)
    { GrandicomputeVariables(0,c,r,s,a,0,solve,stimulus); }
    static void analytic(const double* c,const double* s,const double* a,const std::string& label)
    {
        using ghkBoundaryTest::near;
        const auto ref=[&](int z,double inside,double outside)
        { return ghkBoundaryTest::reference(s[membrane_V],c[AC_F],c[AC_F]/c[AC_FRT],1,z,inside,outside); };
        near(a[AV_ibarca_jn],c[AC_pCa]*c[AC_f_conducting]*ref(2,0.341*s[Ca_jn],0.341*c[AC_Ca_o]),label+" calcium jn");
        near(a[AV_ibarca_sl],c[AC_pCa]*c[AC_f_conducting]*ref(2,0.341*s[Ca_sl],0.341*c[AC_Ca_o]),label+" calcium sl");
        near(a[AV_ibark],c[AC_pK]*c[AC_f_conducting]*ref(1,0.75*s[K_i],0.75*c[AC_K_o]),label+" potassium");
        near(a[AV_ibarna_jn],c[AC_pNa]*c[AC_f_conducting]*ref(1,0.75*s[Na_jn],0.75*c[AC_Na_o]),label+" sodium jn");
        near(a[AV_ibarna_sl],c[AC_pNa]*c[AC_f_conducting]*ref(1,0.75*s[Na_sl],0.75*c[AC_Na_o]),label+" sodium sl");
        const long double x=-0.1L*(static_cast<long double>(s[membrane_V])+47.13);
        near(a[AV_inal_ml_a],3.2L*(x==0 ? 1 : x/std::expm1(x)),label+" late sodium alpha");
        const long double y=-(static_cast<long double>(s[membrane_V])+3*c[AC_ISO]+9)/6;
        const long double limit=y==0 ? 1 : std::expm1(y)/y;
        near(a[AV_ical_d_tau],a[AV_ical_d_inf]*limit/0.21L,label+" calcium activation tau");
    }
    static void extraScalar(double*,const std::vector<double>&,std::vector<double>&,
        const std::vector<double>&,bool,const Foam::StimulusProtocol&,const std::string&) {}
    static void batch(const double* c,int n,int cell,const double* s,double* r,
        double* a,bool solve,const Foam::StimulusProtocolPOD& stimulus)
    { Foam::GrandiComputeVariablesBatch(0,c,n,cell,cell+1,s,r,a,solve,stimulus); }
    static void cuda(const double* c,const double*,bool,int n,double* s,
        double* r,double* a,bool solve,Foam::StimulusProtocolPOD stimulus)
    { Foam::launchGrandiBatchKernel(0,c,nullptr,false,n,s,r,a,solve,stimulus); }
    static void advance(double* s,const double* r,const double* a,double dt,int n,bool solve)
    { Foam::launchGrandiRushLarsenStepKernel(s,r,a,dt,n,nStates,solve,membrane_V); }
    static void hostAdvance(std::vector<double>& s,const std::vector<double>& r,
        const std::vector<double>& a,double dt,int n,bool solve)
    {
        ghkBoundaryTest::advance(s,r,a,dt,n,solve,membrane_V,
            {Ikr_xr,Iks_xs,Ikur_ikur_r,Ikur_s,Ina_h,Ina_j,Ina_m,Inal_hl,Inal_ml,
             Ical_d,Ical_f,Ical_fCaB_jn,Ical_fCaB_sl,Ito_x,Ito_y},
            {{Ca_jn,Foam::GRANDI_BATCH_SUPPORT_dfdy_Ca_jn},{Ca_sl,Foam::GRANDI_BATCH_SUPPORT_dfdy_Ca_sl},{Ca_sr,Foam::GRANDI_BATCH_SUPPORT_dfdy_Ca_sr},{Csqn,Foam::GRANDI_BATCH_SUPPORT_dfdy_Csqn}},
            {{Ca_sr,Csqn,Foam::GRANDI_BATCH_SUPPORT_dfdy_Ca_sr,Foam::GRANDI_BATCH_SUPPORT_dfdy_Ca_sr_Csqn,Foam::GRANDI_BATCH_SUPPORT_dfdy_Csqn_Ca_sr,Foam::GRANDI_BATCH_SUPPORT_dfdy_Csqn}});
    }
};
}
int main()
{
    int failures=0;
    // Probe each independent removable limit before ordinary/zero voltage.
    for (double center : {-47.13,-9.0,0.0})
    for (int backend=0;backend<3;++backend)
    {
        const std::vector<double> points={center,std::nextafter(center,-100.0),
            std::nextafter(center,100.0),center-1e-10,center+1e-10};
        try { ghkBoundaryTest::run<Model>(backend,points); }
        catch (const std::exception& e)
        {
            std::cerr << "GRANDI_BOUNDARY_FAIL center=" << center << " backend=" << backend
                << ' ' << e.what() << '\n'; ++failures;
        }
    }
    if (failures) return 1;
    std::cout << "GRANDI_BOUNDARY_PASS\n";
}
