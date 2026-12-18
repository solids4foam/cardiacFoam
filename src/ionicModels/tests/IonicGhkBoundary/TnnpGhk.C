/*---------------------------------------------------------------------------*\
    TNNP 2004 zero-voltage calcium-current regression.
\*---------------------------------------------------------------------------*/
#include "TNNP_2004Batch.H"
#include "GhkBoundaryHarness.H"

namespace Foam
{
void launchTnnpBatchKernel(double,const double*,const double*,bool,int,
    double*,double*,double*,int,bool,StimulusProtocolPOD);
void launchTnnpRushLarsenStepKernel(double*,const double*,const double*,double,int,int,bool,int);
}

namespace
{
struct Model
{
    static constexpr int nConstants=NUM_CONSTANTS, nStates=NUM_STATES;
    static constexpr int nAlgebraics=NUM_ALGEBRAIC;
    static constexpr int nSupport=Foam::NUM_TNNP_BATCH_SUPPORT;
    static constexpr int voltage=V, current=Foam::TNNP_BATCH_SUPPORT_Iion_cm;
    static constexpr int scalarCurrent=Iion_cm, constantFixtures=2;
    static const char* name() { return "TNNP"; }
    static void init(double* c,double* r,double* s,int tissue)
    { TNNPinitConsts(c,r,s,tissue,Foam::dictionary::null); }
    static double rtOverF(const double* c) { return c[R]*c[::T]/c[F]; }
    static void vary(double* s,double scale)
    {
        s[d]=0.35; s[f]=0.7; s[fCa]=0.6;
        s[Ca_i]*=scale; s[Na_i]*=scale; s[K_i]/=scale;
    }
    static void scalar(double* c,double* r,double* s,double* a,bool solve,
        const Foam::StimulusProtocol& stimulus)
    {
        TNNPcomputeRates(0,c,r,s,a,solve,stimulus);
        TNNPcomputeVariables(0,c,r,s,a,solve,stimulus);
    }
    static void analytic(const double* c,const double* s,const double* a,const std::string& label)
    {
        const long double expected=static_cast<long double>(c[g_CaL])*s[d]*s[f]*s[fCa]
            *ghkBoundaryTest::reference(s[V],c[F],c[R],c[::T],2,s[Ca_i],0.341*c[Ca_o]);
        ghkBoundaryTest::near(a[i_CaL],expected,label+" analytic i_CaL");
    }
    static void extraScalar(double* c,const std::vector<double>& r,
        std::vector<double>& s,const std::vector<double>&,bool solve,
        const Foam::StimulusProtocol& stimulus,const std::string& label)
    {
        std::vector<double> rates(nStates,0), a(nAlgebraics,0);
        TNNPcomputeRates(0,c,rates.data(),s.data(),a.data(),solve,stimulus);
        analytic(c,s.data(),a.data(),label+" computeRates");
        ghkBoundaryTest::compare(rates,r,label+" scalar entry points");
    }
    static void batch(const double* c,int n,int cell,const double* s,double* r,
        double* a,bool solve,const Foam::StimulusProtocolPOD& stimulus)
    { Foam::TNNPComputeVariablesBatch(0,c,n,cell,cell+1,s,r,a,solve,stimulus); }
    static void cuda(const double* c,const double* cc,bool hetero,int n,double* s,
        double* r,double* a,bool solve,Foam::StimulusProtocolPOD stimulus)
    { Foam::launchTnnpBatchKernel(0,c,cc,hetero,n,s,r,a,0,solve,stimulus); }
    static void advance(double* s,const double* r,const double* a,double dt,int n,bool solve)
    { Foam::launchTnnpRushLarsenStepKernel(s,r,a,dt,n,nStates,solve,V); }
    static void hostAdvance(std::vector<double>& s,const std::vector<double>& r,
        const std::vector<double>& a,double dt,int n,bool solve)
    { ghkBoundaryTest::advance(s,r,a,dt,n,solve,V,{Xr1,Xr2,Xs,m,h,j,d,f,::s,::r}); }
};
}
void checkTnnpGhk(int backend) { ghkBoundaryTest::run<Model>(backend); }
