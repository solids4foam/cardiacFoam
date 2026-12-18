/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.
\*---------------------------------------------------------------------------*/
#include "Trovato_2020Batch.H"
#include "StimulusOrderingHarness.H"

namespace Foam
{
void launchTrovatoBatchKernel(double, const double*, const double*, bool, int,
    const double*, double*, double*, bool, StimulusProtocolPOD);
}

namespace
{
struct Model
{
    static constexpr int nStates = NUM_STATES;
    static constexpr int nConstants = NUM_CONSTANTS;
    static constexpr int nAlgebraics = NUM_ALGEBRAIC;
    static constexpr int nSupport = Foam::NUM_TROVATO_BATCH_SUPPORT;
    static constexpr int voltageIndex = membrane_v;
    static constexpr int potassiumIndex = Ksl;
    static constexpr int stimulusIndex = Istim;
    static constexpr int currentIndex = Iion_cm;
    static constexpr int currentSupport = Foam::TROVATO_BATCH_SUPPORT_Iion_cm;
    static const char* name() { return "Trovato"; }
    static double potassiumFactor(const double* c)
    {
        return c[AC_cm]*c[AC_Acap]/(c[AC_F]*c[AC_vsl]);
    }
    static void init(double* c, double* r, double* s)
    {
        TrovatoinitConsts(c,r,s,0,Foam::dictionary::null);
    }
    static void scalar(double t, double* c, double* r, double* s, double* a,
        bool solveVm, const Foam::StimulusProtocol& stimulus)
    {
        TrovatocomputeVariables(t,c,r,s,a,0,solveVm,stimulus);
    }
    static void hostBatch(double t, const double* c, int n, const double* s,
        double* r, double* a, bool solveVm, const Foam::StimulusProtocolPOD& stimulus)
    {
        Foam::TrovatoComputeVariablesBatch(t,c,n,0,n,s,r,a,solveVm,stimulus);
    }
    static void cuda(double t, const double* c, int n, const double* s,
        double* r, double* a, bool solveVm, Foam::StimulusProtocolPOD stimulus)
    {
        Foam::launchTrovatoBatchKernel(t,c,nullptr,false,n,s,r,a,solveVm,stimulus);
    }
};
}

void checkTrovatoHost() { stimulusOrderingTest::hostChecks<Model>(); }
void checkTrovatoCuda() { stimulusOrderingTest::cudaChecks<Model>(); }
