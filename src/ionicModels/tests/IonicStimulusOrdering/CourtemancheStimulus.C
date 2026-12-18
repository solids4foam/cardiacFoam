/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.
\*---------------------------------------------------------------------------*/
#include "Courtemanche_1998Batch.H"
#include "StimulusOrderingHarness.H"

namespace Foam
{
void launchCourtemancheBatchKernel(double, const double*, const double*, bool, int,
    const double*, double*, double*, bool, StimulusProtocolPOD);
}

namespace
{
struct Model
{
    static constexpr int nStates = NUM_STATES;
    static constexpr int nConstants = NUM_CONSTANTS;
    static constexpr int nAlgebraics = NUM_ALGEBRAIC;
    static constexpr int nSupport = Foam::NUM_COURTEMANCHE_BATCH_SUPPORT;
    static constexpr int voltageIndex = membrane_V;
    static constexpr int potassiumIndex = potassium_Ki;
    static constexpr int stimulusIndex = Istim;
    static constexpr int currentIndex = Iion_cm;
    static constexpr int currentSupport = Foam::COURTEMANCHE_BATCH_SUPPORT_Iion_cm;
    static const char* name() { return "Courtemanche"; }
    static double potassiumFactor(const double* c)
    {
        return c[AC_Cm]/(c[AC_V_i]*c[AC_F]);
    }
    static void init(double* c, double* r, double* s)
    {
        CourtemancheinitConsts(c,r,s,0,Foam::dictionary::null);
    }
    static void scalar(double t, double* c, double* r, double* s, double* a,
        bool solveVm, const Foam::StimulusProtocol& stimulus)
    {
        CourtemanchecomputeVariables(t,c,r,s,a,0,solveVm,stimulus);
    }
    static void hostBatch(double t, const double* c, int n, const double* s,
        double* r, double* a, bool solveVm, const Foam::StimulusProtocolPOD& stimulus)
    {
        Foam::CourtemancheComputeVariablesBatch(t,c,n,0,n,s,r,a,solveVm,stimulus);
    }
    static void cuda(double t, const double* c, int n, const double* s,
        double* r, double* a, bool solveVm, Foam::StimulusProtocolPOD stimulus)
    {
        Foam::launchCourtemancheBatchKernel(t,c,nullptr,false,n,s,r,a,solveVm,stimulus);
    }
};
}

void checkCourtemancheHost() { stimulusOrderingTest::hostChecks<Model>(); }
void checkCourtemancheCuda() { stimulusOrderingTest::cudaChecks<Model>(); }
