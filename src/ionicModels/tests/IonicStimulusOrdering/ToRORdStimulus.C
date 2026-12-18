/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.
\*---------------------------------------------------------------------------*/
#include "ToRORd_dynCl_2020Batch.H"
#include "StimulusOrderingHarness.H"

namespace Foam
{
void launchToRORd_dynClBatchKernel(double, const double*, const double*, bool, int,
    const double*, double*, double*, int, bool, StimulusProtocolPOD);
}

namespace
{
struct Model
{
    static constexpr int nStates = NUM_STATES;
    static constexpr int nConstants = NUM_CONSTANTS;
    static constexpr int nAlgebraics = NUM_ALGEBRAIC;
    static constexpr int nSupport = Foam::NUM_TORORD_DYNCL_BATCH_SUPPORT;
    static constexpr int voltageIndex = V;
    static constexpr int potassiumIndex = Ki;
    static constexpr int stimulusIndex = Istim;
    static constexpr int currentIndex = Iion_cm;
    static constexpr int currentSupport = Foam::TORORD_DYNCL_BATCH_SUPPORT_Iion_cm;
    static const char* name() { return "ToRORd_dynCl"; }
    static double potassiumFactor(const double* c)
    {
        return c[AC_Acap]/(c[AC_F]*c[AC_vmyo]);
    }
    static void init(double* c, double* r, double* s)
    {
        ToRORd_dynClinitConsts(c,r,s,0,Foam::dictionary::null);
    }
    static void scalar(double t, double* c, double* r, double* s, double* a,
        bool solveVm, const Foam::StimulusProtocol& stimulus)
    {
        ToRORd_dynClcomputeVariables(t,c,r,s,a,solveVm,stimulus);
    }
    static void hostBatch(double t, const double* c, int n, const double* s,
        double* r, double* a, bool solveVm, const Foam::StimulusProtocolPOD& stimulus)
    {
        Foam::ToRORd_dynClComputeVariablesBatch(t,c,n,0,n,s,r,a,solveVm,stimulus);
    }
    static void cuda(double t, const double* c, int n, const double* s,
        double* r, double* a, bool solveVm, Foam::StimulusProtocolPOD stimulus)
    {
        Foam::launchToRORd_dynClBatchKernel(t,c,nullptr,false,n,s,r,a,0,solveVm,stimulus);
    }
};
}

void checkToRORdHost() { stimulusOrderingTest::hostChecks<Model>(); }
void checkToRORdCuda() { stimulusOrderingTest::cudaChecks<Model>(); }
