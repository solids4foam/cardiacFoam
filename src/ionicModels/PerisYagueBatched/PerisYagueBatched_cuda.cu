/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.
\*---------------------------------------------------------------------------*/

#include "PerisYagueStateTables.H"
#include "batchedIonicKernels.H"

namespace Foam
{
namespace
{
    struct PerisYagueDeviceRates
    {
        static constexpr int nConstants = NUM_CONSTANTS;
        static constexpr int blockSize = 256;
        static constexpr bool reuseVoltageSupport = true;
        static constexpr bool fusedEuler = false;
        static constexpr bool fusedRushLarsen = false;
        typedef const double* statePointer;
        typedef PerisYagueStateTables tables;

        template<bool gateSupport, bool reuse>
        __device__ static void evaluate
        (
            const double t,
            const double* constants,
            const int N,
            const int cellI,
            statePointer states,
            double* rates,
            double* support,
            const bool solveVm,
            const StimulusProtocolPOD& stimulus,
            const double*,
            const int
        )
        {
            PerisYagueComputeVariablesBatch<reuse>
            (
                t, constants, N, cellI, cellI + 1,
                states, rates, support, solveVm, stimulus
            );
        }
    };
}


void launchPerisYagueDevice
(
    const batchedDeviceKernel kernel,
    const batchedDeviceArgs& args
)
{
    batchedDeviceLaunch<PerisYagueDeviceRates>(kernel, args);
}

} // End namespace Foam

// ************************************************************************* //
