/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.
\*---------------------------------------------------------------------------*/

#include "BuenoOrovioStateTables.H"
#include "batchedIonicKernels.H"

namespace Foam
{
namespace
{
    struct BuenoOrovioDeviceRates
    {
        static constexpr int nConstants = NUM_CONSTANTS;
        static constexpr int blockSize = 256;
        static constexpr bool reuseVoltageSupport = true;
        static constexpr bool fusedEuler = true;
        static constexpr bool fusedRushLarsen = false;
        typedef const double* statePointer;
        typedef BuenoOrovioStateTables tables;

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
            BuenoOrovioComputeVariablesBatch<reuse>
            (
                t, constants, N, cellI, cellI + 1,
                states, rates, support, solveVm, stimulus
            );
        }
    };
}


void launchBuenoOrovioDevice
(
    const batchedDeviceKernel kernel,
    const batchedDeviceArgs& args
)
{
    batchedDeviceLaunch<BuenoOrovioDeviceRates>(kernel, args);
}

} // End namespace Foam

// ************************************************************************* //
