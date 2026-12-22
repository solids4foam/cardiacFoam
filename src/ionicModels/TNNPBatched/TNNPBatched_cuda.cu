/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.
\*---------------------------------------------------------------------------*/

#include "TNNPStateTables.H"
#include "batchedIonicKernels.H"
#include "couplingSignal.H"

namespace Foam
{
namespace
{
    struct TNNPDeviceRates
    {
        static constexpr int nConstants = NUM_CONSTANTS;
        static constexpr int blockSize = 256;
        static constexpr bool reuseVoltageSupport = true;
        static constexpr bool fusedEuler = true;
        static constexpr bool fusedRushLarsen = false;
        typedef double* statePointer;
        typedef TNNPStateTables tables;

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
            const double* signals,
            const int signalStride
        )
        {
            TNNPComputeVariablesBatch<reuse>
            (
                t, constants, N, cellI, cellI + 1,
                states, rates, support, solveVm, stimulus,
                signals
              ? signals
              + int(CouplingSignal::TROPONIN_BINDING_RATE)*signalStride + cellI
              : nullptr
            );
        }
    };
}


void launchTNNPDevice
(
    const batchedDeviceKernel kernel,
    const batchedDeviceArgs& args
)
{
    batchedDeviceLaunch<TNNPDeviceRates>(kernel, args);
}

} // End namespace Foam

// ************************************************************************* //
