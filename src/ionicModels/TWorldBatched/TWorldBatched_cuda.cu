/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.
\*---------------------------------------------------------------------------*/

#include "TWorldStateTables.H"
#include "batchedIonicKernels.H"
#include "couplingSignal.H"

// CUDA block size of the TWorld kernels, set at build time
#ifndef CARDIAC_TWORLD_CUDA_BLOCK_SIZE
#define CARDIAC_TWORLD_CUDA_BLOCK_SIZE 256
#endif
static_assert
(
    CARDIAC_TWORLD_CUDA_BLOCK_SIZE >= 32
 && CARDIAC_TWORLD_CUDA_BLOCK_SIZE <= 1024
 && CARDIAC_TWORLD_CUDA_BLOCK_SIZE%32 == 0,
    "TWorld CUDA block size must be a warp multiple between 32 and 1024"
);

namespace Foam
{
namespace
{
    struct TWorldDeviceRates
    {
        static constexpr int nConstants = NUM_CONSTANTS;
        static constexpr int blockSize = CARDIAC_TWORLD_CUDA_BLOCK_SIZE;
        static constexpr bool reuseVoltageSupport = true;
        static constexpr bool fusedEuler = true;
        static constexpr bool fusedRushLarsen = true;
        typedef double* statePointer;
        typedef TWorldStateTables tables;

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
            TWorldComputeVariablesBatch<gateSupport, reuse>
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


void launchTWorldDevice
(
    const batchedDeviceKernel kernel,
    const batchedDeviceArgs& args
)
{
    batchedDeviceLaunch<TWorldDeviceRates>(kernel, args);
}

} // End namespace Foam

// ************************************************************************* //
