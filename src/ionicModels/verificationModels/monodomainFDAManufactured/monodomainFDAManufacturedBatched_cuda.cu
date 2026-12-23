/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.

    cardiacFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    cardiacFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with cardiacFoam.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "monodomainFDAManufacturedBatch.H"
#include "batchedIonicKernels.H"

namespace Foam
{
namespace
{
    struct monodomainFDAManufacturedStateTables
    {
        static constexpr int nStates = NUM_STATES;
        static constexpr const ionicGate* gates = nullptr;
        static constexpr int nGates = 0;
        static constexpr const ionicFastState* fastStates = nullptr;
        static constexpr int nFastStates = 0;
        static constexpr const ionicCoupledPair* coupledPairs = nullptr;
        static constexpr int nCoupledPairs = 0;
    };

    struct monodomainFDAManufacturedDeviceRates
    {
        static constexpr int nConstants = NUM_CONSTANTS;
        static constexpr int blockSize = 256;
        static constexpr bool reuseVoltageSupport = false;
        static constexpr bool fusedEuler = false;
        static constexpr bool fusedRushLarsen = false;
        typedef const double* statePointer;
        typedef monodomainFDAManufacturedStateTables tables;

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
            monodomainFDAManufacturedComputeBatch
            (
                t, constants, N, cellI, cellI + 1,
                states, rates, support, solveVm, stimulus
            );
        }
    };
}


void launchMonodomainFDAManufacturedDevice
(
    const batchedDeviceKernel kernel,
    const batchedDeviceArgs& args
)
{
    batchedDeviceLaunch<monodomainFDAManufacturedDeviceRates>(kernel, args);
}

} // End namespace Foam

// ************************************************************************* //
