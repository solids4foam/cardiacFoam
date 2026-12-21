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

Description
    One thread per cell: gather the states and algebraics of the cell from the
    state-major device buffers, evaluate the model's rates, scatter the rates
    and algebraics back. A model supplies a functor

        __device__ void operator()
        (
            int cellI, double* states, double* rates, double* algebraics
        ) const

    that calls its scalar rates function.
\*---------------------------------------------------------------------------*/

#ifndef batchedActiveTensionKernel_cuh
#define batchedActiveTensionKernel_cuh

#include <cuda_runtime.h>

#include "batchedActiveTensionCoreCUDA.H"

namespace Foam
{

template<int nStates, int nAlgebraics, class Rates>
__global__ void gatherRatesScatterKernel
(
    const int nCells,
    const double* __restrict__ states,
    double* __restrict__ rates,
    double* __restrict__ algebraics,
    const Rates evaluate
)
{
    const int cellI = blockIdx.x*blockDim.x + threadIdx.x;
    if (cellI >= nCells)
    {
        return;
    }

    double localStates[nStates];
    double localRates[nStates];
    double localAlgebraics[nAlgebraics];

    for (int i = 0; i < nStates; ++i)
    {
        localStates[i] = states[i*nCells + cellI];
    }
    for (int i = 0; i < nAlgebraics; ++i)
    {
        localAlgebraics[i] = algebraics[i*nCells + cellI];
    }

    evaluate(cellI, localStates, localRates, localAlgebraics);

    for (int i = 0; i < nStates; ++i)
    {
        rates[i*nCells + cellI] = localRates[i];
    }
    for (int i = 0; i < nAlgebraics; ++i)
    {
        algebraics[i*nCells + cellI] = localAlgebraics[i];
    }
}


template<int nStates, int nAlgebraics, class Rates>
void launchGatherRatesScatter
(
    const int nCells,
    const double* deviceStates,
    double* deviceRates,
    double* deviceAlgebraics,
    const Rates& evaluate
)
{
    constexpr int blockSize = 256;
    gatherRatesScatterKernel<nStates, nAlgebraics, Rates>
        <<<(nCells + blockSize - 1)/blockSize, blockSize>>>
        (nCells, deviceStates, deviceRates, deviceAlgebraics, evaluate);
    CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaGetLastError());
}

//- Rates of the lanes of a mounted block (mountedTensionArgs). A model
//  supplies a functor
//
//      __device__ double operator()
//      (
//          double t, double* states, double* rates, double* algebraics,
//          double cai, double vm, double stretch, double stretchRate
//      ) const
//
//  that evaluates its rates in model units from the coupling signals and
//  returns the active tension, and a static int troponinState (-1: none).
template<int nStates, int nAlgebraics, class Rates>
__global__ void mountedTensionRatesKernel
(
    const mountedTensionArgs a,
    const Rates evaluate
)
{
    const int lane = blockIdx.x*blockDim.x + threadIdx.x;
    if (lane >= a.lanes) return;
    const int cellI = a.map ? a.map[lane] : lane;

    double localStates[nStates];
    double localRates[nStates];
    double localAlgebraics[nAlgebraics];
    for (int i = 0; i < nStates; ++i)
    {
        localStates[i] = a.states[i*a.nCells + cellI];
        localRates[i] = 0;
    }
    for (int i = 0; i < nAlgebraics; ++i)
    {
        localAlgebraics[i] = 0;
    }

    const double Ta = evaluate
    (
        a.t, localStates, localRates, localAlgebraics,
        a.cai[lane], a.vm[lane], a.stretch[lane], a.stretchRate[lane]
    );

    for (int i = 0; i < nStates; ++i)
    {
        localRates[i] *= a.scale;
        a.rates[i*a.nCells + cellI] = localRates[i];
    }
    if (a.writeAlgebraics)
    {
        for (int i = 0; i < nAlgebraics; ++i)
        {
            a.algebraics[i*a.nCells + cellI] = localAlgebraics[i];
        }
    }
    a.activeTension[lane] = Ta;
    if (Rates::troponinState >= 0)
    {
        a.troponinRate[lane] = localRates[Rates::troponinState];
    }
}


template<int nStates, int nAlgebraics, class Rates>
void launchMountedTensionRates(const mountedTensionArgs& a, const Rates& evaluate)
{
    if (a.lanes == 0) return;
    constexpr int blockSize = 256;
    mountedTensionRatesKernel<nStates, nAlgebraics, Rates>
        <<<(a.lanes + blockSize - 1)/blockSize, blockSize>>>(a, evaluate);
    CARDIAC_ACTIVE_TENSION_CUDA_CHECK(cudaGetLastError());
}

} // End namespace Foam

#endif

// ************************************************************************* //
