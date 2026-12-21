/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.

    cardiacFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.
\*---------------------------------------------------------------------------*/

#ifndef CARDIAC_HOST_DEVICE
#define CARDIAC_HOST_DEVICE __host__ __device__
#endif

#include "../LandNiederer/LandNiederer_2017.H"
#include "../activeTensionModel/batchedActiveTensionKernel.cuh"

namespace Foam
{
namespace
{

struct landNiedererRates
{
    const double* constants;

    __device__ void operator()
    (
        int, double* states, double* rates, double* algebraics
    ) const
    {
        LandNiederer2017computeVariables
        (
            0.0, const_cast<double*>(constants), rates, states, algebraics
        );
    }
};

} // End unnamed namespace


void launchLandNiedererBatchedKernel
(
    const double* deviceConstants,
    const int nCells,
    const double* deviceStates,
    double* deviceRates,
    double* deviceAlgebraics
)
{
    launchGatherRatesScatter<NUM_STATES, NUM_ALGEBRAIC>
    (
        nCells, deviceStates, deviceRates, deviceAlgebraics,
        landNiedererRates{deviceConstants}
    );
}

} // End namespace Foam

// ************************************************************************* //
