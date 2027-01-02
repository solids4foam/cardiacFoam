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

struct landNiedererMountedRates
{
    const double* constants;
    double driveScale;
    double cap;
    static constexpr int troponinState = TRPN;
    static constexpr int troponinAlgebraic = -1;

    __device__ double operator()
    (
        double t, double* states, double* rates, double* algebraics,
        double cai, double, double stretch, double stretchRate
    ) const
    {
        algebraics[AV_Cai] = cai*driveScale;
        algebraics[AV_lambda] = stretch;
        algebraics[AV_lambda_rate] = fmax(fmin(stretchRate, cap), -cap);
        LandNiederer2017computeVariables
        (
            t, const_cast<double*>(constants), rates, states, algebraics
        );
        return algebraics[AV_Ta];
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

void launchLandNiedererMountedRates(const mountedTensionArgs& a)
{
    launchMountedTensionRates<NUM_STATES, NUM_ALGEBRAIC>
    (
        a, landNiedererMountedRates{a.constants, a.driveScale, a.stretchRateCap}
    );
}

} // End namespace Foam

// ************************************************************************* //
