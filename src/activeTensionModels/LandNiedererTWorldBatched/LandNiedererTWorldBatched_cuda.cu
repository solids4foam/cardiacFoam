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

#include "../LandNiedererTWorld/LandNiedererTWorld_2025.H"
#include "../activeTensionModel/batchedActiveTensionKernel.cuh"

namespace Foam
{
namespace
{

struct landNiedererTWorldRates
{
    const double* constants;

    __device__ void operator()
    (
        int, double* states, double* rates, double* algebraics
    ) const
    {
        LandNiedererTWorld2025computeVariables
        (
            0.0, const_cast<double*>(constants), rates, states, algebraics
        );
    }
};

struct landNiedererTWorldMountedRates
{
    const double* constants;
    double cap;
    static constexpr int troponinState = Ca_TRPN;
    static constexpr int troponinAlgebraic = -1;

    __device__ double operator()
    (
        double t, double* states, double* rates, double* algebraics,
        double cai, double, double stretch, double stretchRate
    ) const
    {
        algebraics[AV_Cai] = cai;
        algebraics[AV_lambda] = stretch;
        algebraics[AV_lambda_rate] = fmax(fmin(stretchRate, cap), -cap);
        LandNiedererTWorld2025computeVariables
        (
            t, const_cast<double*>(constants), rates, states, algebraics
        );
        return algebraics[AV_Ta];
    }
};

} // End unnamed namespace


void launchLandNiedererTWorldBatchKernel
(
    const double* d_CONSTANTS,
    int N,
    const double* d_STATES,
    double* d_RATES,
    double* d_ALGEBRAIC
)
{
    launchGatherRatesScatter<NUM_STATES, NUM_ALGEBRAIC>
    (
        N, d_STATES, d_RATES, d_ALGEBRAIC,
        landNiedererTWorldRates{d_CONSTANTS}
    );
}

void launchLandNiedererTWorldMountedRates(const mountedTensionArgs& a)
{
    launchMountedTensionRates<NUM_STATES, NUM_ALGEBRAIC>
    (
        a, landNiedererTWorldMountedRates{a.constants, a.stretchRateCap}
    );
}

} // End namespace Foam

// ************************************************************************* //
