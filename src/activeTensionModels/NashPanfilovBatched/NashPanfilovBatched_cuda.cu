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

#include "../NashPanfilov/NashPanfilov_2004.H"
#include "../activeTensionModel/batchedActiveTensionKernel.cuh"

namespace Foam
{
namespace
{

struct nashPanfilovRates
{
    const double* driveSignals;
    const double* constants;

    __device__ void operator()
    (
        int cellI, double* states, double* rates, double* algebraics
    ) const
    {
        algebraics[AV_u] =
            NashPanfilovNormalisedVm(driveSignals[cellI], constants);
        NashPanfilovcomputeVariables
        (
            0.0, constants, rates, states, algebraics
        );
    }
};

struct nashPanfilovMountedRates
{
    const double* constants;
    double driveScale;
    static constexpr int troponinState = -1;
    static constexpr int troponinAlgebraic = -1;

    __device__ double operator()
    (
        double t, double* states, double* rates, double* algebraics,
        double, double vm, double, double
    ) const
    {
        algebraics[AV_u] = NashPanfilovNormalisedVm(vm*driveScale, constants);
        NashPanfilovcomputeVariables(t, constants, rates, states, algebraics);
        return states[Ta];
    }
};

} // End unnamed namespace


void launchNashPanfilovBatchKernel
(
    const double* d_driveSignals,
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
        nashPanfilovRates{d_driveSignals, d_CONSTANTS}
    );
}

void launchNashPanfilovMountedRates(const mountedTensionArgs& a)
{
    launchMountedTensionRates<NUM_STATES, NUM_ALGEBRAIC>
    (
        a, nashPanfilovMountedRates{a.constants, a.driveScale}
    );
}

} // End namespace Foam

// ************************************************************************* //
