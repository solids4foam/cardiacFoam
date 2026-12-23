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

#ifndef CARDIAC_HOST_DEVICE
#define CARDIAC_HOST_DEVICE __host__ __device__
#endif

#include "../RDQ20MF/RDQ20MF_2020.H"
#include "../activeTensionModel/batchedActiveTensionKernel.cuh"

namespace Foam
{
namespace
{

struct rdq20MFRates
{
    const double* constants;

    __device__ void operator()
    (
        int, double* states, double* rates, double* algebraics
    ) const
    {
        RDQ20MFevaluate
        (
            constants, states, rates, algebraics, algebraics[AV_Cai],
            algebraics[AV_lambda], algebraics[AV_lambda_rate]
        );
    }
};

struct rdq20MFMountedRates
{
    const double* constants;
    double driveScale;
    double cap;
    static constexpr int troponinState = -1;
    static constexpr int troponinAlgebraic = AV_boundTroponin_rate;

    __device__ double operator()
    (
        double, double* states, double* rates, double* algebraics,
        double cai, double, double stretch, double stretchRate
    ) const
    {
        RDQ20MFevaluate
        (
            constants, states, rates, algebraics, cai*driveScale, stretch,
            1000*fmax(fmin(stretchRate, cap), -cap)
        );
        return algebraics[AV_Ta];
    }
};

} // End unnamed namespace


void launchRDQ20MFBatchedKernel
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
        rdq20MFRates{deviceConstants}
    );
}

void launchRDQ20MFMountedRates(const mountedTensionArgs& a)
{
    launchMountedTensionRates<NUM_STATES, NUM_ALGEBRAIC>
    (
        a, rdq20MFMountedRates{a.constants, a.driveScale, a.stretchRateCap}
    );
}

} // End namespace Foam

// ************************************************************************* //
