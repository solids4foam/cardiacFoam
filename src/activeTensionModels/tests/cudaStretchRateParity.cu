/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.

    cardiacFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    cardiacFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with cardiacFoam. If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
#ifdef TWORLD
#include "LandNiedererTWorldBatched_cuda.cu"
#define INIT LandNiedererTWorld2025initConsts
#define RHS LandNiedererTWorld2025computeVariables
#define LAUNCH Foam::launchLandNiedererTWorldBatchKernel
#else
#include "LandNiedererBatched_cuda.cu"
#define INIT LandNiederer2017initConsts
#define RHS LandNiederer2017computeVariables
#define LAUNCH Foam::launchLandNiedererBatchedKernel
#endif
void check(const cudaError_t result)
{
    if (result != cudaSuccess)
    {
        std::fprintf(stderr, "%s\n", cudaGetErrorString(result));
        std::exit(2);
    }
}

int main()
{
    double constants[NUM_CONSTANTS];
    double states[NUM_STATES];
    double algebraics[NUM_ALGEBRAIC];
    double rates[NUM_STATES];
    INIT(constants, rates, states);
    for (const double rate : {-20.0, 0.0, 20.0})
    {
        for (int i = 0; i < NUM_ALGEBRAIC; ++i) algebraics[i] = 0;
        algebraics[AV_Cai] = 0.1;
        algebraics[AV_lambda] = 1.0;
        algebraics[AV_lambda_rate] = rate*1e-3;
        RHS(0.0, constants, rates, states, algebraics);
        double *dc, *ds, *dr, *da;
        check(cudaMalloc(&dc, sizeof(constants)));
        check(cudaMalloc(&ds, sizeof(states)));
        check(cudaMalloc(&dr, sizeof(rates)));
        check(cudaMalloc(&da, sizeof(algebraics)));
        check(cudaMemcpy(dc, constants, sizeof(constants), cudaMemcpyHostToDevice));
        check(cudaMemcpy(ds, states, sizeof(states), cudaMemcpyHostToDevice));
        check(cudaMemcpy(da, algebraics, sizeof(algebraics), cudaMemcpyHostToDevice));
        bool passed = true;
        for (int iteration = 0; iteration < 3; ++iteration)
        {
            LAUNCH(dc, 1, ds, dr, da);
            double actual[NUM_STATES];
            check(cudaMemcpy(actual, dr, sizeof(actual), cudaMemcpyDeviceToHost));
            for (int i = 0; i < NUM_STATES; ++i)
            {
                if
                (
                    !std::isfinite(actual[i])
                 || std::abs(actual[i] - rates[i]) > 1e-11 + 1e-11*std::abs(rates[i])
                )
                {
                    std::printf
                    (
                        "FAIL rate=%g evaluation=%d state=%d gpu=%.17g host=%.17g\n",
                        rate, iteration, i, actual[i], rates[i]
                    );
                    passed = false;
                }
            }
        }
        check(cudaFree(dc));
        check(cudaFree(ds));
        check(cudaFree(dr));
        check(cudaFree(da));
        if (!passed) return 1;
    }
    std::puts("PASS repeated RHS at rates -20, 0, +20 s^-1");
    return 0;
}
