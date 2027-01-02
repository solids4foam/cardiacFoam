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
    State-major (SoA) batched evaluator for the TTP06 2006 ionic model: the
    rates of the scalar model (TTP06computeRates) for each cell.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#pragma once

#include "TTP06_2006.H"
#include "TTP06_2006Names.H"
#include "StimulusProtocolPOD.H"

namespace Foam
{

enum TTP06_BATCH_SUPPORT_INDEX
{
    TTP06_BATCH_SUPPORT_tau_xr1,
    TTP06_BATCH_SUPPORT_gInf_xr1,
    TTP06_BATCH_SUPPORT_tau_xr2,
    TTP06_BATCH_SUPPORT_gInf_xr2,
    TTP06_BATCH_SUPPORT_tau_xs,
    TTP06_BATCH_SUPPORT_gInf_xs,
    TTP06_BATCH_SUPPORT_tau_m,
    TTP06_BATCH_SUPPORT_gInf_m,
    TTP06_BATCH_SUPPORT_tau_h,
    TTP06_BATCH_SUPPORT_gInf_h,
    TTP06_BATCH_SUPPORT_tau_j,
    TTP06_BATCH_SUPPORT_gInf_j,
    TTP06_BATCH_SUPPORT_tau_d,
    TTP06_BATCH_SUPPORT_gInf_d,
    TTP06_BATCH_SUPPORT_tau_f,
    TTP06_BATCH_SUPPORT_gInf_f,
    TTP06_BATCH_SUPPORT_tau_f2,
    TTP06_BATCH_SUPPORT_gInf_f2,
    TTP06_BATCH_SUPPORT_tau_fCass,
    TTP06_BATCH_SUPPORT_gInf_fCass,
    TTP06_BATCH_SUPPORT_tau_s,
    TTP06_BATCH_SUPPORT_gInf_s,
    TTP06_BATCH_SUPPORT_tau_r,
    TTP06_BATCH_SUPPORT_gInf_r,
    TTP06_BATCH_SUPPORT_Iion_cm,

    NUM_TTP06_BATCH_SUPPORT
};

static_assert(NUM_TTP06_BATCH_SUPPORT == 25, "TTP06 compact support layout drift");


//- Rates and support of cells [beginCell, endCell); bindingRates, from
//  beginCell, is the troponin binding rate (1/ms) with feedback, else null
CARDIAC_HOST_DEVICE inline void TTP06ComputeVariablesBatch
(
    const double t,
    const double* __restrict__ CONSTANTS,
    const int N,
    const int beginCell,
    const int endCell,
    const double* __restrict__ STATES_SoA,
    double*       __restrict__ RATES_SoA,
    double*       __restrict__ SUPPORT_SoA,
    const bool solveVmWithinODESolver,
    const StimulusProtocolPOD& stimulus,
    const double* bindingRates = nullptr
)
{
    for (int cellI = beginCell; cellI < endCell; ++cellI)
    {
        double states[NUM_STATES];
        double rates[NUM_STATES];
        double algebraic[NUM_ALGEBRAIC];

        for (int stateI = 0; stateI < NUM_STATES; ++stateI)
        {
            states[stateI] = STATES_SoA[stateI*N + cellI];
        }

        algebraic[Istim] = computeStimulusPOD(t, stimulus);
        TTP06computeRates
        (
            CONSTANTS, rates, states, algebraic, solveVmWithinODESolver,
            bindingRates ? &bindingRates[cellI - beginCell] : nullptr
        );

        for (int stateI = 0; stateI < NUM_STATES; ++stateI)
        {
            RATES_SoA[stateI*N + cellI] = rates[stateI];
        }

        if (SUPPORT_SoA != nullptr)
        {
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_xr1   * N + cellI] = algebraic[AV_tau_xr1];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_xr1  * N + cellI] = algebraic[AV_xr1_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_xr2   * N + cellI] = algebraic[AV_tau_xr2];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_xr2  * N + cellI] = algebraic[AV_xr2_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_xs    * N + cellI] = algebraic[AV_tau_xs];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_xs   * N + cellI] = algebraic[AV_xs_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_m     * N + cellI] = algebraic[AV_tau_m];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_m    * N + cellI] = algebraic[AV_m_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_h     * N + cellI] = algebraic[AV_tau_h];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_h    * N + cellI] = algebraic[AV_h_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_j     * N + cellI] = algebraic[AV_tau_j];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_j    * N + cellI] = algebraic[AV_j_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_d     * N + cellI] = algebraic[AV_tau_d];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_d    * N + cellI] = algebraic[AV_d_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_f     * N + cellI] = algebraic[AV_tau_f];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_f    * N + cellI] = algebraic[AV_f_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_f2    * N + cellI] = algebraic[AV_tau_f2];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_f2   * N + cellI] = algebraic[AV_f2_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_fCass * N + cellI] = algebraic[AV_tau_fCass];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_fCass * N + cellI] = algebraic[AV_fCass_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_s     * N + cellI] = algebraic[AV_tau_s];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_s    * N + cellI] = algebraic[AV_s_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_tau_r     * N + cellI] = algebraic[AV_tau_r];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_gInf_r    * N + cellI] = algebraic[AV_r_inf];
            SUPPORT_SoA[TTP06_BATCH_SUPPORT_Iion_cm   * N + cellI] = algebraic[Iion_cm];
        }
    }
}


} // End namespace Foam

// ************************************************************************* //
