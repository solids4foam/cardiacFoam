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
    Compile-time state tables of the batched Fabbri model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef FabbriStateTables_H
#define FabbriStateTables_H

#include "Fabbri_2017Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate FabbriGates[] =
{
    {::If_y_gate_y, rlScalarAlgAndSupport(AV_tau_y, AV_y_infinity, FABBRI_BATCH_SUPPORT_tau_y, FABBRI_BATCH_SUPPORT_gInf_y)},
    {::INa_m_gate_m, rlScalarAlgAndSupport(AV_tau_m, AV_m_infinity, FABBRI_BATCH_SUPPORT_tau_m, FABBRI_BATCH_SUPPORT_gInf_m)},
    {::INa_h_gate_h, rlScalarAlgAndSupport(AV_tau_h, AV_h_infinity, FABBRI_BATCH_SUPPORT_tau_h, FABBRI_BATCH_SUPPORT_gInf_h)},
    {::ICaL_dL_gate_dL, rlScalarAlgAndSupport(AV_tau_dL, AV_dL_infinity, FABBRI_BATCH_SUPPORT_tau_dL, FABBRI_BATCH_SUPPORT_gInf_dL)},
    {::ICaL_fL_gate_fL, rlScalarAlgAndSupport(AV_tau_fL, AV_fL_infinity, FABBRI_BATCH_SUPPORT_tau_fL, FABBRI_BATCH_SUPPORT_gInf_fL)},
    {::ICaL_fCa_gate_fCa, rlScalarAlgAndSupport(AV_tau_fCa, AV_fCa_infinity, FABBRI_BATCH_SUPPORT_tau_fCa, FABBRI_BATCH_SUPPORT_gInf_fCa)},
    {::ICaT_dT_gate_dT, rlScalarAlgAndSupport(AV_tau_dT, AV_dT_infinity, FABBRI_BATCH_SUPPORT_tau_dT, FABBRI_BATCH_SUPPORT_gInf_dT)},
    {::ICaT_fT_gate_fT, rlScalarAlgAndSupport(AV_tau_fT, AV_fT_infinity, FABBRI_BATCH_SUPPORT_tau_fT, FABBRI_BATCH_SUPPORT_gInf_fT)},
    {::IKur_rKur_gate_r_Kur, rlScalarAlgAndSupport(AV_tau_r_Kur, AV_r_Kur_infinity, FABBRI_BATCH_SUPPORT_tau_r_Kur, FABBRI_BATCH_SUPPORT_gInf_r_Kur)},
    {::IKur_sKur_gate_s_Kur, rlScalarAlgAndSupport(AV_tau_s_Kur, AV_s_Kur_infinity, FABBRI_BATCH_SUPPORT_tau_s_Kur, FABBRI_BATCH_SUPPORT_gInf_s_Kur)},
    {::Ito_q_gate_q, rlScalarAlgAndSupport(AV_tau_q, AV_q_infinity, FABBRI_BATCH_SUPPORT_tau_q, FABBRI_BATCH_SUPPORT_gInf_q)},
    {::Ito_r_gate_r, rlScalarAlgAndSupport(AV_tau_r, AV_r_infinity, FABBRI_BATCH_SUPPORT_tau_r, FABBRI_BATCH_SUPPORT_gInf_r)},
    {::IKr_pa_gate_paS, rlScalarAlgAndSupport(AV_tau_paS, AV_pa_infinity, FABBRI_BATCH_SUPPORT_tau_paS, FABBRI_BATCH_SUPPORT_gInf_paS)},
    {::IKr_pa_gate_paF, rlScalarAlgAndSupport(AV_tau_paF, AV_pa_infinity, FABBRI_BATCH_SUPPORT_tau_paF, FABBRI_BATCH_SUPPORT_gInf_paF)},
    {::IKr_pi_gate_piy, rlScalarAlgAndSupport(AV_tau_pi, AV_pi_infinity, FABBRI_BATCH_SUPPORT_tau_pi, FABBRI_BATCH_SUPPORT_gInf_pi)},
    {::IKs_n_gate_n, rlScalarAlgAndSupport(AV_tau_n, AV_n_infinity, FABBRI_BATCH_SUPPORT_tau_n, FABBRI_BATCH_SUPPORT_gInf_n)},
    {::IKACh_a_gate_a, rlScalarAlgAndSupport(AV_tau_a, AV_a_infinity, FABBRI_BATCH_SUPPORT_tau_a, FABBRI_BATCH_SUPPORT_gInf_a)}
};

inline constexpr ionicFastState FabbriFastStates[] =
{
    {::Ca_i, FABBRI_BATCH_SUPPORT_dfdy_Ca_i},
    {::Ca_sub, FABBRI_BATCH_SUPPORT_dfdy_Ca_sub}
};

struct FabbriStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = FabbriGates;
    static constexpr int nGates = sizeof(FabbriGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = FabbriFastStates;
    static constexpr int nFastStates = sizeof(FabbriFastStates)/sizeof(ionicFastState);
    static constexpr const ionicCoupledPair* coupledPairs = nullptr;
    static constexpr int nCoupledPairs = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
