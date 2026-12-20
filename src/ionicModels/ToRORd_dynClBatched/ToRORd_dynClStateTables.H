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
    Compile-time state tables of the batched ToRORd_dynCl model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef ToRORd_dynClStateTables_H
#define ToRORd_dynClStateTables_H

#include "ToRORd_dynCl_2020Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate ToRORd_dynClGates[] =
{
    {::INa_m, rlScalarAlgAndSupport(AV_tm, AV_mss, TORORD_DYNCL_BATCH_SUPPORT_tau_INa_m, TORORD_DYNCL_BATCH_SUPPORT_gInf_INa_m)},
    {::INa_h, rlScalarAlgAndSupport(AV_th, AV_hss, TORORD_DYNCL_BATCH_SUPPORT_tau_INa_h, TORORD_DYNCL_BATCH_SUPPORT_gInf_INa_h)},
    {::INa_j, rlScalarAlgAndSupport(AV_tj, AV_jss, TORORD_DYNCL_BATCH_SUPPORT_tau_INa_j, TORORD_DYNCL_BATCH_SUPPORT_gInf_INa_j)},
    {::INa_hp, rlScalarAlgAndSupport(AV_th, AV_hssp, TORORD_DYNCL_BATCH_SUPPORT_tau_INa_hp, TORORD_DYNCL_BATCH_SUPPORT_gInf_INa_hp)},
    {::INa_jp, rlScalarAlgAndSupport(AV_tjp, AV_jss, TORORD_DYNCL_BATCH_SUPPORT_tau_INa_jp, TORORD_DYNCL_BATCH_SUPPORT_gInf_INa_jp)},
    {::INaL_mL, rlScalarAlgAndSupport(AV_tmL, AV_mLss, TORORD_DYNCL_BATCH_SUPPORT_tau_INaL_mL, TORORD_DYNCL_BATCH_SUPPORT_gInf_INaL_mL)},
    {::INaL_hL, rlScalarConstTauAlgInfAndSupport(AC_thL, AV_hLss, TORORD_DYNCL_BATCH_SUPPORT_tau_INaL_hL, TORORD_DYNCL_BATCH_SUPPORT_gInf_INaL_hL)},
    {::INaL_hLp, rlScalarConstTauAlgInfAndSupport(AC_thLp, AV_hLssp, TORORD_DYNCL_BATCH_SUPPORT_tau_INaL_hLp, TORORD_DYNCL_BATCH_SUPPORT_gInf_INaL_hLp)},
    {::Ito_a, rlScalarAlgAndSupport(AV_ta, AV_ass, TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_a, TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_a)},
    {::Ito_iF, rlScalarAlgAndSupport(AV_tiF, AV_iss, TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_iF, TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_iF)},
    {::Ito_iS, rlScalarAlgAndSupport(AV_tiS, AV_iss, TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_iS, TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_iS)},
    {::Ito_ap, rlScalarAlgAndSupport(AV_ta, AV_assp, TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_ap, TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_ap)},
    {::Ito_iFp, rlScalarAlgAndSupport(AV_tiFp, AV_iss, TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_iFp, TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_iFp)},
    {::Ito_iSp, rlScalarAlgAndSupport(AV_tiSp, AV_iss, TORORD_DYNCL_BATCH_SUPPORT_tau_Ito_iSp, TORORD_DYNCL_BATCH_SUPPORT_gInf_Ito_iSp)},
    {::ICaL_d, rlScalarAlgAndSupport(AV_td, AV_dss, TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_d, TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_d)},
    {::ICaL_ff, rlScalarAlgAndSupport(AV_tff, AV_fss, TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_ff, TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_ff)},
    {::ICaL_fs, rlScalarAlgAndSupport(AV_tfs, AV_fss, TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_fs, TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_fs)},
    {::ICaL_fcaf, rlScalarAlgAndSupport(AV_tfcaf, AV_fcass, TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_fcaf, TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_fcaf)},
    {::ICaL_fcas, rlScalarAlgAndSupport(AV_tfcas, AV_fcass, TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_fcas, TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_fcas)},
    {::ICaL_jca, rlScalarConstTauAlgInfAndSupport(AC_tjca, AV_jcass, TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_jca, TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_jca)},
    {::ICaL_ffp, rlScalarAlgAndSupport(AV_tffp, AV_fss, TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_ffp, TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_ffp)},
    {::ICaL_fcafp, rlScalarAlgAndSupport(AV_tfcafp, AV_fcass, TORORD_DYNCL_BATCH_SUPPORT_tau_ICaL_fcafp, TORORD_DYNCL_BATCH_SUPPORT_gInf_ICaL_fcafp)},
    {::IKs_xs1, rlScalarAlgAndSupport(AV_txs1, AV_xs1ss, TORORD_DYNCL_BATCH_SUPPORT_tau_IKs_xs1, TORORD_DYNCL_BATCH_SUPPORT_gInf_IKs_xs1)},
    {::IKs_xs2, rlScalarAlgAndSupport(AV_txs2, AV_xs2ss, TORORD_DYNCL_BATCH_SUPPORT_tau_IKs_xs2, TORORD_DYNCL_BATCH_SUPPORT_gInf_IKs_xs2)},
    {::Jrel_np, rlScalarAlgAndSupport(AV_tau_rel, AV_Jrel_inf, TORORD_DYNCL_BATCH_SUPPORT_tau_Jrel_np, TORORD_DYNCL_BATCH_SUPPORT_gInf_Jrel_np)},
    {::Jrel_p, rlScalarAlgAndSupport(AV_tau_relp, AV_Jrel_infp, TORORD_DYNCL_BATCH_SUPPORT_tau_Jrel_p, TORORD_DYNCL_BATCH_SUPPORT_gInf_Jrel_p)}
};

inline constexpr ionicFastState ToRORd_dynClFastStates[] =
{
    {::IKr_C1, TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C1},
    {::IKr_C2, TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C2},
    {::IKr_C3, TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_C3},
    {::IKr_O, TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_O},
    {::IKr_I, TORORD_DYNCL_BATCH_SUPPORT_dfdy_IKr_I}
};

struct ToRORd_dynClStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = ToRORd_dynClGates;
    static constexpr int nGates = sizeof(ToRORd_dynClGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = ToRORd_dynClFastStates;
    static constexpr int nFastStates = sizeof(ToRORd_dynClFastStates)/sizeof(ionicFastState);
    static constexpr const ionicCoupledPair* coupledPairs = nullptr;
    static constexpr int nCoupledPairs = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
