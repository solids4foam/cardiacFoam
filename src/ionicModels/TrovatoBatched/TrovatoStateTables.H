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
    Compile-time state tables of the batched Trovato model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef TrovatoStateTables_H
#define TrovatoStateTables_H

#include "Trovato_2020Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate TrovatoGates[] =
{
    {::ICaT_b, rlScalarAlgAndSupport(AV_taub, AV_bss, TROVATO_BATCH_SUPPORT_tau_ICaT_b, TROVATO_BATCH_SUPPORT_gInf_ICaT_b)},
    {::ICaT_g, rlScalarAlgAndSupport(AV_taug, AV_gss, TROVATO_BATCH_SUPPORT_tau_ICaT_g, TROVATO_BATCH_SUPPORT_gInf_ICaT_g)},
    {::IK1_xk1, rlScalarAlgAndSupport(AV_txk1, AV_xk1ss, TROVATO_BATCH_SUPPORT_tau_IK1_xk1, TROVATO_BATCH_SUPPORT_gInf_IK1_xk1)},
    {::IKr_xrf, rlScalarAlgAndSupport(AV_txrf, AV_xrss, TROVATO_BATCH_SUPPORT_tau_IKr_xrf, TROVATO_BATCH_SUPPORT_gInf_IKr_xrf)},
    {::IKr_xrs, rlScalarAlgAndSupport(AV_txrs, AV_xrss, TROVATO_BATCH_SUPPORT_tau_IKr_xrs, TROVATO_BATCH_SUPPORT_gInf_IKr_xrs)},
    {::IKs_xs1, rlScalarAlgAndSupport(AV_txs1, AV_xs1ss, TROVATO_BATCH_SUPPORT_tau_IKs_xs1, TROVATO_BATCH_SUPPORT_gInf_IKs_xs1)},
    {::IKs_xs2, rlScalarAlgAndSupport(AV_txs2, AV_xs2ss, TROVATO_BATCH_SUPPORT_tau_IKs_xs2, TROVATO_BATCH_SUPPORT_gInf_IKs_xs2)},
    {::INa_hf, rlScalarAlgAndSupport(AV_thf, AV_hss, TROVATO_BATCH_SUPPORT_tau_INa_hf, TROVATO_BATCH_SUPPORT_gInf_INa_hf)},
    {::INa_hs, rlScalarAlgAndSupport(AV_ths, AV_hss, TROVATO_BATCH_SUPPORT_tau_INa_hs, TROVATO_BATCH_SUPPORT_gInf_INa_hs)},
    {::INa_hsp, rlScalarAlgAndSupport(AV_thsp, AV_hssp, TROVATO_BATCH_SUPPORT_tau_INa_hsp, TROVATO_BATCH_SUPPORT_gInf_INa_hsp)},
    {::INa_m, rlScalarAlgAndSupport(AV_tm, AV_mss, TROVATO_BATCH_SUPPORT_tau_INa_m, TROVATO_BATCH_SUPPORT_gInf_INa_m)},
    {::INa_j, rlScalarAlgAndSupport(AV_tj, AV_jss, TROVATO_BATCH_SUPPORT_tau_INa_j, TROVATO_BATCH_SUPPORT_gInf_INa_j)},
    {::INa_jp, rlScalarAlgAndSupport(AV_tjp, AV_jss, TROVATO_BATCH_SUPPORT_tau_INa_jp, TROVATO_BATCH_SUPPORT_gInf_INa_jp)},
    {::If_y, rlScalarAlgAndSupport(AV_tauy, AV_yss, TROVATO_BATCH_SUPPORT_tau_If_y, TROVATO_BATCH_SUPPORT_gInf_If_y)},
    {::Ito_a, rlScalarAlgAndSupport(AV_taua, AV_ass, TROVATO_BATCH_SUPPORT_tau_Ito_a, TROVATO_BATCH_SUPPORT_gInf_Ito_a)},
    {::Ito_i1, rlScalarAlgAndSupport(AV_tauis, AV_iss, TROVATO_BATCH_SUPPORT_tau_Ito_i1, TROVATO_BATCH_SUPPORT_gInf_Ito_i1)},
    {::Ito_i2, rlScalarAlgAndSupport(AV_tauif, AV_iss, TROVATO_BATCH_SUPPORT_tau_Ito_i2, TROVATO_BATCH_SUPPORT_gInf_Ito_i2)},
    {::INaL_hL, rlScalarConstTauAlgInfAndSupport(AC_thL, AV_hLss, TROVATO_BATCH_SUPPORT_tau_INaL_hL, TROVATO_BATCH_SUPPORT_gInf_INaL_hL)},
    {::INaL_mL, rlScalarAlgAndSupport(AV_tmL, AV_mLss, TROVATO_BATCH_SUPPORT_tau_INaL_mL, TROVATO_BATCH_SUPPORT_gInf_INaL_mL)},
    {::INaL_hLp, rlScalarConstTauAlgInfAndSupport(AC_thLp, AV_hLssp, TROVATO_BATCH_SUPPORT_tau_INaL_hLp, TROVATO_BATCH_SUPPORT_gInf_INaL_hLp)},
    {::ICaL_d, rlScalarAlgAndSupport(AV_td, AV_dss, TROVATO_BATCH_SUPPORT_tau_ICaL_d, TROVATO_BATCH_SUPPORT_gInf_ICaL_d)},
    {::ICaL_ff, rlScalarAlgAndSupport(AV_tff, AV_fss, TROVATO_BATCH_SUPPORT_tau_ICaL_ff, TROVATO_BATCH_SUPPORT_gInf_ICaL_ff)},
    {::ICaL_fs, rlScalarAlgAndSupport(AV_tfs, AV_fss, TROVATO_BATCH_SUPPORT_tau_ICaL_fs, TROVATO_BATCH_SUPPORT_gInf_ICaL_fs)},
    {::ICaL_fcaf, rlScalarAlgAndSupport(AV_tfcaf, AV_fcass, TROVATO_BATCH_SUPPORT_tau_ICaL_fcaf, TROVATO_BATCH_SUPPORT_gInf_ICaL_fcaf)},
    {::ICaL_fcafp, rlScalarAlgAndSupport(AV_tfcafp, AV_fcass, TROVATO_BATCH_SUPPORT_tau_ICaL_fcafp, TROVATO_BATCH_SUPPORT_gInf_ICaL_fcafp)},
    {::ICaL_fcas, rlScalarAlgAndSupport(AV_tfcas, AV_fcass, TROVATO_BATCH_SUPPORT_tau_ICaL_fcas, TROVATO_BATCH_SUPPORT_gInf_ICaL_fcas)},
    {::ICaL_ffp, rlScalarAlgAndSupport(AV_tffp, AV_fss, TROVATO_BATCH_SUPPORT_tau_ICaL_ffp, TROVATO_BATCH_SUPPORT_gInf_ICaL_ffp)},
    {::ICaL_jca, rlScalarConstTauAlgInfAndSupport(AC_tjca, AV_fcass, TROVATO_BATCH_SUPPORT_tau_ICaL_jca, TROVATO_BATCH_SUPPORT_gInf_ICaL_jca)},
    {::ryr_Jrel1, rlScalarAlgAndSupport(AV_ireltau, AV_irelss, TROVATO_BATCH_SUPPORT_tau_ryr_Jrel1, TROVATO_BATCH_SUPPORT_gInf_ryr_Jrel1)},
    {::ryr_Jrel2, rlScalarAlgAndSupport(AV_ireltau2, AV_irelss2, TROVATO_BATCH_SUPPORT_tau_ryr_Jrel2, TROVATO_BATCH_SUPPORT_gInf_ryr_Jrel2)}
};

struct TrovatoStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = TrovatoGates;
    static constexpr int nGates = sizeof(TrovatoGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = nullptr;
    static constexpr int nFastStates = 0;
    static constexpr const ionicCoupledPair* coupledPairs = nullptr;
    static constexpr int nCoupledPairs = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
