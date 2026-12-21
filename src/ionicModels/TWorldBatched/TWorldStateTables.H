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
    Compile-time state tables of the batched TWorld model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef TWorldStateTables_H
#define TWorldStateTables_H

#include "TWorld_2025Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate TWorldGates[] =
{
    {::camk_f_ICaL, rlScalarConstTauAlgInfAndSupport(AC_tau_cal, AV_CaMK_Phos_ss_ICaL, TWORLD_BATCH_SUPPORT_tau_camk_ICaL, TWORLD_BATCH_SUPPORT_gInf_camk_ICaL)},
    {::camk_f_PLB, rlScalarConstTauAlgInfAndSupport(AC_tau_plb, AV_CaMK_Phos_ss_PLB, TWORLD_BATCH_SUPPORT_tau_camk_PLB, TWORLD_BATCH_SUPPORT_gInf_camk_PLB)},
    {::camk_f_RyR, rlScalarConstTauAlgInfAndSupport(AC_tau_ryr, AV_CaMK_Phos_ss_RyR, TWORLD_BATCH_SUPPORT_tau_camk_RyR, TWORLD_BATCH_SUPPORT_gInf_camk_RyR)},
    {::m, rlScalarAlgAndSupport(AV_tm, AV_mss, TWORLD_BATCH_SUPPORT_tau_m, TWORLD_BATCH_SUPPORT_gInf_m)},
    {::m_P, rlScalarAlgAndSupport(AV_tm, AV_mss_P, TWORLD_BATCH_SUPPORT_tau_m_P, TWORLD_BATCH_SUPPORT_gInf_m_P)},
    {::h, rlScalarAlgAndSupport(AV_th, AV_hss, TWORLD_BATCH_SUPPORT_tau_h, TWORLD_BATCH_SUPPORT_gInf_h)},
    {::h_P, rlScalarAlgAndSupport(AV_th, AV_hss_P, TWORLD_BATCH_SUPPORT_tau_h_P, TWORLD_BATCH_SUPPORT_gInf_h_P)},
    {::hp, rlScalarAlgAndSupport(AV_th, AV_hssp, TWORLD_BATCH_SUPPORT_tau_hp, TWORLD_BATCH_SUPPORT_gInf_hp)},
    {::hp_P, rlScalarAlgAndSupport(AV_th, AV_hssp_P, TWORLD_BATCH_SUPPORT_tau_hp_P, TWORLD_BATCH_SUPPORT_gInf_hp_P)},
    {::j, rlScalarAlgAndSupport(AV_tj, AV_jss, TWORLD_BATCH_SUPPORT_tau_j, TWORLD_BATCH_SUPPORT_gInf_j)},
    {::j_P, rlScalarAlgAndSupport(AV_tj, AV_jss_P, TWORLD_BATCH_SUPPORT_tau_j_P, TWORLD_BATCH_SUPPORT_gInf_j_P)},
    {::jp, rlScalarAlgAndSupport(AV_tjp, AV_jss, TWORLD_BATCH_SUPPORT_tau_jp, TWORLD_BATCH_SUPPORT_gInf_jp)},
    {::jp_P, rlScalarAlgAndSupport(AV_tjp, AV_jssp_P, TWORLD_BATCH_SUPPORT_tau_jp_P, TWORLD_BATCH_SUPPORT_gInf_jp_P)},
    {::mL, rlScalarAlgAndSupport(AV_tmL, AV_mLss, TWORLD_BATCH_SUPPORT_tau_mL, TWORLD_BATCH_SUPPORT_gInf_mL)},
    {::hL, rlScalarConstTauAlgInfAndSupport(AC_thL, AV_hLss, TWORLD_BATCH_SUPPORT_tau_hL, TWORLD_BATCH_SUPPORT_gInf_hL)},
    {::hLp, rlScalarConstTauAlgInfAndSupport(AC_thLp, AV_hLssp, TWORLD_BATCH_SUPPORT_tau_hLp, TWORLD_BATCH_SUPPORT_gInf_hLp)},
    {::d, rlScalarAlgAndSupport(AV_td, AV_dss, TWORLD_BATCH_SUPPORT_tau_d, TWORLD_BATCH_SUPPORT_gInf_d)},
    {::ff, rlScalarAlgAndSupport(AV_tff, AV_fss, TWORLD_BATCH_SUPPORT_tau_ff, TWORLD_BATCH_SUPPORT_gInf_ff)},
    {::fs, rlScalarAlgAndSupport(AV_tfs, AV_fss, TWORLD_BATCH_SUPPORT_tau_fs, TWORLD_BATCH_SUPPORT_gInf_fs)},
    {::fcaf, rlScalarAlgAndSupport(AV_tfcaf, AV_fcass, TWORLD_BATCH_SUPPORT_tau_fcaf, TWORLD_BATCH_SUPPORT_gInf_fcaf)},
    {::fcas, rlScalarAlgAndSupport(AV_tfcas, AV_fcass, TWORLD_BATCH_SUPPORT_tau_fcas, TWORLD_BATCH_SUPPORT_gInf_fcas)},
    {::jca, rlScalarConstTauAlgInfAndSupport(AC_tjca, AV_jcass, TWORLD_BATCH_SUPPORT_tau_jca, TWORLD_BATCH_SUPPORT_gInf_jca)},
    {::ffp, rlScalarAlgAndSupport(AV_tffp, AV_fss, TWORLD_BATCH_SUPPORT_tau_ffp, TWORLD_BATCH_SUPPORT_gInf_ffp)},
    {::fcafp, rlScalarAlgAndSupport(AV_tfcafp, AV_fcass, TWORLD_BATCH_SUPPORT_tau_fcafp, TWORLD_BATCH_SUPPORT_gInf_fcafp)},
    {::d_P, rlScalarAlgAndSupport(AV_td, AV_dPss, TWORLD_BATCH_SUPPORT_tau_d_P, TWORLD_BATCH_SUPPORT_gInf_d_P)},
    {::ff_P, rlScalarAlgAndSupport(AV_tff, AV_fss_P, TWORLD_BATCH_SUPPORT_tau_ff_P, TWORLD_BATCH_SUPPORT_gInf_ff_P)},
    {::fs_P, rlScalarAlgAndSupport(AV_tfs, AV_fss_P, TWORLD_BATCH_SUPPORT_tau_fs_P, TWORLD_BATCH_SUPPORT_gInf_fs_P)},
    {::fcaf_P, rlScalarAlgAndSupport(AV_tfcaf, AV_fcass_P, TWORLD_BATCH_SUPPORT_tau_fcaf_P, TWORLD_BATCH_SUPPORT_gInf_fcaf_P)},
    {::fcas_P, rlScalarAlgAndSupport(AV_tfcas, AV_fcass_P, TWORLD_BATCH_SUPPORT_tau_fcas_P, TWORLD_BATCH_SUPPORT_gInf_fcas_P)},
    {::fBPf, rlScalarAlgAndSupport(AV_tffp, AV_fBPss, TWORLD_BATCH_SUPPORT_tau_fBPf, TWORLD_BATCH_SUPPORT_gInf_fBPf)},
    {::fcaBPf, rlScalarAlgAndSupport(AV_tfcafp, AV_fcaBPss, TWORLD_BATCH_SUPPORT_tau_fcaBPf, TWORLD_BATCH_SUPPORT_gInf_fcaBPf)},
    {::xtos, rlScalarAlgAndSupport(AV_tauxtos, AV_xtoss, TWORLD_BATCH_SUPPORT_tau_xtos, TWORLD_BATCH_SUPPORT_gInf_xtos)},
    {::xtos_p, rlScalarAlgAndSupport(AV_tauxtos, AV_xtoss_p, TWORLD_BATCH_SUPPORT_tau_xtos_p, TWORLD_BATCH_SUPPORT_gInf_xtos_p)},
    {::xtof, rlScalarAlgAndSupport(AV_tauxtof, AV_xtoss, TWORLD_BATCH_SUPPORT_tau_xtof, TWORLD_BATCH_SUPPORT_gInf_xtof)},
    {::xtof_p, rlScalarAlgAndSupport(AV_tauxtof, AV_xtoss_p, TWORLD_BATCH_SUPPORT_tau_xtof_p, TWORLD_BATCH_SUPPORT_gInf_xtof_p)},
    {::ytos, rlScalarAlgAndSupport(AV_tauytos, AV_ytoss, TWORLD_BATCH_SUPPORT_tau_ytos, TWORLD_BATCH_SUPPORT_gInf_ytos)},
    {::ytos_p, rlScalarAlgAndSupport(AV_tauytos_p, AV_ytoss, TWORLD_BATCH_SUPPORT_tau_ytos_p, TWORLD_BATCH_SUPPORT_gInf_ytos_p)},
    {::ytof, rlScalarAlgAndSupport(AV_tauytof, AV_ytoss, TWORLD_BATCH_SUPPORT_tau_ytof, TWORLD_BATCH_SUPPORT_gInf_ytof)},
    {::ytof_p, rlScalarAlgAndSupport(AV_tauytof_p, AV_ytoss, TWORLD_BATCH_SUPPORT_tau_ytof_p, TWORLD_BATCH_SUPPORT_gInf_ytof_p)},
    {::xs_junc, rlScalarAlgAndSupport(AV_tauxs_junc, AV_xsss_junc, TWORLD_BATCH_SUPPORT_tau_xs_junc, TWORLD_BATCH_SUPPORT_gInf_xs_junc)},
    {::xs_sl, rlScalarAlgAndSupport(AV_tauxs_sl, AV_xsss_sl, TWORLD_BATCH_SUPPORT_tau_xs_sl, TWORLD_BATCH_SUPPORT_gInf_xs_sl)},
    {::jrel_icaldep_act, rlScalarAlgAndSupport(AV_tau_rel, AV_Jrel_inf, TWORLD_BATCH_SUPPORT_tau_jrel_act, TWORLD_BATCH_SUPPORT_gInf_jrel_act)},
    {::jrel_icaldep_f1, rlScalarConstTauAlgInfAndSupport(AC_tauInact, AV_Jrel_inact_inf, TWORLD_BATCH_SUPPORT_tau_jrel_f1, TWORLD_BATCH_SUPPORT_gInf_jrel_f1)},
    {::jrel_icaldep_f2, rlScalarConstTauAlgInfAndSupport(AC_tauInact2, AV_Jrel_inact_inf2, TWORLD_BATCH_SUPPORT_tau_jrel_f2, TWORLD_BATCH_SUPPORT_gInf_jrel_f2)}
};

inline constexpr ionicFastState TWorldFastStates[] =
{
    {::caj, TWORLD_BATCH_SUPPORT_dfdy_caj},
    {::casl, TWORLD_BATCH_SUPPORT_dfdy_casl},
    {::C0, TWORLD_BATCH_SUPPORT_dfdy_C0},
    {::C1, TWORLD_BATCH_SUPPORT_dfdy_C1},
    {::C2, TWORLD_BATCH_SUPPORT_dfdy_C2},
    {::O, TWORLD_BATCH_SUPPORT_dfdy_O},
    {::I, TWORLD_BATCH_SUPPORT_dfdy_I}
};

inline constexpr ionicCoupledPair TWorldCoupledPairs[] =
{
    {::casr, ::buffers_Csqn, TWORLD_BATCH_SUPPORT_dfdy_casr, TWORLD_BATCH_SUPPORT_dfdy_casr_buffers_Csqn, TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn_casr, TWORLD_BATCH_SUPPORT_dfdy_buffers_Csqn}
};

struct TWorldStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = TWorldGates;
    static constexpr int nGates = sizeof(TWorldGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = TWorldFastStates;
    static constexpr int nFastStates = sizeof(TWorldFastStates)/sizeof(ionicFastState);
    static constexpr const ionicCoupledPair* coupledPairs = TWorldCoupledPairs;
    static constexpr int nCoupledPairs = sizeof(TWorldCoupledPairs)/sizeof(ionicCoupledPair);
};

} // End namespace Foam

#endif

// ************************************************************************* //
