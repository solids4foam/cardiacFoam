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
    Compile-time state tables of the batched PerisYague model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef PerisYagueStateTables_H
#define PerisYagueStateTables_H

#include "PerisYague_2022Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate PerisYagueGates[] =
{
    {::ina_m, rlScalarAlgAndSupport(AV_ina_m_tau, AV_ina_m_inf, PERISYAGUE_BATCH_SUPPORT_tau_m, PERISYAGUE_BATCH_SUPPORT_gInf_m)},
    {::ina_h, rlScalarAlgAndSupport(AV_ina_h_tau, AV_ina_h_inf, PERISYAGUE_BATCH_SUPPORT_tau_h, PERISYAGUE_BATCH_SUPPORT_gInf_h)},
    {::ina_j, rlScalarAlgAndSupport(AV_ina_j_tau, AV_ina_j_inf, PERISYAGUE_BATCH_SUPPORT_tau_j, PERISYAGUE_BATCH_SUPPORT_gInf_j)},
    {::ikr_xr, rlScalarAlgAndSupport(AV_ikr_xr_tau, AV_ikr_xr_inf, PERISYAGUE_BATCH_SUPPORT_tau_xr, PERISYAGUE_BATCH_SUPPORT_gInf_xr)},
    {::iks_xs, rlScalarAlgAndSupport(AV_iks_xs_tau, AV_iks_xs_inf, PERISYAGUE_BATCH_SUPPORT_tau_xs, PERISYAGUE_BATCH_SUPPORT_gInf_xs)},
    {::ikur_ua, rlScalarAlgAndSupport(AV_ikur_ua_tau, AV_ikur_ua_inf, PERISYAGUE_BATCH_SUPPORT_tau_ua, PERISYAGUE_BATCH_SUPPORT_gInf_ua)},
    {::ikur_uif, rlScalarAlgAndSupport(AV_ikur_uif_tau, AV_ikur_uif_inf, PERISYAGUE_BATCH_SUPPORT_tau_uif, PERISYAGUE_BATCH_SUPPORT_gInf_uif)},
    {::ikur_uis, rlScalarAlgAndSupport(AV_ikur_uis_tau, AV_ikur_uis_inf, PERISYAGUE_BATCH_SUPPORT_tau_uis, PERISYAGUE_BATCH_SUPPORT_gInf_uis)},
    {::ical_d, rlScalarAlgAndSupport(AV_ical_d_tau, AV_ical_d_inf, PERISYAGUE_BATCH_SUPPORT_tau_d, PERISYAGUE_BATCH_SUPPORT_gInf_d)},
    {::ical_f, rlScalarAlgAndSupport(AV_ical_f_tau, AV_ical_f_inf, PERISYAGUE_BATCH_SUPPORT_tau_f, PERISYAGUE_BATCH_SUPPORT_gInf_f)},
    {::ical_fCa, rlScalarConstTauAlgInfAndSupport(AC_ical_fCa_tau, AV_ical_fCa_inf, PERISYAGUE_BATCH_SUPPORT_tau_fCa, PERISYAGUE_BATCH_SUPPORT_gInf_fCa)},
    {::iclca_qCa, rlScalarLitTauAlgInfAndSupport(2.0, AV_iclca_qCa_inf, PERISYAGUE_BATCH_SUPPORT_tau_qCa, PERISYAGUE_BATCH_SUPPORT_gInf_qCa)},
    {::ryr_u, rlScalarConstTauAlgInfAndSupport(AC_cajsr_u_tau, AV_ryr_u_inf, PERISYAGUE_BATCH_SUPPORT_tau_ryr_u, PERISYAGUE_BATCH_SUPPORT_gInf_ryr_u)},
    {::ryr_w, rlScalarAlgAndSupport(AV_ryr_w_tau, AV_ryr_w_inf, PERISYAGUE_BATCH_SUPPORT_tau_ryr_w, PERISYAGUE_BATCH_SUPPORT_gInf_ryr_w)},
    {::ryr_v, rlSupport(PERISYAGUE_BATCH_SUPPORT_tau_ryr_v, PERISYAGUE_BATCH_SUPPORT_gInf_ryr_v)}
};

struct PerisYagueStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = PerisYagueGates;
    static constexpr int nGates = sizeof(PerisYagueGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = nullptr;
    static constexpr int nFastStates = 0;
    static constexpr const ionicCoupledPair* coupledPairs = nullptr;
    static constexpr int nCoupledPairs = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
