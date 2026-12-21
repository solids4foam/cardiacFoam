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
    Compile-time state tables of the batched Courtemanche model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef CourtemancheStateTables_H
#define CourtemancheStateTables_H

#include "Courtemanche_1998Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate CourtemancheGates[] =
{
    {::ina_m, rlScalarAlgAndSupport(AV_ina_m_tau, AV_ina_m_inf, COURTEMANCHE_BATCH_SUPPORT_tau_m, COURTEMANCHE_BATCH_SUPPORT_gInf_m)},
    {::ina_h, rlScalarAlgAndSupport(AV_ina_h_tau, AV_ina_h_inf, COURTEMANCHE_BATCH_SUPPORT_tau_h, COURTEMANCHE_BATCH_SUPPORT_gInf_h)},
    {::ina_j, rlScalarAlgAndSupport(AV_ina_j_tau, AV_ina_j_inf, COURTEMANCHE_BATCH_SUPPORT_tau_j, COURTEMANCHE_BATCH_SUPPORT_gInf_j)},
    {::ical_d, rlScalarAlgAndSupport(AV_ical_d_tau, AV_ical_d_inf, COURTEMANCHE_BATCH_SUPPORT_tau_d, COURTEMANCHE_BATCH_SUPPORT_gInf_d)},
    {::ical_f, rlScalarAlgAndSupport(AV_ical_f_tau, AV_ical_f_inf, COURTEMANCHE_BATCH_SUPPORT_tau_f, COURTEMANCHE_BATCH_SUPPORT_gInf_f)},
    {::ical_fCa, rlScalarConstTauAlgInfAndSupport(AC_ical_fCa_tau, AV_ical_fCa_inf, COURTEMANCHE_BATCH_SUPPORT_tau_fCa, COURTEMANCHE_BATCH_SUPPORT_gInf_fCa)},
    {::ito_oa, rlScalarAlgAndSupport(AV_ito_oa_tau, AV_ito_oa_inf, COURTEMANCHE_BATCH_SUPPORT_tau_oa, COURTEMANCHE_BATCH_SUPPORT_gInf_oa)},
    {::ito_oi, rlScalarAlgAndSupport(AV_ito_oi_tau, AV_ito_oi_inf, COURTEMANCHE_BATCH_SUPPORT_tau_oi, COURTEMANCHE_BATCH_SUPPORT_gInf_oi)},
    {::ikur_ua, rlScalarAlgAndSupport(AV_ikur_ua_tau, AV_ikur_ua_inf, COURTEMANCHE_BATCH_SUPPORT_tau_ua, COURTEMANCHE_BATCH_SUPPORT_gInf_ua)},
    {::ikur_ui, rlScalarAlgAndSupport(AV_ikur_ui_tau, AV_ikur_ui_inf, COURTEMANCHE_BATCH_SUPPORT_tau_ui, COURTEMANCHE_BATCH_SUPPORT_gInf_ui)},
    {::ikr_xr, rlScalarAlgAndSupport(AV_ikr_xr_tau, AV_ikr_xr_inf, COURTEMANCHE_BATCH_SUPPORT_tau_xr, COURTEMANCHE_BATCH_SUPPORT_gInf_xr)},
    {::iks_xs, rlScalarAlgAndSupport(AV_iks_xs_tau, AV_iks_xs_inf, COURTEMANCHE_BATCH_SUPPORT_tau_xs, COURTEMANCHE_BATCH_SUPPORT_gInf_xs)},
    {::cajsr_u, rlScalarConstTauAlgInfAndSupport(AC_cajsr_u_tau, AV_cajsr_u_inf, COURTEMANCHE_BATCH_SUPPORT_tau_cajsr_u, COURTEMANCHE_BATCH_SUPPORT_gInf_cajsr_u)},
    {::cajsr_w, rlScalarAlgAndSupport(AV_cajsr_w_tau, AV_cajsr_w_inf, COURTEMANCHE_BATCH_SUPPORT_tau_cajsr_w, COURTEMANCHE_BATCH_SUPPORT_gInf_cajsr_w)},
    {::cajsr_v, rlSupport(COURTEMANCHE_BATCH_SUPPORT_tau_cajsr_v, COURTEMANCHE_BATCH_SUPPORT_gInf_cajsr_v)}
};

struct CourtemancheStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = CourtemancheGates;
    static constexpr int nGates = sizeof(CourtemancheGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = nullptr;
    static constexpr int nFastStates = 0;
    static constexpr const ionicCoupledPair* coupledPairs = nullptr;
    static constexpr int nCoupledPairs = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
