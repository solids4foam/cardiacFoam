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
    Compile-time state tables of the batched Grandi model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef GrandiStateTables_H
#define GrandiStateTables_H

#include "Grandi_2011Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate GrandiGates[] =
{
    {::Ikr_xr, rlScalarAlgAndSupport(AV_ikr_xr_tau, AV_ikr_xr_inf, GRANDI_BATCH_SUPPORT_tau_Ikr_xr, GRANDI_BATCH_SUPPORT_gInf_Ikr_xr)},
    {::Iks_xs, rlScalarAlgAndSupport(AV_iks_xs_tau, AV_iks_xs_inf, GRANDI_BATCH_SUPPORT_tau_Iks_xs, GRANDI_BATCH_SUPPORT_gInf_Iks_xs)},
    {::Ikur_ikur_r, rlScalarAlgAndSupport(AV_ikur_r_tau, AV_ikur_r_inf, GRANDI_BATCH_SUPPORT_tau_Ikur_ikur_r, GRANDI_BATCH_SUPPORT_gInf_Ikur_ikur_r)},
    {::Ikur_s, rlScalarAlgAndSupport(AV_ikur_s_tau, AV_ikur_s_inf, GRANDI_BATCH_SUPPORT_tau_Ikur_s, GRANDI_BATCH_SUPPORT_gInf_Ikur_s)},
    {::Ina_h, rlScalarAlgAndSupport(AV_ina_h_tau, AV_ina_h_inf, GRANDI_BATCH_SUPPORT_tau_Ina_h, GRANDI_BATCH_SUPPORT_gInf_Ina_h)},
    {::Ina_j, rlScalarAlgAndSupport(AV_ina_j_tau, AV_ina_j_inf, GRANDI_BATCH_SUPPORT_tau_Ina_j, GRANDI_BATCH_SUPPORT_gInf_Ina_j)},
    {::Ina_m, rlScalarAlgAndSupport(AV_ina_m_tau, AV_ina_m_inf, GRANDI_BATCH_SUPPORT_tau_Ina_m, GRANDI_BATCH_SUPPORT_gInf_Ina_m)},
    {::Inal_hl, rlScalarConstTauAlgInfAndSupport(AC_inal_hl_tau, AV_inal_hl_inf, GRANDI_BATCH_SUPPORT_tau_Inal_hl, GRANDI_BATCH_SUPPORT_gInf_Inal_hl)},
    {::Inal_ml, rlScalarAlgAndSupport(AV_inal_ml_tau, AV_inal_ml_inf, GRANDI_BATCH_SUPPORT_tau_Inal_ml, GRANDI_BATCH_SUPPORT_gInf_Inal_ml)},
    {::Ical_d, rlScalarAlgAndSupport(AV_ical_d_tau, AV_ical_d_inf, GRANDI_BATCH_SUPPORT_tau_Ical_d, GRANDI_BATCH_SUPPORT_gInf_Ical_d)},
    {::Ical_f, rlScalarAlgAndSupport(AV_ical_f_tau, AV_ical_f_inf, GRANDI_BATCH_SUPPORT_tau_Ical_f, GRANDI_BATCH_SUPPORT_gInf_Ical_f)},
    {::Ical_fCaB_jn, rlScalarAlgAndSupport(AV_ical_fCaB_jn_tau, AV_ical_fCaB_jn_inf, GRANDI_BATCH_SUPPORT_tau_Ical_fCaB_jn, GRANDI_BATCH_SUPPORT_gInf_Ical_fCaB_jn)},
    {::Ical_fCaB_sl, rlScalarAlgAndSupport(AV_ical_fCaB_sl_tau, AV_ical_fCaB_sl_inf, GRANDI_BATCH_SUPPORT_tau_Ical_fCaB_sl, GRANDI_BATCH_SUPPORT_gInf_Ical_fCaB_sl)},
    {::Ito_x, rlScalarAlgAndSupport(AV_ito_x_tau, AV_ito_x_inf, GRANDI_BATCH_SUPPORT_tau_Ito_x, GRANDI_BATCH_SUPPORT_gInf_Ito_x)},
    {::Ito_y, rlScalarAlgAndSupport(AV_ito_y_tau, AV_ito_y_inf, GRANDI_BATCH_SUPPORT_tau_Ito_y, GRANDI_BATCH_SUPPORT_gInf_Ito_y)}
};

inline constexpr ionicFastState GrandiFastStates[] =
{
    {::Ca_jn, GRANDI_BATCH_SUPPORT_dfdy_Ca_jn},
    {::Ca_sl, GRANDI_BATCH_SUPPORT_dfdy_Ca_sl}
};

inline constexpr ionicCoupledPair GrandiCoupledPairs[] =
{
    {::Ca_sr, ::Csqn, GRANDI_BATCH_SUPPORT_dfdy_Ca_sr, GRANDI_BATCH_SUPPORT_dfdy_Ca_sr_Csqn, GRANDI_BATCH_SUPPORT_dfdy_Csqn_Ca_sr, GRANDI_BATCH_SUPPORT_dfdy_Csqn}
};

struct GrandiStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = GrandiGates;
    static constexpr int nGates = sizeof(GrandiGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = GrandiFastStates;
    static constexpr int nFastStates = sizeof(GrandiFastStates)/sizeof(ionicFastState);
    static constexpr const ionicCoupledPair* coupledPairs = GrandiCoupledPairs;
    static constexpr int nCoupledPairs = sizeof(GrandiCoupledPairs)/sizeof(ionicCoupledPair);
};

} // End namespace Foam

#endif

// ************************************************************************* //
