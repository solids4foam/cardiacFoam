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
    Compile-time state tables of the batched Stewart model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef StewartStateTables_H
#define StewartStateTables_H

#include "Stewart_2009Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate StewartGates[] =
{
    {::Ihyperpolarization_activated_current_y_gate_y, rlScalarAlgAndSupport(AV_tau_y, AV_y_inf, STEWART_BATCH_SUPPORT_tau_y, STEWART_BATCH_SUPPORT_gInf_y)},
    {::Irapid_time_dependent_potassium_current_Xr1_gate_Xr1, rlScalarAlgAndSupport(AV_tau_xr1, AV_xr1_inf, STEWART_BATCH_SUPPORT_tau_xr1, STEWART_BATCH_SUPPORT_gInf_xr1)},
    {::Irapid_time_dependent_potassium_current_Xr2_gate_Xr2, rlScalarAlgAndSupport(AV_tau_xr2, AV_xr2_inf, STEWART_BATCH_SUPPORT_tau_xr2, STEWART_BATCH_SUPPORT_gInf_xr2)},
    {::Islow_time_dependent_potassium_current_Xs_gate_Xs, rlScalarAlgAndSupport(AV_tau_xs, AV_xs_inf, STEWART_BATCH_SUPPORT_tau_xs, STEWART_BATCH_SUPPORT_gInf_xs)},
    {::Ifast_sodium_current_m_gate_m, rlScalarAlgAndSupport(AV_tau_m, AV_m_inf, STEWART_BATCH_SUPPORT_tau_m, STEWART_BATCH_SUPPORT_gInf_m)},
    {::Ifast_sodium_current_h_gate_h, rlScalarAlgAndSupport(AV_tau_h, AV_h_inf, STEWART_BATCH_SUPPORT_tau_h, STEWART_BATCH_SUPPORT_gInf_h)},
    {::Ifast_sodium_current_j_gate_j, rlScalarAlgAndSupport(AV_tau_j, AV_j_inf, STEWART_BATCH_SUPPORT_tau_j, STEWART_BATCH_SUPPORT_gInf_j)},
    {::IL_type_Ca_current_d_gate_d, rlScalarAlgAndSupport(AV_tau_d, AV_d_inf, STEWART_BATCH_SUPPORT_tau_d, STEWART_BATCH_SUPPORT_gInf_d)},
    {::IL_type_Ca_current_f_gate_f, rlScalarAlgAndSupport(AV_tau_f, AV_f_inf, STEWART_BATCH_SUPPORT_tau_f, STEWART_BATCH_SUPPORT_gInf_f)},
    {::IL_type_Ca_current_f2_gate_f2, rlScalarAlgAndSupport(AV_tau_f2, AV_f2_inf, STEWART_BATCH_SUPPORT_tau_f2, STEWART_BATCH_SUPPORT_gInf_f2)},
    {::IL_type_Ca_current_fCass_gate_fCass, rlScalarAlgAndSupport(AV_tau_fCass, AV_fCass_inf, STEWART_BATCH_SUPPORT_tau_fCass, STEWART_BATCH_SUPPORT_gInf_fCass)},
    {::Itransient_outward_current_s_gate_s, rlScalarAlgAndSupport(AV_tau_s, AV_s_inf, STEWART_BATCH_SUPPORT_tau_s, STEWART_BATCH_SUPPORT_gInf_s)},
    {::Itransient_outward_current_r_gate_r, rlScalarAlgAndSupport(AV_tau_r, AV_r_inf, STEWART_BATCH_SUPPORT_tau_r, STEWART_BATCH_SUPPORT_gInf_r)}
};

struct StewartStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = StewartGates;
    static constexpr int nGates = sizeof(StewartGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = nullptr;
    static constexpr int nFastStates = 0;
    static constexpr const ionicCoupledPair* coupledPairs = nullptr;
    static constexpr int nCoupledPairs = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
