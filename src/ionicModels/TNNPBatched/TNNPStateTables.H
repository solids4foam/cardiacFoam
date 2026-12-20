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
    Compile-time state tables of the batched TNNP model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef TNNPStateTables_H
#define TNNPStateTables_H

#include "TNNP_2004Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate TNNPGates[] =
{
    {::Xr1, rlScalarAlgAndSupport(tau_xr1, xr1_inf, TNNP_BATCH_SUPPORT_tau_xr1, TNNP_BATCH_SUPPORT_gInf_xr1)},
    {::Xr2, rlScalarAlgAndSupport(tau_xr2, xr2_inf, TNNP_BATCH_SUPPORT_tau_xr2, TNNP_BATCH_SUPPORT_gInf_xr2)},
    {::Xs,  rlScalarAlgAndSupport(tau_xs,  xs_inf,  TNNP_BATCH_SUPPORT_tau_xs,  TNNP_BATCH_SUPPORT_gInf_xs)},
    {::m,   rlScalarAlgAndSupport(tau_m,   m_inf,   TNNP_BATCH_SUPPORT_tau_m,   TNNP_BATCH_SUPPORT_gInf_m)},
    {::h,   rlScalarAlgAndSupport(tau_h,   h_inf,   TNNP_BATCH_SUPPORT_tau_h,   TNNP_BATCH_SUPPORT_gInf_h)},
    {::j,   rlScalarAlgAndSupport(tau_j,   j_inf,   TNNP_BATCH_SUPPORT_tau_j,   TNNP_BATCH_SUPPORT_gInf_j)},
    {::d,   rlScalarAlgAndSupport(tau_d,   d_inf,   TNNP_BATCH_SUPPORT_tau_d,   TNNP_BATCH_SUPPORT_gInf_d)},
    {::f,   rlScalarAlgAndSupport(tau_f,   f_inf,   TNNP_BATCH_SUPPORT_tau_f,   TNNP_BATCH_SUPPORT_gInf_f)},
    {::s,   rlScalarAlgAndSupport(tau_s,   s_inf,   TNNP_BATCH_SUPPORT_tau_s,   TNNP_BATCH_SUPPORT_gInf_s)},
    {::r,   rlScalarAlgAndSupport(tau_r,   r_inf,   TNNP_BATCH_SUPPORT_tau_r,   TNNP_BATCH_SUPPORT_gInf_r)}
};

struct TNNPStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = TNNPGates;
    static constexpr int nGates = sizeof(TNNPGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = nullptr;
    static constexpr int nFastStates = 0;
    static constexpr const ionicCoupledPair* coupledPairs = nullptr;
    static constexpr int nCoupledPairs = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
