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
    Compile-time state tables of the batched TTP06 model: its gates, read by
    the host update and expanded into the device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef TTP06StateTables_H
#define TTP06StateTables_H

#include "TTP06_2006Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate TTP06Gates[] =
{
    {::Xr1,   rlScalarAlgAndSupport(AV_tau_xr1,   AV_xr1_inf,   TTP06_BATCH_SUPPORT_tau_xr1,   TTP06_BATCH_SUPPORT_gInf_xr1)},
    {::Xr2,   rlScalarAlgAndSupport(AV_tau_xr2,   AV_xr2_inf,   TTP06_BATCH_SUPPORT_tau_xr2,   TTP06_BATCH_SUPPORT_gInf_xr2)},
    {::Xs,    rlScalarAlgAndSupport(AV_tau_xs,    AV_xs_inf,    TTP06_BATCH_SUPPORT_tau_xs,    TTP06_BATCH_SUPPORT_gInf_xs)},
    {::m,     rlScalarAlgAndSupport(AV_tau_m,     AV_m_inf,     TTP06_BATCH_SUPPORT_tau_m,     TTP06_BATCH_SUPPORT_gInf_m)},
    {::h,     rlScalarAlgAndSupport(AV_tau_h,     AV_h_inf,     TTP06_BATCH_SUPPORT_tau_h,     TTP06_BATCH_SUPPORT_gInf_h)},
    {::j,     rlScalarAlgAndSupport(AV_tau_j,     AV_j_inf,     TTP06_BATCH_SUPPORT_tau_j,     TTP06_BATCH_SUPPORT_gInf_j)},
    {::d,     rlScalarAlgAndSupport(AV_tau_d,     AV_d_inf,     TTP06_BATCH_SUPPORT_tau_d,     TTP06_BATCH_SUPPORT_gInf_d)},
    {::f,     rlScalarAlgAndSupport(AV_tau_f,     AV_f_inf,     TTP06_BATCH_SUPPORT_tau_f,     TTP06_BATCH_SUPPORT_gInf_f)},
    {::f2,    rlScalarAlgAndSupport(AV_tau_f2,    AV_f2_inf,    TTP06_BATCH_SUPPORT_tau_f2,    TTP06_BATCH_SUPPORT_gInf_f2)},
    {::fCass, rlScalarAlgAndSupport(AV_tau_fCass, AV_fCass_inf, TTP06_BATCH_SUPPORT_tau_fCass, TTP06_BATCH_SUPPORT_gInf_fCass)},
    {::s,     rlScalarAlgAndSupport(AV_tau_s,     AV_s_inf,     TTP06_BATCH_SUPPORT_tau_s,     TTP06_BATCH_SUPPORT_gInf_s)},
    {::r,     rlScalarAlgAndSupport(AV_tau_r,     AV_r_inf,     TTP06_BATCH_SUPPORT_tau_r,     TTP06_BATCH_SUPPORT_gInf_r)}
};

struct TTP06StateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = TTP06Gates;
    static constexpr int nGates = sizeof(TTP06Gates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = nullptr;
    static constexpr int nFastStates = 0;
    static constexpr const ionicCoupledPair* coupledPairs = nullptr;
    static constexpr int nCoupledPairs = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
