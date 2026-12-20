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
    Compile-time state tables of the batched Gaur model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef GaurStateTables_H
#define GaurStateTables_H

#include "Gaur_2021Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate GaurGates[] =
{
    {::I_Na_m, rlScalarAlgAndSupport(AV_tau_m, AV_m_inf, GAUR_BATCH_SUPPORT_tau_m, GAUR_BATCH_SUPPORT_gInf_m)},
    {::I_Na_h, rlScalarAlgAndSupport(AV_tau_h, AV_h_inf, GAUR_BATCH_SUPPORT_tau_h, GAUR_BATCH_SUPPORT_gInf_h)},
    {::I_Na_j, rlScalarAlgAndSupport(AV_tau_j, AV_j_inf, GAUR_BATCH_SUPPORT_tau_j, GAUR_BATCH_SUPPORT_gInf_j)},
    {::INaL_ml, rlScalarAlgAndSupport(AV_tau_ml, AV_ml_inf, GAUR_BATCH_SUPPORT_tau_ml, GAUR_BATCH_SUPPORT_gInf_ml)},
    {::INaL_hl, rlScalarConstTauAlgInfAndSupport(AC_tau_hl, AV_hl_inf, GAUR_BATCH_SUPPORT_tau_hl, GAUR_BATCH_SUPPORT_gInf_hl)},
    {::ICaL_d, rlScalarAlgAndSupport(AV_tau_d, AV_d_inf, GAUR_BATCH_SUPPORT_tau_d, GAUR_BATCH_SUPPORT_gInf_d)},
    {::ICaL_fca, rlScalarAlgAndSupport(AV_tau_fca, AV_fca_inf, GAUR_BATCH_SUPPORT_tau_fca, GAUR_BATCH_SUPPORT_gInf_fca)},
    {::ICaL_ff, rlScalarAlgAndSupport(AV_tau_ff, AV_ff_inf, GAUR_BATCH_SUPPORT_tau_ff, GAUR_BATCH_SUPPORT_gInf_ff)},
    {::ICaL_fs, rlScalarAlgAndSupport(AV_tau_fs, AV_fs_inf, GAUR_BATCH_SUPPORT_tau_fs, GAUR_BATCH_SUPPORT_gInf_fs)},
    {::IKr_xr, rlScalarAlgAndSupport(AV_tau_xr, AV_xr_inf, GAUR_BATCH_SUPPORT_tau_xr, GAUR_BATCH_SUPPORT_gInf_xr)},
    {::IKs_xs1, rlScalarAlgAndSupport(AV_tau_xs1, AV_xs1_inf, GAUR_BATCH_SUPPORT_tau_xs1, GAUR_BATCH_SUPPORT_gInf_xs1)},
    {::IKs_xs2, rlScalarAlgAndSupport(AV_tau_xs2, AV_xs2_inf, GAUR_BATCH_SUPPORT_tau_xs2, GAUR_BATCH_SUPPORT_gInf_xs2)},
    {::CICR_Jrel1, rlScalarAlgAndSupport(AV_tau_Jrel1, AV_Jrel1_inf, GAUR_BATCH_SUPPORT_tau_Jrel1, GAUR_BATCH_SUPPORT_gInf_Jrel1)},
    {::CICR_Jrel2, rlScalarAlgAndSupport(AV_tau_Jrel2, AV_Jrel2_inf, GAUR_BATCH_SUPPORT_tau_Jrel2, GAUR_BATCH_SUPPORT_gInf_Jrel2)},
    {::ITo_aa, rlSupport(GAUR_BATCH_SUPPORT_tau_aa, GAUR_BATCH_SUPPORT_gInf_aa)}
};

struct GaurStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = GaurGates;
    static constexpr int nGates = sizeof(GaurGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = nullptr;
    static constexpr int nFastStates = 0;
    static constexpr const ionicCoupledPair* coupledPairs = nullptr;
    static constexpr int nCoupledPairs = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
