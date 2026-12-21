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
    Compile-time state tables of the batched BuenoOrovio model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef BuenoOrovioStateTables_H
#define BuenoOrovioStateTables_H

#include "BuenoOrovio_2008Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate BuenoOrovioGates[] =
{
    {::v, rlSupport(BO_BATCH_SUPPORT_tau_v, BO_BATCH_SUPPORT_gInf_v)},
    {::w, rlSupport(BO_BATCH_SUPPORT_tau_w, BO_BATCH_SUPPORT_gInf_w)},
    {::s, rlSupport(BO_BATCH_SUPPORT_tau_s, BO_BATCH_SUPPORT_gInf_s)}
};

struct BuenoOrovioStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = BuenoOrovioGates;
    static constexpr int nGates = sizeof(BuenoOrovioGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = nullptr;
    static constexpr int nFastStates = 0;
    static constexpr const ionicCoupledPair* coupledPairs = nullptr;
    static constexpr int nCoupledPairs = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
