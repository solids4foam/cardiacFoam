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
    Compile-time state tables of the batched AlievPanfilov model: its gates, fast
    states and coupled pairs, read by the host update and expanded into the
    device Rush-Larsen step.
\*---------------------------------------------------------------------------*/

#ifndef AlievPanfilovStateTables_H
#define AlievPanfilovStateTables_H

#include "AlievPanfilov_1996Batch.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

inline constexpr ionicGate AlievPanfilovGates[] =
{
    {::recovery_r, rlSupport(ALIEVPANFILOV_BATCH_SUPPORT_tau_recovery_r, ALIEVPANFILOV_BATCH_SUPPORT_gInf_recovery_r)}
};

struct AlievPanfilovStateTables
{
    static constexpr int nStates = NUM_STATES;
    static constexpr const ionicGate* gates = AlievPanfilovGates;
    static constexpr int nGates = sizeof(AlievPanfilovGates)/sizeof(ionicGate);
    static constexpr const ionicFastState* fastStates = nullptr;
    static constexpr int nFastStates = 0;
    static constexpr const ionicCoupledPair* coupledPairs = nullptr;
    static constexpr int nCoupledPairs = 0;
};

} // End namespace Foam

#endif

// ************************************************************************* //
