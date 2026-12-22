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
    Description of an ionic model family: sizes and names for the
    ionicModel base and output consumers, and for a batched model the
    support layout, the per-state update tables and the device kernels
    that the batched framework drives on the host and on the device.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef ionicModelFamilyInfo_H
#define ionicModelFamilyInfo_H

#include "label.H"
#include "scalar.H"
#include "ionicModelIO.H"
#include "batchedDeviceKernel.H"

namespace Foam
{

class dictionary;

//- Device-only kernel variants of a batched model
namespace batchedDeviceVariant
{
    //- Euler rates and update in one kernel
    constexpr unsigned fusedEuler = 1u;
    //- fusedEuler when the dictionary sets batchedEulerFusion
    constexpr unsigned fusedEulerOnRequest = 2u;
    //- Rush-Larsen rates and update in one kernel when the dictionary sets
    //  batchedRushLarsenFusion; the Euler and RL endpoints use the current
    //  kernel
    constexpr unsigned fusedRushLarsenOnRequest = 4u;
    //- Substeps after the first reuse the voltage-only gate support when
    //  the voltage is fixed over the step
    constexpr unsigned reuseVoltageGateSupport = 8u;
}

typedef void (*batchedInitConsts)
(
    double* constants,
    double* rates,
    double* states,
    label tissue,
    label sex,
    const dictionary& dict
);

struct ionicModelFamilyInfo
{
    label nConstants;
    label nStates;
    label nAlgebraics;
    const char* const* constantNames;
    const char* const* stateNames;
    const char* const* algebraicNames;
    label voltageStateI;
    //- State of intracellular calcium (mM) under the model's own name,
    //  or -1 for a model without calcium
    label calciumStateI = -1;
    // Native time is ms/timeDivisor. Voltage is (mV + offsetMv)/spanMv.
    scalar timeDivisor = 1;
    scalar spanMv = 1;
    scalar offsetMv = 0;
    ionicModelIO::VmTransform vmTransform = nullptr;

    // Batched models

    //- Support values per cell, and the support slot of the ionic current
    //  with its scale to the current returned to the tissue
    label nSupport = 0;
    label IionSlot = -1;
    scalar IionScale = 1;
    const ionicGate* gates = nullptr;
    label nGates = 0;
    const ionicFastState* fastStates = nullptr;
    label nFastStates = 0;
    const ionicCoupledPair* coupledPairs = nullptr;
    label nCoupledPairs = 0;
    batchedInitConsts initConsts = nullptr;
    //- Device kernels, nullptr without CUDA
    batchedDeviceLauncher deviceLauncher = nullptr;
    unsigned deviceVariants = 0;

    //- Signals of other models (couplingSignalBit) the model's equations
    //  read when the case selects them
    unsigned takesSignals = 0;

    //- Gate, fast-state and coupled-pair tables of the model, from its
    //  compile-time state tables
    template<class Tables>
    void setStateTables()
    {
        gates = Tables::gates;
        nGates = Tables::nGates;
        fastStates = Tables::fastStates;
        nFastStates = Tables::nFastStates;
        coupledPairs = Tables::coupledPairs;
        nCoupledPairs = Tables::nCoupledPairs;
    }

    bool hasDeviceVariant(const unsigned variant) const
    {
        return deviceVariants & variant;
    }

    // Preserve the arithmetic order of each backend at the PDE boundary.
    scalar timeScale() const { return 1000/timeDivisor; }
    scalar modelTime(scalar seconds) const { return seconds*1000/timeDivisor; }
    scalar vmInputScale() const { return 1000/spanMv; }
    scalar vmInputOffset() const { return offsetMv/spanMv; }
    scalar prescribedVm(scalar volts) const { return (volts*1000 + offsetMv)/spanMv; }
    scalar voltageMv(const scalarField& state) const
    {
        return state[voltageStateI]*spanMv - offsetMv;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
