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
    Plain data shared by the batched framework and the device kernels of a
    model: the entries of its compile-time state tables (gates, fast states,
    coupled pairs), the kernel to launch and its arguments. Device storage
    is structure of arrays, entry (slot, cell) at slot*N + cell.

Author
    Simao Nieto de Castro, UCD.
\*---------------------------------------------------------------------------*/

#ifndef batchedDeviceKernel_H
#define batchedDeviceKernel_H

#include "StimulusProtocolPOD.H"
#include "batchedRushLarsenEntry.H"

namespace Foam
{

//- Gate of a batched model: Rush-Larsen update of state from the steady
//  state and time constant in its support slots. The entry also says
//  where the scalar evaluation (algebraics or constants) keeps them.
struct ionicGate
{
    int state;
    batchedRushLarsenEntry entry;
};

//- Fast non-gate state: exponential update from the self-derivative in
//  support slot
struct ionicFastState
{
    int state;
    int slot;
};

//- Two fast states advanced together, and the support slots of the 2x2
//  Jacobian of their rates
struct ionicCoupledPair
{
    int a;
    int b;
    int slotAA;
    int slotAB;
    int slotBA;
    int slotBB;
};


//- Kernels a model's device launcher provides
enum class batchedDeviceKernel : int
{
    //- Rates and support at t
    rates,
    //- Rates and support at t, reusing the voltage-only gate support
    ratesReusingVoltageSupport,
    //- Rush-Larsen step over dt from the rates and support
    rushLarsenUpdate,
    //- Rates at t, then an explicit Euler step over dt, in one kernel
    eulerStep,
    //- Rates and support at t, then Im = IionScale*support[IionSlot]
    current,
    //- As current, reusing the voltage-only gate support
    currentReusingVoltageSupport,
    //- Rates and support at t, then the Rush-Larsen step over dt
    rushLarsenStep,
    //- As rushLarsenStep, reusing the voltage-only gate support
    rushLarsenStepReusingVoltageSupport
};


//- Whether a Rush-Larsen step advances stateI by Euler: it is neither a
//  gate, a fast state nor a member of a coupled pair of the state tables
//  Tables (static members nStates, gates, nGates, fastStates, nFastStates,
//  coupledPairs, nCoupledPairs)
template<class Tables, int stateI>
struct batchedEulerState
{
    static constexpr bool evaluate()
    {
        for (int i = 0; i < Tables::nGates; ++i)
        {
            if (Tables::gates[i].state == stateI) return false;
        }
        for (int i = 0; i < Tables::nFastStates; ++i)
        {
            if (Tables::fastStates[i].state == stateI) return false;
        }
        for (int i = 0; i < Tables::nCoupledPairs; ++i)
        {
            if
            (
                Tables::coupledPairs[i].a == stateI
             || Tables::coupledPairs[i].b == stateI
            )
            {
                return false;
            }
        }
        return true;
    }

    static constexpr bool value = evaluate();
};


//- Pulse windows (ms) of cells excited at a given time. A cell is evaluated
//  at inside when the kernel's time is in its window and at after when not
//  (ionicModel::trialTime); on == nullptr evaluates every cell at the
//  kernel's time.
struct batchedPulseWindows
{
    const double* on = nullptr;
    const double* off = nullptr;
    double timeScaleFactor = 1;
    double inside = 0;
    double after = 0;
};


//- Arguments of a device kernel
struct batchedDeviceArgs
{
    double t;
    double dt;
    const double* constants;
    //- Per-cell constants (cell-major, nConstants per cell), or nullptr
    const double* cellConstants;
    int N;
    int nStates;
    double* states;
    double* rates;
    double* support;
    double* Im;
    bool solveVm;
    int vmStateI;
    int IionSlot;
    double IionScale;
    StimulusProtocolPOD stimulus;
    batchedPulseWindows pulse;
};


//- Device launcher of a model, defined in its .cu file
typedef void (*batchedDeviceLauncher)
(
    batchedDeviceKernel kernel,
    const batchedDeviceArgs& args
);

} // End namespace Foam

#endif

// ************************************************************************* //
