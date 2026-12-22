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

\*---------------------------------------------------------------------------*/

#ifndef cellOdeModel_H
#define cellOdeModel_H

#include "scalarField.H"
#include "PtrList.H"
#include "labelList.H"
#include "couplingSignal.H"
#include <functional>
#include <string>

namespace Foam
{

// Signal values of one trial evaluation, in the units of CouplingSignal.
// Time is in ms.
struct cellSignals
{
    scalar value[nCouplingSignals] = {};

    scalar& operator[](const CouplingSignal s) { return value[int(s)]; }
    scalar operator[](const CouplingSignal s) const { return value[int(s)]; }
};

//- Names of the signals in a set, for messages
inline std::string couplingSignalNames(const couplingSignalSet set)
{
    std::string names;
    for (int i=0; i<nCouplingSignals; ++i)
    {
        if (set & (1u << i))
        {
            if (!names.empty()) names += ", ";
            names += couplingSignalName(CouplingSignal(i));
        }
    }
    return names;
}

// Numerical method of a block: an adaptive ODESolver, or the fixed-step
// euler, RL1 (rushLarsen) and RL2 (rushLarsen2) of ODESolver
struct cellOdeMethods
{
    enum method { adaptive, euler, rushLarsen, rushLarsen2 };
};

// Inputs of one cell, constant over a smooth integration interval. The
// caller prescribes the signals that no component provides.
struct cellOdeInputs
{
    //- Pulse window (ms) of a cell excited at a given time: stimulated at
    //  the trial times t with on <= t < off
    scalar stimulusOn = GREAT;
    scalar stimulusOff = GREAT;
    bool useProtocol = false;  // evaluate the native pulse train at trial time
    bool prescribedVoltage = false;
    scalar voltageRate = 0;    // mV/ms
    cellSignals prescribed;

    //- Unit fibre stretch at rest
    cellOdeInputs() { prescribed[CouplingSignal::STRETCH] = 1; }
};

// Non-owning view of native point rows or state-major arrays. Only the
// selected states are integrated. The model retains its full IO layout.
struct cellStateView
{
    PtrList<scalarField>* rows = nullptr;
    scalar* states = nullptr;
    scalar* rates = nullptr;
    label points = 0;
    label width = 0;
    label pointStride = 1;
    label stateStride = 0;
    // Optional member-local to native point mapping, owned by the population.
    const labelList* pointMap = nullptr;
    label point(label i) const { return pointMap ? (*pointMap)[i] : i; }
    labelList active;
    std::function<void()> changed;

    label size() const { return active.empty() ? width : active.size(); }
    label slot(label j) const { return active.empty() ? j : active[j]; }
    label offset(label i, label j) const
    {
        return slot(j)*stateStride + point(i)*pointStride;
    }
    scalar& value(label i, label j) const
    {
        return rows ? (*rows)[point(i)][slot(j)] : states[offset(i, j)];
    }
    scalar rate(label i, label j) const { return rates[offset(i, j)]; }
};

// Per-lane inputs and outputs for a contiguous range of population indices.
struct cellBatch
{
    label first, count;
    const cellOdeInputs* inputs;
    cellSignals* signals;
    unsigned exchanges;
    scalar time;
    // Storage of the evaluated model, set by the system for each model
    const cellStateView* view = nullptr;
    // Fixed-step plans: substep of the interval
    label substep = 0;
    label point(label lane) const { return view->point(first+lane); }
};

// Lanes of a population advanced on the device, one thread per lane. The
// population owns the signal rows on the device, signal-major: the row of
// signal s holds count values from signals + s*count. A model's states stay
// in its own device storage; pointMap (device) takes a lane to the model's
// point, or is nullptr when lane and point coincide.
struct cellDeviceBatch
{
    label count = 0;
    double* signals = nullptr;
    const int* pointMap = nullptr;
    scalar time = 0;
    label substep = 0;
    unsigned exchanges = 0;
    //- Evaluation of the accepted state at the end of the interval
    bool observe = false;
    //- Pulse windows (ms) of the cells excited at a given time
    //  (cellOdeInputs::stimulusOn, stimulusOff), by lane, or nullptr when
    //  every cell follows its model's protocol or a prescribed voltage. All
    //  cells of a population are stimulated the same way.
    const double* stimulusOn = nullptr;
    const double* stimulusOff = nullptr;
    double* row(const CouplingSignal s) const { return signals + int(s)*count; }
};

// Components expose state signals before any rates are evaluated.
// Rate dependencies must admit a single pass in some order.
class cellOdeModel
{
public:
    virtual ~cellOdeModel() = default;

    virtual label cellSize(unsigned exchanges) const = 0;
    //- Publish the state signals of a range. The default gathers each
    //  lane from the storage view and calls publishCell.
    virtual void publishBatch(const cellBatch&) const;
    //- Rates of a range at batch.time, written to the storage view, and
    //  the rate signals. The default gathers each lane and calls cellRates.
    //  A model with state signals only may evaluate in advanceBatch.
    virtual void batchRates(const cellBatch&) const;
    //- Advance the states of a range over h (ms) from the substep start,
    //  with the signals of the substep. Each model owns its update rule;
    //  the default is explicit Euler with the rates of batchRates.
    virtual void advanceBatch
    (
        const cellBatch&, scalar h, cellOdeMethods::method
    ) const;
    //- Whether the model integrates its block with method m in a system
    //  with these exchanges. The default: adaptive and euler.
    virtual bool supports(cellOdeMethods::method m, unsigned exchanges) const
    {
        return m == cellOdeMethods::adaptive || m == cellOdeMethods::euler;
    }
    //- Whether the model integrates its block with method m on the device,
    //  from its own device storage, when it is on the device
    //  (cellComponent::onDevice). The device stages below are called only
    //  for such a model, for all lanes of the population at once.
    virtual bool supportsDevice(cellOdeMethods::method, unsigned) const
    {
        return false;
    }
    virtual void publishDevice(const cellDeviceBatch&) const {}
    virtual void ratesDevice(const cellDeviceBatch&) const {}
    virtual void advanceDevice
    (
        const cellDeviceBatch&, scalar h, cellOdeMethods::method
    ) const {}

    //- Signals read from the state, known before any rate
    virtual couplingSignalSet stateSignals() const { return 0; }
    //- Signals computed with the rates
    virtual couplingSignalSet rateSignals() const { return 0; }
    //- Signals another component or the caller must supply
    virtual couplingSignalSet requiredSignals(unsigned exchanges) const = 0;

    virtual void publishCell(const scalar*, cellSignals&) const {}

    virtual void cellRates
    (
        label point, scalar t, const scalar* y, scalar* rates,
        const cellOdeInputs&, cellSignals&, unsigned exchanges
    ) const = 0;
};

}
#endif
