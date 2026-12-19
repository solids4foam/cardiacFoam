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

// Optional gate coefficients for a single fixed-step trial.
struct cellGate
{
    scalar steady = 0;
    scalar tau = 0;
};

// Inputs of one cell, constant over a smooth integration interval. The
// caller prescribes the signals that no component provides.
struct cellOdeInputs
{
    bool stimulated = false;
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
    cellGate* gates;   // state-major, local to the range
    unsigned exchanges;
    scalar time;
    const labelList* pointMap = nullptr;
    label point(label lane) const
    {
        return pointMap ? (*pointMap)[first+lane] : first+lane;
    }
};

// Components expose state signals before any rates are evaluated.
// Rate dependencies must admit a single pass in some order.
class cellOdeModel
{
public:
    virtual ~cellOdeModel() = default;

    virtual label cellSize(unsigned exchanges) const = 0;
    virtual void publishBatch(const cellBatch&) const {}
    virtual void batchRates(const cellBatch&) const
    {
        FatalErrorInFunction << "Missing native batch evaluator" << exit(FatalError);
    }
    virtual bool hasGates() const { return false; }
    //- Signals read from the state, known before any rate
    virtual couplingSignalSet stateSignals() const { return 0; }
    //- Signals computed with the rates
    virtual couplingSignalSet rateSignals() const { return 0; }
    //- Signals another component or the caller must supply
    virtual couplingSignalSet requiredSignals(unsigned exchanges) const = 0;

    virtual void initialiseCell(label point, scalar* y, unsigned exchanges) const = 0;
    virtual void publishCell(label point, const scalar*, cellSignals&) const {}

    virtual void cellRates
    (
        label point, scalar t, const scalar* y, scalar* rates,
        const cellOdeInputs&, cellSignals&, unsigned exchanges, cellGate* gates
    ) const = 0;
};

}
#endif
