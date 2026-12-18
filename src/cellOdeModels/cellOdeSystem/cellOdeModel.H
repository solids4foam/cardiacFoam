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
#include <functional>

namespace Foam
{

// Values live for one trial evaluation. Time is in ms. A positive binding
// rate increases fractional occupancy. The receiving pool owns its capacity.
struct cellOdeCoupling
{
    enum signal : unsigned
    {
        voltage = 1, calcium = 2, occupancyRate = 4, tension = 8
    };

    scalar Vm = 0;           // mV
    scalar Cai = 0;          // mM
    scalar binding = 0;      // 1/ms
    scalar Ta = 0;           // kPa
};

// Optional gate coefficients for a single fixed-step trial.
struct cellGate
{
    scalar steady = 0;
    scalar tau = 0;
};

// Prescribed inputs are constant over a smooth integration interval.
struct cellOdeInputs
{
    scalar stretch = 1;
    scalar stretchRate = 0;  // 1/ms
    bool stimulated = false;
    bool useProtocol = false;  // evaluate the native pulse train at trial time
    bool prescribedVoltage = false;
    scalar voltageRate = 0;    // mV/ms
    cellOdeCoupling prescribed;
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
    cellOdeCoupling* signals;
    cellGate* gates;   // state-major, local to the range
    unsigned links;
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

    virtual label cellSize(unsigned links) const = 0;
    virtual void publishBatch(const cellBatch&) const {}
    virtual void batchRates(const cellBatch&) const
    {
        FatalErrorInFunction << "Missing native batch evaluator" << exit(FatalError);
    }
    virtual bool hasGates() const { return false; }
    virtual unsigned stateSignals() const { return 0; }
    virtual unsigned rateSignals() const { return 0; }
    virtual unsigned requiredSignals(unsigned links) const = 0;

    virtual void initialiseCell(label point, scalar* y, unsigned links) const = 0;
    virtual void publishCell(const scalar*, cellOdeCoupling&) const {}

    virtual void cellRates
    (
        label point, scalar t, const scalar* y, scalar* rates,
        const cellOdeInputs&, cellOdeCoupling&, unsigned links, cellGate* gates
    ) const = 0;
};

}
#endif
