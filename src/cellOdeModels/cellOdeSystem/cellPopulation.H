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

#ifndef cellPopulation_H
#define cellPopulation_H

#include "cellOdeSystem.H"
#include "cellIntegrator.H"
#include "cellDeviceMemory.H"
#include "autoPtr.H"

namespace Foam
{

// The cells of one system over the points of a population, in the storage
// views of the models. The population keeps the inputs and the next
// adaptive step of every point. A fixed-step plan advances batches of
// layout.batch points aligned to the population; an adaptive plan advances
// one point at a time, with one error norm over all its blocks.
class cellPopulation
:
    private cellPointRates
{
    const cellOdeLayout layout_;
    const cellOdeSystem system_;
    const cellIntegrationPlan plan_;
    bool fixed_ = false;
    List<cellOdeInputs> inputs_;
    //- Next adaptive step of every point, in ms
    scalarField steps_;
    mutable scalarField state_;
    scalarField scratch_;
    List<cellSignals> signals_;
    autoPtr<cellPointEquations> equations_;
    autoPtr<cellDeviceMemory> device_;
    std::vector<const int*> deviceMaps_;
    //- The cells are stimulated in their pulse windows (on the device)
    bool pulses_ = false;

    void pointRates
    (
        label i, scalar t, const scalarField& y, scalarField& r
    ) const override
    {
        system_.evaluate(i, t, y, r, inputs_[i]);
    }
    void sample(label i)
    {
        if (layout_.sample) layout_.sample(i, inputs_[i].prescribed);
    }
    void scatter(label i, const UList<scalar>& y);
    void advanceBatch(label first, label count, scalar from, scalar to);
    void advanceDevice(scalar from, scalar to);
    cellDeviceBatch deviceBatch(scalar t) const;

public:
    cellPopulation
    (
        const std::vector<const cellOdeModel*>& models,
        const dictionary& solver,
        const cellOdeLayout& layout,
        const cellIntegrationPlan& plan
    );

    cellPopulation(const cellPopulation&) = delete;
    void operator=(const cellPopulation&) = delete;

    label size() const { return inputs_.size(); }
    label nEqns() const { return system_.size(); }
    unsigned exchanges() const { return layout_.exchanges; }
    cellOdeInputs& inputs(label i) { return inputs_[i]; }

    //- Advance points first to first+count-1, in ms
    void advance(label first, label count, scalar from, scalar to);
    //- Signals of the accepted state of a point at time t, in ms
    cellSignals observe(label i, scalar t);
    //- Whether a fixed-step plan advances all the points on the device.
    //  advance then takes the whole population and the accepted state stays
    //  in the models' device storage.
    bool onDevice() const { return device_.valid(); }
    //- Rate signals of the accepted states at time t, in ms, on the device
    void observeDevice(scalar t);
    //- Device row of signal s, after observeDevice
    void deviceSignal(CouplingSignal s, UList<scalar>& values) const;

    //- Accepted state of a point, valid until the next call
    const scalarField& state(label i) const;
    //- Next adaptive step of a point, in ms
    scalar step(label i) const { return steps_[i]; }
    //- Set the next adaptive step of a point, in ms
    void step(label i, scalar h) { steps_[i] = h; }
    //- Restore the accepted state of a point and its next adaptive step.
    //  A restart that restores both continues exactly as the original run.
    void restore(label i, const UList<scalar>& y, scalar step = GREAT);
};

}
#endif
