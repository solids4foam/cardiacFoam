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

#include "cellPopulation.H"

namespace Foam
{

cellPopulation::cellPopulation
(
    const std::vector<const cellOdeModel*>& models,
    const dictionary& solver,
    const cellOdeLayout& layout,
    const cellIntegrationPlan& plan
)
:
    layout_(layout),
    system_(models, layout),
    plan_(plan),
    inputs_(layout.points),
    steps_(layout.points, GREAT),
    state_(system_.size()),
    scratch_(system_.size())
{
    fixed_ = !plan.components.empty()
        && plan.components.front().scheme != cellComponentIntegrator::adaptive;
    for (size_t b=0; b<models.size(); ++b)
    {
        const auto& v = layout.storage[b];
        const label n = models[b]->cellSize(layout.exchanges);
        if
        (
            (v.pointMap ? v.pointMap->size() : v.points) < layout.points
         || (fixed_ && v.rows)
         || v.size() != n
         || (
                layout.points
             && (
                    (v.rows ? v.rows->size()!=v.points : !v.states)
                 || (fixed_ && !v.rates)
                 || (!v.rows && (v.pointStride < 1 || v.stateStride < 1))
                )
            )
        )
            FatalErrorInFunction << "Invalid model storage" << exit(FatalError);
        if (v.rows || v.pointMap)
        {
            for (label i=0; i<layout.points; ++i)
            {
                const label p = v.point(i);
                if (p < 0 || p >= v.points)
                    FatalErrorInFunction << "Invalid mapped point" << exit(FatalError);
                if (v.rows && (!v.rows->set(p) || (*v.rows)[p].size() != v.width))
                    FatalErrorInFunction << "Invalid state row" << exit(FatalError);
            }
        }
        for (label j=0; j<n; ++j)
            if (v.slot(j)<0 || v.slot(j)>=v.width)
                FatalErrorInFunction << "Invalid state slot" << exit(FatalError);
    }
    if (fixed_)
    {
        signals_.setSize(layout.batch);
        if (layout.device)
        {
            std::vector<const labelList*> maps;
            for (const auto& v : layout.storage) maps.push_back(v.pointMap);
            device_.reset(new cellDeviceMemory(layout.points, maps));
            for (size_t b=0; b<maps.size(); ++b)
                deviceMaps_.push_back(device_->map(b));
        }
        return;
    }
    equations_.reset(new cellPointEquations(*this, nEqns(), solver, plan));
}

const scalarField& cellPopulation::state(label i) const
{
    label offset = 0;
    for (const auto& v : layout_.storage)
        for (label j=0; j<v.size(); ++j)
            state_[offset++] = v.value(i, j);
    return state_;
}

void cellPopulation::scatter(label i, const UList<scalar>& y)
{
    label offset = 0;
    for (const auto& v : layout_.storage)
    {
        for (label j=0; j<v.size(); ++j)
            v.value(i, j) = y[offset++];
        if (v.changed) v.changed();
    }
}

void cellPopulation::restore(label i, const UList<scalar>& y, scalar step)
{
    scatter(i, y);
    steps_[i] = step;
}

void cellPopulation::advance(label first, label count, scalar from, scalar to)
{
    if (device_.valid())
    {
        if (first != 0 || count != size())
            FatalErrorInFunction << "A population on the device advances all"
                << " its points" << exit(FatalError);
        advanceDevice(from, to);
        return;
    }
    if (fixed_)
    {
        for (label begin=first; begin<first+count;)
        {
            const label end = min(first+count, (begin/layout_.batch+1)*layout_.batch);
            advanceBatch(begin, end-begin, from, to);
            begin = end;
        }
        return;
    }
    for (label i=first; i<first+count; ++i)
    {
        scalar& step = steps_[i];
        step = min(step, to-from);
        sample(i);
        state(i);
        equations_->solve(i, from, to, state_, step);
        scatter(i, state_);
    }
}

void cellPopulation::advanceBatch(label first, label count, scalar from, scalar to)
{
    for (label i=first; i<first+count; ++i) sample(i);
    cellBatch batch
    {
        first, count, inputs_.cdata()+first, signals_.data(),
        layout_.exchanges, from
    };
    plan_.advanceSubsteps
    (
        from, (to-from)/plan_.substeps,
        [&](label k, scalar t)
        {
            batch.substep = k;
            batch.time = t;
            system_.evaluateBatch(batch);
        },
        [&](size_t b, const cellComponentIntegrator& block, scalar dt)
        {
            system_.advanceBatch(b, batch, dt, block.scheme);
        }
    );
    for (const auto& v : layout_.storage)
        if (v.changed) v.changed();
}

cellDeviceBatch cellPopulation::deviceBatch(scalar t) const
{
    cellDeviceBatch batch;
    batch.count = size();
    batch.signals = device_->signals();
    batch.time = t;
    batch.exchanges = layout_.exchanges;
    if (pulses_)
    {
        batch.stimulusOn = device_->stimulusOn();
        batch.stimulusOff = device_->stimulusOff();
    }
    return batch;
}

void cellPopulation::advanceDevice(scalar from, scalar to)
{
    const label n = size();
    if (!n) return;
    scalarField row(n);
    for (label i=0; i<n; ++i) sample(i);
    for (int s=0; s<nCouplingSignals; ++s)
    {
        if (!(layout_.prescribed & (1u << s))) continue;
        for (label i=0; i<n; ++i) row[i] = inputs_[i].prescribed.value[s];
        device_->upload(CouplingSignal(s), row);
    }
    // Cells excited at a given time are stimulated in their pulse windows;
    // all cells of a population share how they are stimulated.
    pulses_ = !inputs_[0].useProtocol && !inputs_[0].prescribedVoltage;
    if (pulses_)
    {
        scalarField off(n);
        for (label i=0; i<n; ++i)
        {
            row[i] = inputs_[i].stimulusOn;
            off[i] = inputs_[i].stimulusOff;
        }
        device_->uploadPulses(row, off);
    }
    cellDeviceBatch batch = deviceBatch(from);
    plan_.advanceSubsteps
    (
        from, (to-from)/plan_.substeps,
        [&](label k, scalar t)
        {
            batch.substep = k;
            batch.time = t;
            system_.evaluateDevice(batch, deviceMaps_);
        },
        [&](size_t b, const cellComponentIntegrator& block, scalar dt)
        {
            system_.advanceDevice(b, batch, deviceMaps_, dt, block.scheme);
        }
    );
    for (const auto& v : layout_.storage)
        if (v.changed) v.changed();
}

void cellPopulation::observeDevice(scalar t)
{
    if (!size()) return;
    cellDeviceBatch batch = deviceBatch(t);
    batch.observe = true;
    system_.evaluateDevice(batch, deviceMaps_);
}

void cellPopulation::deviceSignal(CouplingSignal s, UList<scalar>& values) const
{
    device_->download(s, values);
}

cellSignals cellPopulation::observe(label i, scalar t)
{
    sample(i);
    return system_.evaluate(i, t, state(i), scratch_, inputs_[i], true);
}

}
