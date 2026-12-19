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

#include "cellOdeSystem.H"

namespace Foam
{

cellOdeSystem::cellOdeSystem
(
    const std::vector<const cellOdeModel*>& models,
    const cellOdeLayout& layout
)
:
    exchanges_(layout.exchanges)
{
    if (models.empty() || (!layout.storage.empty() && layout.storage.size() != models.size()))
    {
        FatalErrorInFunction << "A cell system needs at least one model and"
            << " one storage view per model; got " << label(models.size())
            << " models and " << label(layout.storage.size()) << " views"
            << exit(FatalError);
    }
    couplingSignalSet available = layout.prescribed, provided = available, needed = 0;
    for (const auto* m : models)
    {
        if (!m || m->cellSize(layout.exchanges) < 1)
        {
            FatalErrorInFunction << "Cell model " << label(blocks_.size())
                << " is null or has no state for the selected exchanges"
                << exit(FatalError);
        }
        const couplingSignalSet signals = m->stateSignals() | m->rateSignals();
        if ((provided & signals) || (m->stateSignals() & m->rateSignals()))
        {
            FatalErrorInFunction << "Cell model " << label(blocks_.size())
                << " provides "
                << couplingSignalNames
                   (
                       (provided & signals)
                     | (m->stateSignals() & m->rateSignals())
                   )
                << ", which another model, the caller or the model itself"
                << " already provides" << exit(FatalError);
        }
        provided |= signals;
        available |= m->stateSignals();
        needed |= m->requiredSignals(layout.exchanges);
        const auto* map = layout.storage.empty()
            ? nullptr : layout.storage[blocks_.size()].pointMap;
        blocks_.push_back({m, width_, m->requiredSignals(layout.exchanges), map});
        width_ += m->cellSize(layout.exchanges);
    }
    if (layout.exchanges & ~needed)
    {
        FatalErrorInFunction << "No cell model consumes the selected exchange "
            << couplingSignalNames(layout.exchanges & ~needed) << exit(FatalError);
    }
    if (needed & ~provided)
    {
        FatalErrorInFunction << "No cell model or caller provides "
            << couplingSignalNames(needed & ~provided) << exit(FatalError);
    }
    auto pending = blocks_;
    while (!pending.empty())
    {
        auto iter = pending.begin();
        while
        (
            iter != pending.end()
         && (iter->required & ~available)
        ) ++iter;
        if (iter == pending.end())
        {
            couplingSignalSet waiting = 0;
            for (const auto& b : pending) waiting |= b.required & ~available;
            FatalErrorInFunction << "The cell models need each other's rate"
                << " signals in a cycle: " << couplingSignalNames(waiting)
                << exit(FatalError);
        }
        order_.push_back(*iter);
        available |= iter->model->rateSignals();
        pending.erase(iter);
    }

    // Observations re-evaluate the rate providers and their dependencies.
    couplingSignalSet wanted = provided;
    for (auto it=order_.rbegin(); it!=order_.rend(); ++it)
    {
        if (it->model->rateSignals() & wanted)
        {
            observations_.insert(observations_.begin(), *it);
            wanted |= it->required;
        }
    }
}

void cellOdeSystem::evaluateBatch(cellBatch batch) const
{
    for (label j=0; j<batch.count; ++j)
        batch.signals[j] = batch.inputs[j].prescribed;
    for (const auto& b : blocks_)
    {
        batch.pointMap = b.pointMap;
        b.model->publishBatch(batch);
    }
    auto* gates = batch.gates;
    for (const auto& b : order_)
    {
        if (gates) batch.gates = gates+b.offset*batch.count;
        batch.pointMap = b.pointMap;
        b.model->batchRates(batch);
    }
}

void cellOdeSystem::evaluateDevice
(
    const cellDeviceBatch& batch, bool observeOnly
) const
{
    cellDeviceBatch own = batch;
    for (const auto& b : blocks_)
    {
        own.pointMap = b.pointMap;
        b.model->publishDevice(own);
    }
    for (const auto& b : (observeOnly ? observations_ : order_))
    {
        own.pointMap = b.pointMap;
        b.model->ratesDevice(own);
    }
}

void cellOdeSystem::initialise(label point, scalarField& y) const
{
    y.setSize(width_);
    for (const auto& b : blocks_)
    {
        b.model->initialiseCell(b.point(point), y.data()+b.offset, exchanges_);
    }
}

cellSignals cellOdeSystem::evaluate
(
    label point, scalar t, const scalarField& y, scalarField& rates,
    const cellOdeInputs& input, bool observeOnly, cellGate* gates
) const
{
    if (y.size() != width_ || rates.size() != width_)
    {
        FatalErrorInFunction << "Invalid cell state or rate size" << exit(FatalError);
    }
    cellSignals stage = input.prescribed;
    for (const auto& b : blocks_)
    {
        b.model->publishCell(y.cdata()+b.offset, stage);
    }
    for (const auto& b : (observeOnly ? observations_ : order_))
    {
        b.model->cellRates
        (
            b.point(point), t, y.cdata()+b.offset, rates.data()+b.offset,
            input, stage, exchanges_, gates ? gates+b.offset : nullptr
        );
    }
    return stage;
}

}
