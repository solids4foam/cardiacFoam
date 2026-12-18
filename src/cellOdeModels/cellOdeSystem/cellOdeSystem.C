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
    links_(layout.links)
{
    if (models.empty() || (!layout.storage.empty() && layout.storage.size() != models.size()))
    {
        FatalErrorInFunction << "Invalid cell assembly" << exit(FatalError);
    }
    unsigned available = layout.prescribed, provided = available, needed = 0;
    for (const auto* m : models)
    {
        if (!m || m->cellSize(layout.links) < 1)
        {
            FatalErrorInFunction << "Unsupported cell component" << exit(FatalError);
        }
        const unsigned signals = m->stateSignals() | m->rateSignals();
        if ((provided & signals) || (m->stateSignals() & m->rateSignals()))
        {
            FatalErrorInFunction << "Duplicate cell signal" << exit(FatalError);
        }
        provided |= signals;
        available |= m->stateSignals();
        needed |= m->requiredSignals(layout.links);
        const auto* map = layout.storage.empty()
            ? nullptr : layout.storage[blocks_.size()].pointMap;
        blocks_.push_back({m, width_, m->requiredSignals(layout.links), map});
        width_ += m->cellSize(layout.links);
    }
    if (layout.links & ~needed)
    {
        FatalErrorInFunction << "No component consumes the selected exchange"
            << exit(FatalError);
    }
    needed |= layout.outputs;
    if (needed & ~provided)
    {
        FatalErrorInFunction << "Missing cell signals " << label(needed & ~provided)
            << exit(FatalError);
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
            FatalErrorInFunction << "Cyclic cell rate dependencies" << exit(FatalError);
        }
        order_.push_back(*iter);
        available |= iter->model->rateSignals();
        pending.erase(iter);
    }

    // Re-evaluate only the rate providers needed by requested observations
    // and their dependencies. Never reuse the last trial stage as output.
    unsigned wanted = layout.outputs ? layout.outputs : provided;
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

void cellOdeSystem::initialise(label point, scalarField& y) const
{
    y.setSize(width_);
    for (const auto& b : blocks_)
    {
        b.model->initialiseCell(b.point(point), y.data()+b.offset, links_);
    }
}

cellOdeCoupling cellOdeSystem::evaluate
(
    label point, scalar t, const scalarField& y, scalarField& rates,
    const cellOdeInputs& input, bool observeOnly, cellGate* gates
) const
{
    if (y.size() != width_ || rates.size() != width_)
    {
        FatalErrorInFunction << "Invalid cell state or rate size" << exit(FatalError);
    }
    cellOdeCoupling stage = input.prescribed;
    for (const auto& b : blocks_)
    {
        b.model->publishCell(y.cdata()+b.offset, stage);
    }
    for (const auto& b : (observeOnly ? observations_ : order_))
    {
        b.model->cellRates
        (
            b.point(point), t, y.cdata()+b.offset, rates.data()+b.offset,
            input, stage, links_, gates ? gates+b.offset : nullptr
        );
    }
    return stage;
}

}
