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
        blocks_.push_back
        (
            {
                m, blocks_.size(), width_, m->requiredSignals(layout.exchanges),
                layout.storage[blocks_.size()]
            }
        );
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
        batch.view = &b.view;
        b.model->publishBatch(batch);
    }
    for (const auto& b : order_)
    {
        batch.view = &b.view;
        b.model->batchRates(batch);
    }
}

void cellOdeSystem::advanceBatch
(
    size_t b, cellBatch batch, scalar h, cellOdeMethods::method m
) const
{
    batch.view = &blocks_[b].view;
    blocks_[b].model->advanceBatch(batch, h, m);
}

void cellOdeSystem::evaluateDevice
(
    cellDeviceBatch batch, const std::vector<const int*>& maps
) const
{
    for (const auto& b : blocks_)
    {
        batch.pointMap = maps[b.index];
        b.model->publishDevice(batch);
    }
    for (const auto& b : (batch.observe ? observations_ : order_))
    {
        batch.pointMap = maps[b.index];
        b.model->ratesDevice(batch);
    }
}

void cellOdeSystem::advanceDevice
(
    size_t b, cellDeviceBatch batch, const std::vector<const int*>& maps,
    scalar h, cellOdeMethods::method m
) const
{
    batch.pointMap = maps[b];
    blocks_[b].model->advanceDevice(batch, h, m);
}

cellSignals cellOdeSystem::evaluate
(
    label point, scalar t, const scalarField& y, scalarField& rates,
    const cellOdeInputs& input, bool observeOnly
) const
{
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
            input, stage, exchanges_
        );
    }
    return stage;
}

}
