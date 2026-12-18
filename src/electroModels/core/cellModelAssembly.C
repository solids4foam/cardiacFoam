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

#include "cellModelAssembly.H"
#include "ionicModel.H"
#include "activeTensionModel.H"

namespace Foam
{

namespace cellModelAssembly
{

void checkRestart(bool ionicLoaded, bool tensionLoaded)
{
    if (ionicLoaded != tensionLoaded)
    {
        FatalErrorInFunction
            << "Incomplete coupled restart. Missing "
            << (ionicLoaded ? "active tension" : "ionic")
            << " state. Restore both model files from the same time."
            << exit(FatalError);
    }
}


couplingSignalSet selectedExchanges(const activeTensionModel& tension)
{
    return
        tension.dict().lookupOrDefault<Switch>("troponinFeedback", false)
      ? couplingSignalBit(CouplingSignal::TROPONIN_BINDING_RATE)
      : couplingSignalSet(0);
}

void mountReaction
(
    ionicModel& ionic, activeTensionModel& tension, const dictionary& dict,
    reactionBlocks& blocks, bool activated
)
{
    if (!blocks.empty() || ionic.step().size() != tension.nIntegrationPoints())
        FatalIOErrorInFunction(dict) << "Invalid reaction population" << exit(FatalIOError);

    // Stretch and its rate, and the activation time when activated, come
    // from the domain at every step.
    const couplingSignalSet prescribed =
        couplingSignalBit(CouplingSignal::STRETCH)
      | couplingSignalBit(CouplingSignal::STRETCH_RATE)
      | (activated ? couplingSignalBit(CouplingSignal::ACTIVATION_TIME) : 0u);
    const couplingSignalSet exchanges = selectedExchanges(tension);

    ionic.visitPopulations([&](ionicModel& member, const labelList* points)
    {
        // Validate every member even when its region is empty on this rank.
        blocks.append(new reactionBlock(member, points));
        if (activated)
        {
            if (!member.solveVmWithinODESolver())
            {
                FatalIOErrorInFunction(member.dict())
                    << member.type() << " must integrate its own voltage to"
                    << " be excited at an activation time" << exit(FatalIOError);
            }
            blocks.last().pulse = member.activationPulseDuration();
        }
        mount
        (
            {{&member, nullptr}, {&tension, points}}, member.step().size(),
            dict, blocks.last().groups, prescribed, exchanges
        );
        // The first adaptive step of every cell is the model's own.
        for (auto& cells : blocks.last().groups)
        {
            for (label k=0; k<cells.groups()*cells.lanes(); ++k)
            {
                cells.stepEstimate(k, member.step()[cells.startPoint()+k]);
            }
        }
    });
    Info<< "Shared cellular reaction: " << ionic.type() << " + " << tension.type()
        << ", troponin feedback " << Switch(exchanges != 0)
        << (activated ? ", excited at the activation time" : "") << nl;
}

void advanceReaction
(
    reactionBlocks& blocks, ionicModel& ionic,
    activeTensionModel& tension, scalar start, scalar dt,
    const scalarField& voltage, scalarField& current,
    const scalarField& stretch, scalarField& ta
)
{
    const label n = tension.nIntegrationPoints();
    if
    (
        voltage.size() != n || current.size() != n || stretch.size() != n
     || ta.size() != n || ionic.step().size() != n || dt <= 0
     || blocks.empty()
    )
    {
        FatalErrorInFunction << "Invalid reaction fields or interval" << exit(FatalError);
    }

    const scalar from = 1000*start, to = 1000*(start+dt);
    for (auto& block : blocks)
    {
        auto& member = block.member;
        for (auto& cells : block.groups)
        {
            for (label group=0; group<cells.groups(); ++group)
            {
                cells.selectGroup(group);
                for (label j=0; j<cells.lanes(); ++j)
                {
                    const label local = cells.firstPoint()+j;
                    const label i = block.point(local);
                    auto& input = cells.inputs(j);
                    input = cellOdeInputs();
                    member.prepareReaction(local, voltage[i], input);
                    // Voltage ramps are in domain order (V/s equals mV/ms).
                    if (input.prescribedVoltage)
                        input.voltageRate = ionic.VmRateSI(i);
                    input.prescribed[CouplingSignal::STRETCH] = stretch[i];
                    input.prescribed[CouplingSignal::STRETCH_RATE] =
                        (stretch[i]-tension.previousStretch(i))/(1000*dt);
                }
                if (cells.fixedBatch())
                {
                    cells.advance(from, to);
                }
                else
                {
                    for (label j=0; j<cells.lanes(); ++j)
                    {
                        cells.advancePoint(j, from, to);
                    }
                }
                for (label j=0; j<cells.lanes(); ++j)
                {
                    const label local = cells.firstPoint()+j;
                    const label i = block.point(local);
                    const auto stage = cells.output(j, to);
                    current[i] = member.reactionCurrent(local, to, stage, cells.exchanges());
                    tension.acceptReaction(i, to, cells.inputs(j), stage);
                    ta[i] = stage[CouplingSignal::ACTIVE_TENSION];
                }
            }
        }
    }
}

void advanceActivatedReaction
(
    reactionBlocks& blocks, activeTensionModel& tension, scalar start,
    scalar dt, const scalarField& activation, const scalarField& stretch,
    scalarField& ta, bool refresh
)
{
    const label n = tension.nIntegrationPoints();
    if
    (
        activation.size() != n || stretch.size() != n || ta.size() != n
     || dt <= 0 || blocks.empty()
    )
    {
        FatalErrorInFunction << "Invalid reaction fields or interval" << exit(FatalError);
    }

    const scalar from = 1000*start, to = 1000*(start+dt);
    for (auto& block : blocks)
    {
        auto& member = block.member;
        for (auto& cells : block.groups)
        {
            for (label group=0; group<cells.groups(); ++group)
            {
                cells.selectGroup(group);
                for (label j=0; j<cells.lanes(); ++j)
                {
                    const label i = block.point(cells.firstPoint()+j);
                    auto& input = cells.inputs(j);
                    input = cellOdeInputs();
                    input.prescribed[CouplingSignal::ACTIVATION_TIME] =
                        1000*activation[i];
                    input.prescribed[CouplingSignal::STRETCH] = stretch[i];
                    input.prescribed[CouplingSignal::STRETCH_RATE] =
                        (stretch[i]-tension.previousStretch(i))/(1000*dt);
                }

                // Advance uninterrupted lanes together; split a lane only
                // where its own pulse starts or ends inside the interval.
                label begin = 0;
                for (label j=0; j<cells.lanes(); ++j)
                {
                    auto& input = cells.inputs(j);
                    const scalar at =
                        input.prescribed[CouplingSignal::ACTIVATION_TIME];
                    const scalar on = at < 0 ? GREAT : at;
                    const scalar off = on + block.pulse;
                    input.stimulated = from >= on && from < off;
                    if (!((on > from && on < to) || (off > from && off < to)))
                    {
                        continue;
                    }
                    if (begin < j) cells.advanceRange(begin, j-begin, from, to);
                    begin = j+1;
                    scalar edgeFrom = from;
                    for (const scalar edge : {on, off, to})
                    {
                        const scalar edgeTo = min(edge, to);
                        if (edgeTo <= edgeFrom) continue;
                        input.stimulated = edgeFrom >= on && edgeFrom < off;
                        if (edgeTo > edgeFrom+SMALL)
                        {
                            cells.advancePoint(j, edgeFrom, edgeTo);
                        }
                        edgeFrom = edgeTo;
                    }
                }
                if (begin < cells.lanes())
                {
                    cells.advanceRange(begin, cells.lanes()-begin, from, to);
                }

                for (label j=0; j<cells.lanes(); ++j)
                {
                    const label local = cells.firstPoint()+j;
                    const label i = block.point(local);
                    const auto stage = cells.output(j, to);
                    if (refresh)
                    {
                        (void)member.reactionCurrent
                        (
                            local, to, stage, cells.exchanges()
                        );
                    }
                    tension.acceptReaction(i, to, cells.inputs(j), stage);
                    ta[i] = stage[CouplingSignal::ACTIVE_TENSION];
                }
            }
        }
    }
}

void mount
(
    const std::vector<mountedModel>& members, label count, const dictionary& dict,
    PtrList<cellIntegrationGroup>& groups, couplingSignalSet prescribed,
    couplingSignalSet exchanges, const ElectromechanicalSignalProvider* provider
)
{
    if (members.empty())
    {
        FatalIOErrorInFunction(dict)
            << "Select at least one cell model" << exit(FatalIOError);
    }

    std::vector<const cellOdeModel*> components;
    std::vector<const dictionary*> settings;
    std::string names;
    for (const mountedModel& m : members)
    {
        if (!m.model || !m.model->cellOde())
        {
            FatalIOErrorInFunction(dict)
                << (m.model ? m.model->cellName() : word("A selected model"))
                << " cannot be mounted in a shared cell system: it does not"
                << " provide cellOde()" << exit(FatalIOError);
        }
        if (m.model->isBatched() != members.front().model->isBatched())
        {
            FatalIOErrorInFunction(dict)
                << "Select only scalar or only batched cell models, got "
                << members.front().model->cellName() << " and "
                << m.model->cellName() << exit(FatalIOError);
        }
        components.push_back(m.model->cellOde());
        settings.push_back(&m.model->cellSettings());
        names += (names.empty() ? "" : " + ") + m.model->cellName();
    }

    const bool batched = members.front().model->isBatched();
    const label width = dict.lookupOrDefault<label>("batchSize", batched ? 128 : 1);
    if (width < 1 || count < 0 || !groups.empty())
    {
        FatalIOErrorInFunction(dict)
            << "batchSize must be positive, the population non-negative and"
            << " the group list empty; got batchSize " << width
            << " and " << count << " cells" << exit(FatalIOError);
    }

    cellOdeLayout layout;
    layout.prescribed = prescribed;
    layout.exchanges = exchanges;

    couplingSignalSet needed = 0, supplied = 0;
    for (const auto* model : components)
    {
        needed |= model->requiredSignals(layout.exchanges);
        supplied |= model->stateSignals() | model->rateSignals();
    }
    if (layout.exchanges & ~(needed & supplied))
    {
        FatalIOErrorInFunction(dict)
            << "The selected exchange of "
            << couplingSignalNames(layout.exchanges)
            << " needs one model that provides it and one that consumes it"
            << " in " << names << exit(FatalIOError);
    }

    // The provider supplies what neither a model nor the caller does.
    const couplingSignalSet missing = needed & ~supplied & ~prescribed;
    if (provider && missing)
    {
        if (!provider->supportsCellExecution(batched))
        {
            FatalIOErrorInFunction(dict)
                << "The signal provider and " << names
                << " must both be scalar or both batched" << exit(FatalIOError);
        }
        couplingSignalSet sampled = 0;
        for (int s=0; s<nCouplingSignals; ++s)
        {
            if ((missing & (1u << s)) && provider->hasSignal(CouplingSignal(s)))
                sampled |= 1u << s;
        }
        layout.prescribed |= sampled;
        layout.sample = [provider, sampled](label i, cellSignals& input)
        {
            for (int s=0; s<nCouplingSignals; ++s)
            {
                if (sampled & (1u << s))
                    input.value[s] = provider->signal(i, CouplingSignal(s));
            }
        };
    }
    if (needed & ~supplied & ~layout.prescribed)
    {
        FatalIOErrorInFunction(dict)
            << "No model, caller or provider supplies "
            << couplingSignalNames(needed & ~supplied & ~layout.prescribed)
            << " to " << names << exit(FatalIOError);
    }

    cellIntegrationPlan plan;
    const auto& solver = plan.configure(components, settings, layout.exchanges, batched);

    for (const mountedModel& m : members)
    {
        layout.storage.push_back(m.model->cellStorage(layout.exchanges));
        layout.storage.back().pointMap = m.points;
    }

    // Reuse a solver across all full batches and one for the shorter tail.
    while (layout.first < count)
    {
        const label remaining = count-layout.first;
        layout.lanes = min(width, remaining);
        layout.groups = remaining/layout.lanes;
        groups.append
        (
            new cellIntegrationGroup
            (
                components, solver, layout, nullptr, plan
            )
        );
        layout.first += layout.groups*layout.lanes;
    }
}

}
}
