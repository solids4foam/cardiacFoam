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


void mountReaction
(
    ionicModel& ionic, activeTensionModel& tension, const dictionary& dict,
    reactionBlocks& blocks
)
{
    if (!blocks.empty() || ionic.step().size() != tension.nIntegrationPoints())
        FatalIOErrorInFunction(dict) << "Invalid reaction population" << exit(FatalIOError);

    ionic.visitPopulations([&](ionicModel& member, const labelList* points)
    {
        if (!member.cellOde() || !tension.cellOde())
        {
            FatalIOErrorInFunction(dict)
                << "Cannot assemble shared reaction for " << member.type()
                << " and " << tension.type() << ". Both must implement cellOdeModel."
                << exit(FatalIOError);
        }
        // Validate every member even when its region is empty on this rank.
        blocks.append(new reactionBlock(member, points));
        mount
        (
            &member, &tension, member.step().size(), dict,
            blocks.last().groups, nullptr, points
        );
    });
    Info<< "Shared cellular reaction: " << ionic.type() << " + " << tension.type()
        << ", troponin feedback " << dict.lookupOrDefault<Switch>("troponinFeedback", false)
        << nl;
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
                    input.stretch = stretch[i];
                    input.stretchRate =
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
                        scalar& step = member.step()[cells.firstPoint()+j];
                        step = min(step, 1000*dt);
                        cells.advancePoint(j, from, to, step);
                    }
                }
                for (label j=0; j<cells.lanes(); ++j)
                {
                    const label local = cells.firstPoint()+j;
                    const label i = block.point(local);
                    const auto stage = cells.output(j, to);
                    current[i] = member.reactionCurrent(local, to, stage, cells.links());
                    tension.acceptReaction(i, to, cells.inputs(j), stage);
                    ta[i] = stage.Ta;
                }
            }
        }
    }
}

void mount
(
    ionicModel* ionic, activeTensionModel* tension,
    label count, const dictionary& dict, PtrList<cellIntegrationGroup>& groups,
    const ElectromechanicalSignalProvider* provider,
    const labelList* tensionPoints
)
{
    const bool batched = ionic ? ionic->isBatched() : tension && tension->isBatched();
    const label width = dict.lookupOrDefault<label>("batchSize", batched ? 128 : 1);
    const bool feedback = dict.lookupOrDefault<Switch>("troponinFeedback", false);
    if (width < 1 || count < 0 || !groups.empty())
    {
        FatalIOErrorInFunction(dict)
            << "Invalid population or batch size" << exit(FatalIOError);
    }
    if (!ionic && !tension)
    {
        FatalIOErrorInFunction(dict)
            << "Select at least one cell model" << exit(FatalIOError);
    }
    if (feedback && !(ionic && tension))
    {
        FatalIOErrorInFunction(dict)
            << "Troponin feedback requires both models" << exit(FatalIOError);
    }
    if (ionic && tension && !ionic->supportsCellExecution(tension->isBatched()))
    {
        FatalIOErrorInFunction(dict)
            << "Select matching scalar or batched cell models, got "
            << ionic->type() << " and " << tension->type() << exit(FatalIOError);
    }

    cellOdeLayout layout;
    // Use the physical point index for per-cell parameters and initial states.
    if (feedback) layout.links = cellOdeCoupling::occupancyRate;

    std::vector<const cellOdeModel*> components;
    std::vector<const dictionary*> settings;
    if (ionic)
    {
        components.push_back(ionic->cellOde());
        settings.push_back(&ionic->dict());
    }
    if (tension)
    {
        components.push_back(tension->cellOde());
        settings.push_back(&tension->dict());
    }

    unsigned needed = 0, supplied = 0;
    for (const auto* model : components)
    {
        if (!model)
        {
            FatalIOErrorInFunction(dict)
                << "Selected model does not implement cellOdeModel" << exit(FatalIOError);
        }
        needed |= model->requiredSignals(layout.links);
        supplied |= model->stateSignals() | model->rateSignals();
    }
    if (feedback && !(needed & supplied & cellOdeCoupling::occupancyRate))
    {
        FatalIOErrorInFunction(dict)
            << "Troponin feedback requires an occupancyRate producer and consumer"
            << exit(FatalIOError);
    }
    const unsigned missing = needed & ~supplied;
    if (provider && missing)
    {
        if (!provider->supportsCellExecution(batched))
        {
            FatalIOErrorInFunction(dict)
                << "Provider execution mode mismatch" << exit(FatalIOError);
        }
        if ((missing & cellOdeCoupling::calcium) && provider->hasSignal(CouplingSignal::CAI))
            layout.prescribed |= cellOdeCoupling::calcium;
        if ((missing & cellOdeCoupling::voltage) && provider->hasSignal(CouplingSignal::VM))
            layout.prescribed |= cellOdeCoupling::voltage;

        const unsigned prescribed = layout.prescribed;
        layout.sample = [provider, prescribed](label i, cellOdeCoupling& input)
        {
            if (prescribed & cellOdeCoupling::calcium)
                input.Cai = provider->signal(i, CouplingSignal::CAI);
            if (prescribed & cellOdeCoupling::voltage)
                input.Vm = provider->signal(i, CouplingSignal::VM);
        };
    }
    if (missing & ~layout.prescribed)
    {
        FatalIOErrorInFunction(dict)
            << "Missing provider for required cell signals"
            << ((missing & ~layout.prescribed & cellOdeCoupling::calcium) ? " Cai" : "")
            << ((missing & ~layout.prescribed & cellOdeCoupling::voltage) ? " Vm" : "")
            << ((missing & cellOdeCoupling::occupancyRate) ? " occupancyRate" : "")
            << exit(FatalIOError);
    }

    cellIntegrationPlan plan;
    const auto& solver = plan.configure(components, settings, layout.links, batched);

    if (ionic) layout.storage.push_back(ionic->cellStorage(layout.links));
    if (tension)
    {
        layout.storage.push_back(tension->cellStorage(layout.links));
        layout.storage.back().pointMap = tensionPoints;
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
