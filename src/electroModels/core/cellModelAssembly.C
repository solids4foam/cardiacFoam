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


bool mountReaction
(
    ionicModel& ionic, activeTensionModel& tension, const dictionary& dict,
    PtrList<cellIntegrationGroup>& groups
)
{
    if (!ionic.cellOde() || !tension.cellOde())
    {
        if (dict.lookupOrDefault<Switch>("troponinFeedback", false))
            FatalIOErrorInFunction(dict)
                << "Feedback requires two assembly-capable models" << exit(FatalIOError);
        return false;
    }
    mount(&ionic, &tension, tension.nIntegrationPoints(), dict, groups);
    Info<< "Shared cellular reaction: " << ionic.type() << " + " << tension.type()
        << ", troponin feedback " << dict.lookupOrDefault<Switch>("troponinFeedback", false)
        << nl;
    return true;
}

void advanceReaction
(
    PtrList<cellIntegrationGroup>& groups, ionicModel& ionic,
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
     || (n && groups.empty())
    )
    {
        FatalErrorInFunction << "Invalid reaction fields or interval" << exit(FatalError);
    }

    const scalar from = 1000*start, to = 1000*(start+dt);
    for (auto& cells : groups)
    {
        for (label group=0; group<cells.groups(); ++group)
        {
            cells.selectGroup(group);
            for (label j=0; j<cells.lanes(); ++j)
            {
                const label i = cells.firstPoint()+j;
                auto& input = cells.inputs(j);
                input = cellOdeInputs();
                ionic.prepareReaction(i, voltage[i], input);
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
                    scalar& step = ionic.step()[cells.firstPoint()+j];
                    step = min(step, 1000*dt);
                    cells.advancePoint(j, from, to, step);
                }
            }
            for (label j=0; j<cells.lanes(); ++j)
            {
                const label i = cells.firstPoint()+j;
                const auto stage = cells.output(j, to);
                current[i] = ionic.reactionCurrent(i, to, stage, cells.links());
                tension.acceptReaction(i, to, cells.inputs(j), stage);
                ta[i] = stage.Ta;
            }
        }
    }
}

void mount
(
    ionicModel* ionic, activeTensionModel* tension,
    label count, const dictionary& dict, PtrList<cellIntegrationGroup>& groups,
    const ElectromechanicalSignalProvider* provider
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
    if (tension) layout.storage.push_back(tension->cellStorage(layout.links));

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
