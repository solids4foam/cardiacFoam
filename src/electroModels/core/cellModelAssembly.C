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
#include "electromechanicalSignalProvider.H"

namespace Foam
{

namespace cellModelAssembly
{

autoPtr<cellPopulation> mount
(
    const std::vector<mountedModel>& members, label count, const dictionary& dict,
    couplingSignalSet prescribed, couplingSignalSet exchanges,
    const ElectromechanicalSignalProvider* provider
)
{
    std::vector<const cellOdeModel*> components;
    std::vector<cellIntegrationPlan::block> blocks;
    std::string names;
    for (const mountedModel& m : members)
    {
        if (!m.model->cellOde())
        {
            FatalIOErrorInFunction(dict)
                << m.model->cellName()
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
        blocks.push_back
        (
            {
                m.model->cellSettings(), components.back()->cellSize(exchanges),
                components.back()->supports
                (
                    cellComponentIntegrator::rushLarsen, exchanges
                )
            }
        );
        names += (names.empty() ? "" : " + ") + m.model->cellName();
    }

    const bool batched = members.front().model->isBatched();
    const label width = dict.lookupOrDefault<label>("batchSize", batched ? 128 : 1);
    if (width < 1 || count < 0)
    {
        FatalIOErrorInFunction(dict)
            << "batchSize must be positive and the population non-negative;"
            << " got batchSize " << width << " and " << count << " cells"
            << exit(FatalIOError);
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
    cellIntegrationPlan plan;
    const auto& solver = plan.configure(blocks, batched);
    for (size_t i=0; i<members.size(); ++i)
    {
        const dictionary& ode = cellIntegrationPlan::settings(blocks[i].model);
        if (!components[i]->supports(plan.components[i].scheme, layout.exchanges))
            FatalIOErrorInFunction(ode)
                << members[i].model->cellName() << " cannot be integrated with "
                << ode.get<word>("solver") << " in the cell system of " << names
                << ": it reads a signal of another model inside the substep"
                << exit(FatalIOError);
    }

    // One backend for the whole system: the device when every member keeps
    // its states there and integrates its block there with its method.
    bool device = !plan.adaptive() && cellDeviceMemory::available();
    for (size_t i=0; i<members.size(); ++i)
    {
        device = device && members[i].model->onDevice()
            && components[i]->supportsDevice
               (
                   plan.components[i].scheme, layout.exchanges
               );
    }
    if (!device)
    {
        for (const mountedModel& m : members) m.model->useHost();
    }
    layout.device = device;

    for (const mountedModel& m : members)
    {
        layout.storage.push_back(m.model->cellStorage(layout.exchanges));
        layout.storage.back().pointMap = m.points;
    }

    layout.points = count;
    layout.batch = width;
    return autoPtr<cellPopulation>
    (
        new cellPopulation(components, solver, layout, plan)
    );
}

}
}
