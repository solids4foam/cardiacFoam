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

#include "cellIntegrator.H"
#include <cmath>

namespace Foam
{
namespace
{

// Preserve OpenFOAM's selection table and any native Jacobian supplied by
// the system. The equations must outlive the integrator.
class standardCellIntegrator final : public cellIntegrator
{
    autoPtr<ODESolver> solver_;

public:
    standardCellIntegrator(const ODESystem& equations, const dictionary& settings)
    :
        solver_(ODESolver::New(equations, settings))
    {}

    void configure(const cellIntegrationPlan& plan)
    {
        for (const auto& block : plan.components)
        {
            for (label i=block.offset; i<block.offset+block.size; ++i)
            {
                solver_->absTol()[i] = block.absTol;
                solver_->relTol()[i] = block.relTol;
            }
        }
    }

    void solve
    (
        scalar from, scalar to, scalarField& states, scalar& step
    ) const override
    {
        solver_->solve(from, to, states, step);
    }
};

}

static cellComponentIntegrator::method scheme(const dictionary& ode)
{
    const word name = ode.get<word>("solver");
    if (name == "euler") return cellComponentIntegrator::euler;
    if (name == "RL1") return cellComponentIntegrator::rushLarsen;
    if (name == "RL2") return cellComponentIntegrator::rushLarsen2;
    if (!ODESolver::dictionaryConstructorTablePtr_->found(name))
        FatalIOErrorInFunction(ode)
            << "Unknown solver " << name << ". Use euler, RL1 or RL2 (fixed"
            << " step, batched models) or an OpenFOAM ODE solver: "
            << ODESolver::dictionaryConstructorTablePtr_->sortedToc()
            << exit(FatalIOError);
    return cellComponentIntegrator::adaptive;
}

const dictionary& cellIntegrationPlan::settings(const dictionary& model)
{
    for (const word& key : {"solver", "absTol", "relTol", "maxSteps", "substeps",
                            "batchedIntegrator", "batchedSubsteps"})
    {
        if (model.found(key))
            FatalIOErrorInFunction(model)
                << "Unexpected top-level " << key
                << ". Configure integration inside ODESolver." << exit(FatalIOError);
    }
    const auto& ode = model.subDict("ODESolver");
    if (ode.found("batchedIntegrator") || ode.found("batchedSubsteps"))
        FatalIOErrorInFunction(ode) << "Use solver and substeps" << exit(FatalIOError);
    if (scheme(ode) != cellComponentIntegrator::adaptive)
    {
        if (ode.found("absTol") || ode.found("relTol") || ode.found("maxSteps"))
            FatalIOErrorInFunction(ode)
                << "Fixed steps cannot use adaptive controls" << exit(FatalIOError);
        if (ode.lookupOrDefault<label>("substeps", 1) < 1)
            FatalIOErrorInFunction(ode) << "substeps must be positive" << exit(FatalIOError);
    }
    else
    {
        if (ode.found("substeps"))
            FatalIOErrorInFunction(ode)
                << "substeps requires euler, RL1 or RL2" << exit(FatalIOError);
        if (ode.lookupOrDefault<label>("maxSteps", 1) < 1)
            FatalIOErrorInFunction(ode) << "maxSteps must be positive" << exit(FatalIOError);
        const scalar a = ode.lookupOrDefault<scalar>("absTol", SMALL);
        const scalar r = ode.lookupOrDefault<scalar>("relTol", 1e-4);
        if (!std::isfinite(a) || !std::isfinite(r) || a < 0 || r < 0 || !(a || r))
            FatalIOErrorInFunction(ode) << "Invalid ODE tolerances" << exit(FatalIOError);
    }
    return ode;
}

const dictionary& cellIntegrationPlan::adaptiveSettings(const dictionary& model)
{
    const auto& ode = settings(model);
    if (scheme(ode) != cellComponentIntegrator::adaptive)
        FatalIOErrorInFunction(ode)
            << "Fixed-step methods require a batched model" << exit(FatalIOError);
    return ode;
}

static cellComponentIntegrator component
(
    const dictionary& ode, label offset, label size, bool rushLarsen
)
{
    const auto method = scheme(ode);
    if
    (
        (method == cellComponentIntegrator::rushLarsen
      || method == cellComponentIntegrator::rushLarsen2)
     && !rushLarsen
    )
        FatalIOErrorInFunction(ode)
            << "RL1 and RL2 require a model with a Rush-Larsen update"
            << exit(FatalIOError);
    cellComponentIntegrator c;
    c.scheme = method;
    c.offset = offset;
    c.size = size;
    c.absTol = ode.lookupOrDefault<scalar>("absTol", SMALL);
    c.relTol = ode.lookupOrDefault<scalar>("relTol", 1e-4);
    return c;
}

const dictionary& cellIntegrationPlan::configure
(
    const std::vector<block>& blocks, bool batched
)
{
    dictionary& controller = shared;
    label offset = 0;
    for (size_t i=0; i<blocks.size(); ++i)
    {
        const auto& ode =
            batched ? settings(blocks[i].model) : adaptiveSettings(blocks[i].model);
        const label n = blocks[i].size;
        components.push_back(component(ode, offset, n, blocks[i].rushLarsen));
        offset += n;
        if (i == 0) controller = ode;
        if (adaptive() != (scheme(ode) == cellComponentIntegrator::adaptive))
            FatalIOErrorInFunction(ode)
                << "Cannot mix fixed and adaptive stages" << exit(FatalIOError);
        if (adaptive() && ode.get<word>("solver") != controller.get<word>("solver"))
            FatalIOErrorInFunction(ode)
                << "Shared adaptive stages require matching ODE methods" << exit(FatalIOError);

        // Methods and tolerances are per block; every other control is shared.
        const word key = adaptive() ? "maxSteps" : "substeps";
        for (const entry& e : ode)
        {
            const word& name = e.keyword();
            if (name == "solver" || name == "absTol" || name == "relTol" || name == key)
                continue;
            const entry* match = controller.findEntry(name, keyType::LITERAL);
            if (!match || !(*match == e))
                FatalIOErrorInFunction(ode)
                    << "Shared stages require the same " << name
                    << " in every model" << exit(FatalIOError);
        }
        if (ode.found(key))
        {
            const label value = ode.get<label>(key);
            const bool matches = adaptive()
              ? !controller.found(key) || controller.get<label>(key) == value
              : controller.getOrDefault<label>(key, 1) == value;
            if (!matches)
                FatalIOErrorInFunction(ode)
                    << "Shared stages require matching " << key << exit(FatalIOError);
            controller.set(key, value);
            if (!adaptive()) substeps = value;
        }
    }
    return controller;
}

void cellComponentIntegrator::advance
(
    scalar dt, scalarField& y, const scalarField& rates
) const
{
    for (label i=offset; i<offset+size; ++i)
    {
        y[i] += dt*rates[i];
    }
}

autoPtr<cellIntegrator> cellIntegrator::New
(
    const ODESystem& equations, const dictionary& settings,
    const cellIntegrationPlan& plan
)
{
    autoPtr<standardCellIntegrator> solver(new standardCellIntegrator(equations, settings));
    solver->configure(plan);
    return autoPtr<cellIntegrator>(solver.ptr());
}

}
