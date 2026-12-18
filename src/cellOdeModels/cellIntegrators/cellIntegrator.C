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

class fixedCellIntegrator final : public cellIntegrator
{
    const cellStageSystem& equations_;
    const cellIntegrationPlan plan_;
    mutable scalarField rates_;
    mutable List<cellGate> gates_;

public:
    fixedCellIntegrator(const cellStageSystem& equations, const cellIntegrationPlan& plan)
    :
        equations_(equations), plan_(plan), rates_(equations.nEqns())
    {
        for (const auto& block : plan.components)
        {
            if (block.scheme == cellComponentIntegrator::rushLarsen)
                gates_.setSize(equations.nEqns());
        }
    }

    void solve(scalar from, scalar to, scalarField& y, scalar& step) const override
    {
        step = plan_.advanceFixed
        (
            from, to,
            [&](scalar t)
            {
                equations_.stage(t, y, rates_, gates_.empty() ? nullptr : gates_.data());
            },
            [&](size_t, const cellComponentIntegrator& block, scalar dt)
            {
                block.advance(dt, y, rates_, gates_);
            }
        );
    }
};

}

cellComponentIntegrator cellComponentIntegrator::fixed
(
    const dictionary& config, label offset, label size, bool hasGates
)
{
    cellComponentIntegrator block{euler, offset, size, 0, 0};
    const word method = config.lookupOrDefault<word>("batchedIntegrator", "euler");
    if (method == "euler") block.scheme = cellComponentIntegrator::euler;
    else if (method == "rushLarsen" && hasGates)
        block.scheme = cellComponentIntegrator::rushLarsen;
    else
    {
        FatalIOErrorInFunction(config)
            << "Unsupported component integrator " << method << exit(FatalIOError);
    }
    return block;
}

const dictionary& cellIntegrationPlan::configure
(
    const std::vector<const cellOdeModel*>& models,
    const std::vector<const dictionary*>& settings, unsigned links, bool batched
)
{
    if (models.empty() || settings.size() != models.size() || !components.empty())
    {
        FatalErrorInFunction << "Invalid component settings" << exit(FatalError);
    }
    const dictionary* solver = nullptr;
    bool fixed = false;
    label requested = 0;
    for (const auto* config : settings)
    {
        const auto& ode = config->found("ODESolver") ? config->subDict("ODESolver") : *config;
        if (!solver && ode.found("solver")) solver = &ode;
        if (!batched) continue;
        fixed |= config->found("batchedIntegrator") || config->found("batchedSubsteps");
        if (config->found("batchedSubsteps"))
        {
            const label n = config->get<label>("batchedSubsteps");
            if (n < 1 || (requested && n != requested))
            {
                FatalIOErrorInFunction(*config)
                    << "Shared stages require matching positive batchedSubsteps"
                    << exit(FatalIOError);
            }
            requested = n;
        }
    }
    fixed |= batched && !solver;
    if (!fixed && !solver)
    {
        FatalIOErrorInFunction(*settings.front()) << "Missing model ODE solver" << exit(FatalIOError);
    }

    substeps = requested ? requested : 1;
    label offset = 0;
    for (size_t i=0; i<models.size(); ++i)
    {
        const auto& config = *settings[i];
        const auto& ode = config.found("ODESolver") ? config.subDict("ODESolver") : config;
        const label n = models[i]->cellSize(links);
        cellComponentIntegrator block{cellComponentIntegrator::adaptive, offset, n, 0, 0};
        if (fixed)
        {
            block = cellComponentIntegrator::fixed(config, offset, n, models[i]->hasGates());
        }
        else
        {
            if (ode.found("solver") && ode.get<word>("solver") != solver->get<word>("solver"))
            {
                FatalIOErrorInFunction(ode)
                    << "Shared adaptive stages require matching ODE methods"
                    << exit(FatalIOError);
            }
            block.absTol = ode.lookupOrDefault<scalar>("absTol", SMALL);
            block.relTol = ode.lookupOrDefault<scalar>("relTol", 1e-4);
            if (!std::isfinite(block.absTol) || !std::isfinite(block.relTol)
             || block.absTol < 0 || block.relTol < 0 || !(block.absTol || block.relTol))
            {
                FatalIOErrorInFunction(ode) << "Invalid ODE tolerances" << exit(FatalIOError);
            }
        }
        components.push_back(block);
        offset += n;
    }

    return solver ? *solver : *settings.front();
}

static inline void advanceState
(
    scalar& y, scalar rate, scalar dt, const cellGate* gate
)
{
    if (gate && gate->tau > 0)
        y = gate->steady + (y-gate->steady)*std::exp(-dt/gate->tau);
    else y += dt*rate;
}

void cellComponentIntegrator::advanceBatch
(
    scalar dt, const cellStateView& view, const cellBatch& batch
) const
{
    for (label j=0; j<size; ++j)
    {
        for (label k=0; k<batch.count; ++k)
        {
            const label i = batch.first+k;
            const auto* gate = scheme == rushLarsen
                ? batch.gates+(offset+j)*batch.count+k : nullptr;
            advanceState(view.value(i, j), view.rate(i, j), dt, gate);
        }
    }
}

void cellComponentIntegrator::advance
(
    scalar dt, scalarField& y, const scalarField& rates, const List<cellGate>& gates
) const
{
    for (label i=offset; i<offset+size; ++i)
    {
        advanceState(y[i], rates[i], dt, scheme == rushLarsen ? &gates[i] : nullptr);
    }
}

autoPtr<cellIntegrator> cellIntegrator::New
(
    const cellStageSystem& equations, const dictionary& settings,
    const cellIntegrationPlan& plan
)
{
    if (plan.components.empty()) return New(equations, settings);
    const bool adaptive = plan.components.front().scheme == cellComponentIntegrator::adaptive;
    label width = 0;
    for (const auto& c : plan.components)
    {
        if (c.offset != width || c.size < 1
         || (c.scheme == cellComponentIntegrator::adaptive) != adaptive)
        {
            FatalErrorInFunction << "Incompatible component integration plan" << exit(FatalError);
        }
        width += c.size;
    }
    if (width != equations.nEqns() || plan.substeps < 1)
    {
        FatalErrorInFunction << "Invalid component layout or substeps" << exit(FatalError);
    }
    if (!adaptive)
        return autoPtr<cellIntegrator>(new fixedCellIntegrator(equations, plan));
    autoPtr<standardCellIntegrator> solver(new standardCellIntegrator(equations, settings));
    solver->configure(plan);
    return autoPtr<cellIntegrator>(solver.ptr());
}

autoPtr<cellIntegrator> cellIntegrator::New
(
    const ODESystem& equations,
    const dictionary& settings
)
{
    return autoPtr<cellIntegrator>(new standardCellIntegrator(equations, settings));
}

}
