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
    const dictionary& ode, label offset, label size, bool gates
)
{
    const auto method = scheme(ode);
    if
    (
        (method == cellComponentIntegrator::rushLarsen
      || method == cellComponentIntegrator::rushLarsen2)
     && !gates
    )
        FatalIOErrorInFunction(ode)
            << "RL1 and RL2 require gate coefficients" << exit(FatalIOError);
    return
    {
        method, offset, size, ode.lookupOrDefault<scalar>("absTol", SMALL),
        ode.lookupOrDefault<scalar>("relTol", 1e-4)
    };
}

void cellIntegrationPlan::configureNative(const dictionary& model, label size, bool gates)
{
    const auto& ode = settings(model);
    substeps = ode.lookupOrDefault<label>("substeps", 1);
    components.push_back(component(ode, 0, size, gates));
}

const dictionary& cellIntegrationPlan::configure
(
    const std::vector<const cellOdeModel*>& models,
    const std::vector<const dictionary*>& configs, unsigned exchanges, bool batched
)
{
    if (models.empty() || configs.size() != models.size() || !components.empty())
        FatalErrorInFunction << "Invalid component settings" << exit(FatalError);

    dictionary& controller = shared;
    label offset = 0;
    for (size_t i=0; i<models.size(); ++i)
    {
        const auto& ode = batched ? settings(*configs[i]) : adaptiveSettings(*configs[i]);
        const label n = models[i]->cellSize(exchanges);
        components.push_back(component(ode, offset, n, models[i]->hasGates()));
        if (components.back().scheme == cellComponentIntegrator::rushLarsen2)
            FatalIOErrorInFunction(ode)
                << "RL2 is available only for a batched ionic model"
                << " integrated on its own; use RL1 in a shared"
                << " cell system" << exit(FatalIOError);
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
            if (controller.found(key) && controller.get<label>(key) != value)
                FatalIOErrorInFunction(ode)
                    << "Shared stages require matching " << key << exit(FatalIOError);
            controller.set(key, value);
            if (!adaptive()) substeps = value;
        }
    }
    return controller;
}

static inline void advanceState
(
    scalar& y, scalar rate, scalar dt, const cellGate* gate
)
{
    if
    (
        gate && gate->tau > VSMALL
     && std::isfinite(gate->tau) && std::isfinite(gate->steady)
    )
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
