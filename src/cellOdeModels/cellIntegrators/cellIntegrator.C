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

static cellComponentIntegrator component
(
    cellOdeMethods::method scheme, label offset, label size,
    scalar absTol, scalar relTol
)
{
    cellComponentIntegrator c;
    c.scheme = scheme;
    c.offset = offset;
    c.size = size;
    c.absTol = absTol;
    c.relTol = relTol;
    return c;
}

cellIntegrationPlan cellIntegrationPlan::single
(
    cellOdeMethods::method scheme, label size, label substeps
)
{
    cellIntegrationPlan plan;
    plan.components.push_back(component(scheme, 0, size, SMALL, 1e-4));
    plan.substeps = substeps;
    return plan;
}

const dictionary& cellIntegrationPlan::configure(const std::vector<block>& blocks)
{
    dictionary& controller = shared;
    label offset = 0;
    for (size_t i=0; i<blocks.size(); ++i)
    {
        const dictionary& ode = blocks[i].ode;
        const label n = blocks[i].size;
        components.push_back
        (
            component
            (
                blocks[i].scheme, offset, n,
                ode.lookupOrDefault<scalar>("absTol", SMALL),
                ode.lookupOrDefault<scalar>("relTol", 1e-4)
            )
        );
        offset += n;
        if (i == 0)
        {
            controller = ode;
            if (!adaptive()) substeps = ode.lookupOrDefault<label>("substeps", 1);
            continue;
        }
        if (adaptive())
        {
            for (const entry& e : ode)
            {
                const word& name = e.keyword();
                if (name == "absTol" || name == "relTol") continue;
                const entry* match = controller.findEntry(name, keyType::LITERAL);
                if (!match) controller.add(e);
                else if (!(*match == e))
                    FatalIOErrorInFunction(ode)
                        << "Shared stages require matching " << name
                        << exit(FatalIOError);
            }
        }
        else if
        (
            ode.found("substeps") && ode.get<label>("substeps") != substeps
        )
        {
            FatalIOErrorInFunction(ode)
                << "Shared stages require matching substeps" << exit(FatalIOError);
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
