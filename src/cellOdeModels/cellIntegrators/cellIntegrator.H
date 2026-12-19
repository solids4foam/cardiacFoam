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

#ifndef cellIntegrator_H
#define cellIntegrator_H

#include "ODESolver.H"
#include "cellOdeModel.H"
#include <vector>

namespace Foam
{

// One numerical method per block. Adaptive methods share a tableau and
// acceptance decision. Fixed methods consume the same trial derivatives.
struct cellComponentIntegrator
{
    // euler, RL1 (rushLarsen) and RL2 (rushLarsen2) in ODESolver. RL2 is
    // integrated by the batched ionic kernels only
    enum method { adaptive, euler, rushLarsen, rushLarsen2 };
    method scheme;
    label offset;
    label size;
    scalar absTol;
    scalar relTol;

    void advanceBatch(scalar, const cellStateView&, const cellBatch&) const;
    void advance
    (
        scalar dt, scalarField& y, const scalarField& rates, const List<cellGate>& gates
    ) const;
};

struct cellIntegrationPlan
{
    std::vector<cellComponentIntegrator> components;
    label substeps = 1;
    //- Shared ODESolver controls of a multi-model plan
    dictionary shared;

    // Model dictionaries have exactly one numerical configuration.
    static const dictionary& settings(const dictionary& model);
    static const dictionary& adaptiveSettings(const dictionary& model);
    void configureNative(const dictionary& model, label size, bool gates);
    bool adaptive() const
    {
        return components.front().scheme == cellComponentIntegrator::adaptive;
    }

    // Finish every component evaluation before any state is advanced.
    template<class Evaluate, class Update>
    scalar advanceFixed(scalar from, scalar to, Evaluate evaluate, Update update) const
    {
        return advanceSubsteps(from, (to-from)/substeps, evaluate, update);
    }

    // Native kernels already have a step in model time units. Keep it
    // directly to avoid subtracting two rounded absolute times.
    template<class Evaluate, class Update>
    scalar advanceSubsteps(scalar from, scalar dt, Evaluate evaluate, Update update) const
    {
        for (label k=0; k<substeps; ++k)
        {
            evaluate(from+k*dt);
            for (size_t b=0; b<components.size(); ++b)
                update(b, components[b], dt);
        }
        return dt;
    }

    // Returns the controller settings owned by the selected models.
    const dictionary& configure
    (
        const std::vector<const cellOdeModel*>& models,
        const std::vector<const dictionary*>& settings, unsigned exchanges, bool batched
    );
};

class cellStageSystem : public ODESystem
{
public:
    virtual void stage
    (
        scalar, const scalarField&, scalarField&, cellGate*
    ) const = 0;
};

// One instance per independently advanced system. The caller owns the
// accepted state, time units and next step estimate for each point.
class cellIntegrator
{
public:
    virtual ~cellIntegrator() = default;

    static autoPtr<cellIntegrator> New
    (
        const ODESystem& equations,
        const dictionary& settings
    );

    static autoPtr<cellIntegrator> New
    (
        const cellStageSystem& equations, const dictionary& settings,
        const cellIntegrationPlan& plan
    );

    virtual void solve
    (
        scalar from, scalar to, scalarField& states, scalar& step
    ) const = 0;
};

// Bind a native batched evaluator to the same adaptive solver used for
// scalar rows. The caller supplies the current point's native state.
class cellPointEquations final : public ODESystem
{
public:
    using evaluator = std::function<void(label, scalar, const scalarField&, scalarField&)>;

private:
    const label size_;
    evaluator rates_;
    label point_ = 0;
    autoPtr<cellIntegrator> solver_;

public:
    cellPointEquations(label size, evaluator rates, const dictionary& ode)
    :
        size_(size), rates_(rates)
    {
        solver_ = cellIntegrator::New(*this, ode);
    }

    label nEqns() const override { return size_; }
    void derivatives(scalar t, const scalarField& y, scalarField& r) const override
    {
        rates_(point_, t, y, r);
    }
    void jacobian
    (
        scalar, const scalarField&, scalarField&, scalarSquareMatrix&
    ) const override
    {
        notImplemented("Batched cells require an explicit ODE solver");
    }
    void solve(label i, scalar from, scalar to, scalarField& y, scalar& step)
    {
        point_ = i;
        solver_->solve(from, to, y, step);
    }
};

}
#endif
