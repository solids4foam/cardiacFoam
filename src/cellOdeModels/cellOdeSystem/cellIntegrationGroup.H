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

#ifndef cellIntegrationGroup_H
#define cellIntegrationGroup_H

#include "cellOdeSystem.H"
#include "cellIntegrator.H"
#include "PtrList.H"

namespace Foam
{

// One integration instance shared serially across points. Each solve and
// its adaptive error norm cover exactly one cell, including all its blocks.
class cellIntegrationGroup
{
    class pointEquations final : public cellStageSystem
    {
        const cellOdeSystem& system_;
        const cellOdeInputs* input_ = nullptr;
        label point_ = 0;

    public:
        explicit pointEquations(const cellOdeSystem& system) : system_(system) {}
        label nEqns() const override { return system_.size(); }
        void bind(label point, const cellOdeInputs& input)
        {
            point_ = point;
            input_ = &input;
        }
        void derivatives(scalar t, const scalarField& y, scalarField& r) const override
        {
            system_.evaluate(point_, t, y, r, *input_);
        }
        void stage
        (
            scalar t, const scalarField& y, scalarField& rates, cellGate* gates
        ) const override
        {
            system_.evaluate(point_, t, y, rates, *input_, false, gates);
        }
        void jacobian
        (
            scalar, const scalarField&, scalarField&, scalarSquareMatrix&
        ) const override
        {
            notImplemented("Assembled cells require an explicit ODE solver");
        }
    };

    const cellOdeLayout layout_;
    const cellOdeSystem system_;
    List<cellOdeInputs> inputs_;
    PtrList<scalarField> owned_;
    PtrList<scalarField>& states_;
    scalarField scratch_;
    //- Next adaptive step of every point, in ms
    scalarField steps_;
    mutable scalarField trial_;
    cellIntegrationPlan fixed_;
    List<cellSignals> signals_;
    List<cellGate> gates_;
    //- Device signal rows of a device group, and their host copy
    double* deviceSignals_ = nullptr;
    List<double> hostSignals_;

    void scatter(label k, const UList<scalar>& y);
    void advanceBatch(label lane, label count, scalar from, scalar to);
    void advanceDevice(scalar from, scalar to);
    cellDeviceBatch deviceBatch(scalar from, scalar to) const;
    label group_ = 0;
    pointEquations equations_;
    autoPtr<cellIntegrator> solver_;

    label index(label lane) const { return group_*lanes()+lane; }
    label point(label lane) const { return firstPoint()+lane; }

public:
    cellIntegrationGroup
    (
        const std::vector<const cellOdeModel*>& models,
        const dictionary& solver,
        const cellOdeLayout& layout = cellOdeLayout(),
        PtrList<scalarField>* accepted = nullptr,
        const cellIntegrationPlan& plan = cellIntegrationPlan()
    );

    ~cellIntegrationGroup();

    cellIntegrationGroup(const cellIntegrationGroup&) = delete;
    void operator=(const cellIntegrationGroup&) = delete;

    label nEqns() const { return system_.size(); }
    unsigned exchanges() const { return layout_.exchanges; }
    bool fixedBatch() const { return !fixed_.components.empty(); }
    label groups() const { return layout_.groups; }
    label lanes() const { return layout_.lanes; }
    label firstPoint() const { return layout_.first+group_*lanes(); }
    void selectGroup(label group);
    cellOdeInputs& inputs(label lane) { return inputs_[lane]; }
    const scalarField& states(label lane = 0) const { return acceptedPoint(index(lane)); }

    // Population access uses a local point index independent of selectGroup().
    label startPoint() const { return layout_.first; }
    // A view-backed read borrows the gather buffer until the next read.
    const scalarField& acceptedPoint(label k) const;
    //- Restore the accepted state of a point and its next adaptive step.
    //  A restart that restores both continues exactly as the original run.
    void restorePoint
    (
        label k, const UList<scalar>& accepted, scalar step = GREAT
    );
    //- Next adaptive step of a point, in ms
    scalar stepEstimate(label k) const { return steps_[k]; }
    //- Set the next adaptive step of a point, in ms
    void stepEstimate(label k, scalar step) { steps_[k] = step; }

    void derivatives(scalar t, const scalarField& y, scalarField& r, label lane=0) const
    {
        cellOdeInputs trial = inputs_[lane];
        if (layout_.sample) layout_.sample(firstPoint()+lane, trial.prescribed);
        system_.evaluate(point(lane), t, y, r, trial);
    }

    //- Advance one point with the step estimate kept for it
    void advancePoint(label lane, scalar from, scalar to);
    //- Advance one point with a step estimate kept by the caller
    void advancePoint(label lane, scalar from, scalar to, scalar& step);
    void advanceRange(label lane, label count, scalar from, scalar to);
    void advance(scalar from, scalar to);
    cellSignals output(label lane, scalar t);

    // Device groups

        //- The fixed steps advance on the device
        bool onDevice() const { return layout_.device; }
        //- Device signal rows of the last stage
        const double* deviceSignals() const { return deviceSignals_; }
        //- Observe the accepted state at t on the device, as output()
        //  does, and copy every cell's signals to the host
        void observeDevice(scalar t, List<cellSignals>& stages);
};

}
#endif
