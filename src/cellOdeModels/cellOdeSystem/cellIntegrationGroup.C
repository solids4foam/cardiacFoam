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

#include "cellIntegrationGroup.H"
#ifdef HAS_CUDA
#include <cuda_runtime.h>
#endif

namespace Foam
{

namespace
{
#ifdef HAS_CUDA
void cudaCheck(const cudaError_t status, const char* what)
{
    if (status != cudaSuccess)
    {
        FatalErrorInFunction << "CUDA error in " << what << ": "
            << cudaGetErrorString(status) << exit(FatalError);
    }
}
#endif
}

cellIntegrationGroup::cellIntegrationGroup
(
    const std::vector<const cellOdeModel*>& models,
    const dictionary& solver,
    const cellOdeLayout& layout,
    PtrList<scalarField>* accepted,
    const cellIntegrationPlan& plan
)
:
    layout_(layout),
    system_(models, layout),
    states_(accepted ? *accepted : owned_),
    scratch_(system_.size()),
    steps_(layout.lanes*layout.groups, GREAT),
    equations_(system_)
{
    if (layout.first < 0 || lanes() < 1 || groups() < 1)
    {
        FatalErrorInFunction << "Invalid cell population" << exit(FatalError);
    }
    inputs_.setSize(lanes());
    if (!layout.storage.empty())
    {
        if (accepted || layout.storage.size() != models.size())
            FatalErrorInFunction << "Ambiguous state ownership" << exit(FatalError);

        const bool fixed = !plan.components.empty()
            && plan.components.front().scheme != cellComponentIntegrator::adaptive;
        if (fixed && (plan.substeps < 1 || plan.components.size() != models.size()))
            FatalErrorInFunction << "Invalid fixed-step plan" << exit(FatalError);
        label offset = 0;
        for (size_t b=0; b<models.size(); ++b)
        {
            const auto& v = layout.storage[b];
            const label n = models[b]->cellSize(layout.exchanges);
            if
            (
                (v.pointMap ? v.pointMap->size() : v.points) < layout.first+lanes()*groups()
             || (v.rows ? v.rows->size()!=v.points : !v.states)
             || (fixed && (!v.rates || v.rows))
             || (!v.rows && (v.pointStride < 1 || v.stateStride < 1))
             || v.size() != n
            )
                FatalErrorInFunction << "Invalid model storage" << exit(FatalError);
            if (fixed)
            {
                const auto& component = plan.components[b];
                if (component.offset != offset || component.size != n
                 || component.scheme == cellComponentIntegrator::adaptive)
                    FatalErrorInFunction << "Invalid fixed state slice" << exit(FatalError);
            }
            offset += n;
            if (v.rows || v.pointMap)
            {
                for (label i=layout.first; i<layout.first+lanes()*groups(); ++i)
                {
                    const label p = v.point(i);
                    if (p < 0 || p >= v.points)
                        FatalErrorInFunction << "Invalid mapped point" << exit(FatalError);
                    if (v.rows && (!v.rows->set(p) || (*v.rows)[p].size() != v.width))
                        FatalErrorInFunction << "Invalid state row" << exit(FatalError);
                }
            }
            for (label j=0; j<n; ++j)
                if (v.slot(j)<0 || v.slot(j)>=v.width)
                    FatalErrorInFunction << "Invalid state slot" << exit(FatalError);
        }
        trial_.setSize(nEqns());
        if (layout.device && (!fixed || layout.first != 0 || groups() != 1))
            FatalErrorInFunction
                << "A device cell group needs fixed steps and one group of"
                << " every cell" << exit(FatalError);
        if (fixed)
        {
            fixed_ = plan;
            signals_.setSize(lanes());
            // Models with their own update take no gate coefficients
            for (size_t b=0; b<plan.components.size(); ++b)
                if
                (
                    plan.components[b].scheme == cellComponentIntegrator::rushLarsen
                 && !system_.model(b).advancesOwnCells()
                )
                    gates_.setSize(lanes()*nEqns());
            if (layout.device)
            {
                for (const auto& v : layout.storage)
                    if (v.pointMap)
                        FatalErrorInFunction << "A device cell group cannot"
                            << " map its cells" << exit(FatalError);
#ifdef HAS_CUDA
                hostSignals_.setSize(nCouplingSignals*lanes());
                cudaCheck
                (
                    cudaMalloc(&deviceSignals_, sizeof(double)*hostSignals_.size()),
                    "signal allocation"
                );
#else
                FatalErrorInFunction << "A device cell group needs a CUDA build"
                    << exit(FatalError);
#endif
            }
            return;
        }
    }
    else if (layout.device)
    {
        FatalErrorInFunction << "A device cell group needs model storage"
            << exit(FatalError);
    }
    if (accepted && accepted->size() != lanes()*groups())
    {
        FatalErrorInFunction << "Wrong number of accepted states" << exit(FatalError);
    }
    if (!accepted && layout.storage.empty()) owned_.setSize(lanes()*groups());
    forAll(states_, i)
    {
        if (!accepted)
        {
            owned_.set(i, new scalarField);
            system_.initialise(layout.first+i, owned_[i]);
        }
        else if (!states_.set(i) || states_[i].size() != nEqns())
        {
            FatalErrorInFunction << "Invalid accepted state " << i << exit(FatalError);
        }
    }
    solver_ = cellIntegrator::New(equations_, solver, plan);
}

cellIntegrationGroup::~cellIntegrationGroup()
{
#ifdef HAS_CUDA
    if (deviceSignals_) cudaFree(deviceSignals_);
#endif
}

const scalarField& cellIntegrationGroup::acceptedPoint(label k) const
{
    if (k < 0 || k >= groups()*lanes())
        FatalErrorInFunction << "Invalid point" << exit(FatalError);
    if (layout_.storage.empty()) return states_[k];
    label offset = 0;
    for (const auto& v : layout_.storage)
    {
        if (v.fetch) v.fetch();
    }
    for (const auto& v : layout_.storage)
        for (label j=0; j<v.size(); ++j)
            trial_[offset++] = v.value(startPoint()+k, j);
    return trial_;
}

void cellIntegrationGroup::scatter(label k, const UList<scalar>& y)
{
    label offset = 0;
    for (const auto& v : layout_.storage)
    {
        for (label j=0; j<v.size(); ++j)
            v.value(startPoint()+k, j) = y[offset++];
        if (v.changed) v.changed();
    }
}

void cellIntegrationGroup::restorePoint
(
    label k, const UList<scalar>& y, scalar step
)
{
    if (k < 0 || k >= groups()*lanes() || y.size() != nEqns())
        FatalErrorInFunction << "Invalid restart state" << exit(FatalError);
    if (layout_.storage.empty()) states_[k] = y;
    else scatter(k, y);
    steps_[k] = step;
}

void cellIntegrationGroup::selectGroup(label group)
{
    if (group < 0 || group >= groups())
    {
        FatalErrorInFunction << "Invalid cell group " << group << exit(FatalError);
    }
    group_ = group;
}

void cellIntegrationGroup::advancePoint(label lane, scalar from, scalar to)
{
    if (lane < 0 || lane >= lanes())
        FatalErrorInFunction << "Lane " << lane << " is outside 0.."
            << lanes()-1 << exit(FatalError);
    scalar& step = steps_[index(lane)];
    step = min(step, to-from);
    advancePoint(lane, from, to, step);
}

void cellIntegrationGroup::advancePoint
(
    label lane, scalar from, scalar to, scalar& step
)
{
    if (lane < 0 || lane >= lanes())
        FatalErrorInFunction << "Invalid lane" << exit(FatalError);
    if (!fixed_.components.empty())
    {
        advanceRange(lane, 1, from, to);
        step = (to-from)/fixed_.substeps;
        return;
    }
    if (layout_.sample) layout_.sample(firstPoint()+lane, inputs_[lane].prescribed);
    equations_.bind(point(lane), inputs_[lane]);
    if (layout_.storage.empty()) solver_->solve(from, to, states_[index(lane)], step);
    else
    {
        acceptedPoint(index(lane));
        solver_->solve(from, to, trial_, step);
        scatter(index(lane), trial_);
    }
}

void cellIntegrationGroup::advance(scalar from, scalar to)
{
    advanceRange(0, lanes(), from, to);
}

void cellIntegrationGroup::advanceRange(label lane, label count, scalar from, scalar to)
{
    if (lane < 0 || count < 1 || lane+count > lanes())
        FatalErrorInFunction << "Invalid batch range" << exit(FatalError);
    if (layout_.device)
    {
        if (lane != 0 || count != lanes())
            FatalErrorInFunction << "A device cell group advances every cell"
                << " together" << exit(FatalError);
        advanceDevice(from, to);
    }
    else if (!fixed_.components.empty()) advanceBatch(lane, count, from, to);
    else for (label j=0; j<count; ++j) advancePoint(lane+j, from, to);
}

void cellIntegrationGroup::advanceBatch(label lane, label count, scalar from, scalar to)
{
    const label first = firstPoint()+lane;
    if (layout_.sample)
        for (label j=0; j<count; ++j)
            layout_.sample(first+j, inputs_[lane+j].prescribed);
    cellBatch batch
    {
        first, count, inputs_.cdata()+lane, signals_.data(),
        gates_.empty() ? nullptr : gates_.data(), layout_.exchanges, from
    };
    fixed_.advanceFixed
    (
        from, to,
        [&](scalar t)
        {
            batch.time = t;
            system_.evaluateBatch(batch);
        },
        [&](size_t b, const cellComponentIntegrator& block, scalar dt)
        {
            const cellOdeModel& model = system_.model(b);
            if (model.advancesOwnCells())
            {
                cellBatch own = batch;
                own.pointMap = layout_.storage[b].pointMap;
                own.gates = nullptr;
                model.advanceBatch
                (
                    own, dt, block.scheme == cellComponentIntegrator::rushLarsen
                );
            }
            else
            {
                block.advanceBatch(dt, layout_.storage[b], batch);
            }
        }
    );
    for (const auto& v : layout_.storage)
        if (v.changed) v.changed();
}

cellDeviceBatch cellIntegrationGroup::deviceBatch(scalar from, scalar to) const
{
    cellDeviceBatch batch;
    batch.count = lanes();
    batch.inputs = inputs_.cdata();
    batch.signals = deviceSignals_;
    batch.exchanges = layout_.exchanges;
    batch.time = from;
    batch.from = from;
    batch.to = to;
    return batch;
}

void cellIntegrationGroup::advanceDevice(scalar from, scalar to)
{
#ifdef HAS_CUDA
    // The prescribed signals hold for the interval. Every other row is
    // written by a model at each stage before any model reads it.
    const label n = lanes();
    for (label j=0; j<n; ++j)
    {
        if (layout_.sample) layout_.sample(firstPoint()+j, inputs_[j].prescribed);
        for (label s=0; s<nCouplingSignals; ++s)
            hostSignals_[s*n+j] = inputs_[j].prescribed.value[s];
    }
    cudaCheck
    (
        cudaMemcpy
        (
            deviceSignals_, hostSignals_.cdata(), sizeof(double)*hostSignals_.size(),
            cudaMemcpyHostToDevice
        ),
        "signal upload"
    );
    cellDeviceBatch batch = deviceBatch(from, to);
    for (size_t b=0; b<fixed_.components.size(); ++b)
        system_.model(b).beginDevice(batch);
    fixed_.advanceFixed
    (
        from, to,
        [&](scalar t)
        {
            batch.time = t;
            system_.evaluateDevice(batch);
        },
        [&](size_t b, const cellComponentIntegrator& block, scalar dt)
        {
            system_.model(b).advanceDevice
            (
                batch, dt, block.scheme == cellComponentIntegrator::rushLarsen
            );
        }
    );
    batch.time = to;
    for (size_t b=0; b<fixed_.components.size(); ++b)
        system_.model(b).endDevice(batch);
#else
    (void)from;
    (void)to;
#endif
}

void cellIntegrationGroup::observeDevice(scalar t, List<cellSignals>& stages)
{
    if (!layout_.device)
        FatalErrorInFunction << "Not a device cell group" << exit(FatalError);
#ifdef HAS_CUDA
    cellDeviceBatch batch = deviceBatch(t, t);
    system_.evaluateDevice(batch, true);
    cudaCheck
    (
        cudaMemcpy
        (
            hostSignals_.data(), deviceSignals_, sizeof(double)*hostSignals_.size(),
            cudaMemcpyDeviceToHost
        ),
        "signal download"
    );
    const label n = lanes();
    stages.setSize(n);
    for (label j=0; j<n; ++j)
        for (label s=0; s<nCouplingSignals; ++s)
            stages[j].value[s] = hostSignals_[s*n+j];
#else
    (void)t;
    (void)stages;
#endif
}

cellSignals cellIntegrationGroup::output(label lane, scalar t)
{
    if (layout_.sample) layout_.sample(firstPoint()+lane, inputs_[lane].prescribed);
    return system_.evaluate(point(lane), t, states(lane), scratch_, inputs_[lane], true);
}

}
