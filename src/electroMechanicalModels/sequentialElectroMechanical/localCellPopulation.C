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

#include "localCellPopulation.H"
#include "fvMesh.H"
#include "electroDictionaries.H"
#include "IOdictionary.H"
#include "IOField.H"
#include <algorithm>
#include <cmath>

namespace Foam
{
namespace electroMechanicalModels
{

localCellPopulation::localCellPopulation
(
    const fvMesh& mesh, const dictionary& dict, activeTensionModel& tension
)
:
    activation_(mesh.lookupObject<volScalarField>("activationTime")),
    ionic_
    (
        ionicModel::New
        (
            IOdictionary
            (
                IOobject
                (
                    electroDictionaries::ionicFile, mesh.time().constant(), mesh,
                    IOobject::MUST_READ, IOobject::NO_WRITE, false
                )
            ),
            mesh.nCells(), mesh.time().deltaTValue(), true
        )
    ),
    checkpointName_
    (
        "localCellState_v1_" + ionic_->type() + "_" + tension.type()
      + (cellModelAssembly::selectedExchanges(tension) ? "_feedback" : "_oneWay")
    ),
    previous_(mesh.nCells(), 1)
{
    if (ionic_->hasSignal(CouplingSignal::CAI))
    {
        calcium_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "localCai", mesh.time().timeName(), mesh,
                    IOobject::NO_READ, IOobject::AUTO_WRITE
                ),
                mesh, dimensionedScalar("zero", dimMoles/dimVolume, 0)
            )
        );
    }
    if (ionic_->dict().found("ionicHeterogeneity"))
    {
        FatalIOErrorInFunction(dict)
            << "localCells requires homogeneous parameters" << exit(FatalIOError);
    }
    const auto& pulse = ionic_->stimulusProtocol();
    if
    (
        pulse.nStim1 != 1 || pulse.nStim2 != 0
     || pulse.stimStart != 0 || pulse.stimDuration <= 0
     || pulse.stimAmplitude <= 0 || pulse.stimPeriodS1 <= pulse.stimDuration
    )
    {
        FatalIOErrorInFunction(dict)
            << "Expected a single positive pulse at zero"
            << exit(FatalIOError);
    }
    cellModelAssembly::mount
    (
        {{&ionic_(), nullptr}, {&tension, nullptr}}, mesh.nCells(), dict,
        batches_,
        couplingSignalBit(CouplingSignal::STRETCH)
      | couplingSignalBit(CouplingSignal::STRETCH_RATE),
        cellModelAssembly::selectedExchanges(tension)
    );
}

IOobject localCellPopulation::checkpoint(IOobject::readOption read) const
{
    const fvMesh& mesh = activation_.mesh();
    return IOobject
    (
        checkpointName_, mesh.time().timeName(), mesh,
        read, IOobject::NO_WRITE, false
    );
}

// Rows follow mesh order, independent of batch width and the shorter tail.
// After the states come the next adaptive step (ms) and the stretch used
// at the previous reaction step.
label localCellPopulation::stride() const
{
    if (batches_.empty()) return 0;
    const label width = batches_[0].nEqns()+2;
    if (previous_.size() > labelMax/width)
    {
        FatalErrorInFunction << "Local checkpoint exceeds label range"
            << exit(FatalError);
    }
    return width;
}

void localCellPopulation::writeRestartState() const
{
    const label width = stride();
    IOField<scalar> data(checkpoint(IOobject::NO_READ), previous_.size()*width);
    for (const auto& cells : batches_)
    {
        for (label k=0; k<cells.groups()*cells.lanes(); ++k)
        {
            const label i = cells.startPoint()+k;
            const auto& y = cells.acceptedPoint(k);
            std::copy(y.begin(), y.end(), data.begin()+i*width);
            data[(i+1)*width-2] = cells.stepEstimate(k);
            data[(i+1)*width-1] = previous_[i];
        }
    }
    if (!data.writeObject(IOstreamOption(IOstreamOption::BINARY), true))
    {
        FatalErrorInFunction << "Cannot write " << data.objectPath() << exit(FatalError);
    }
}

void localCellPopulation::readRestartState(scalarField& ta)
{
    const label width = stride();
    IOField<scalar> data(checkpoint(IOobject::MUST_READ));
    if (data.size() != previous_.size()*width)
    {
        FatalErrorInFunction << "Wrong local cell state size in "
            << data.objectPath() << exit(FatalError);
    }
    forAll(data, k)
    {
        if (!std::isfinite(data[k]) || (k%width >= width-2 && data[k] <= 0))
        {
            FatalErrorInFunction << "Invalid local cell state at entry "
                << k << exit(FatalError);
        }
    }
    for (auto& cells : batches_)
    {
        for (label group=0; group<cells.groups(); ++group)
        {
            cells.selectGroup(group);
            for (label j=0; j<cells.lanes(); ++j)
            {
                const label i = cells.firstPoint()+j;
                cells.restorePoint
                (
                    i-cells.startPoint(),
                    SubList<scalar>(data, width-2, i*width),
                    data[(i+1)*width-2]
                );
                previous_[i] = data[(i+1)*width-1];
                cells.inputs(j).prescribed[CouplingSignal::STRETCH] = previous_[i];
                const scalar timeMs = 1000*activation_.time().value();
                publish(i, timeMs, cells.output(j, timeMs), ta);
            }
        }
    }
}

void localCellPopulation::publish
(
    label i, scalar timeMs, const cellSignals& result, scalarField& ta
)
{
    if
    (
        !std::isfinite(result[CouplingSignal::ACTIVE_TENSION])
     || (calcium_ && (!std::isfinite(result[CouplingSignal::CAI]) || result[CouplingSignal::CAI] <= 0))
    )
    {
        FatalErrorInFunction << "Invalid cell " << i << " at " << timeMs << " ms"
            << exit(FatalError);
    }
    ta[i] = result[CouplingSignal::ACTIVE_TENSION];
    if (calcium_) calcium_()[i] = result[CouplingSignal::CAI];
}

void localCellPopulation::advance
(
    scalar t, scalar dt, const scalarField& lambda, scalarField& ta
)
{
    const scalar end = 1000*t;
    const scalar duration = ionic_->stimulusProtocol().stimDuration;
    for (auto& cells : batches_)
    {
        for (label group=0; group<cells.groups(); ++group)
        {
            cells.selectGroup(group);
            const label first = cells.firstPoint();
            label begin = 0;
            for (label j=0; j<cells.lanes(); ++j)
            {
                const label i = first+j;
                auto& input = cells.inputs(j);
                input.prescribed[CouplingSignal::STRETCH] = lambda[i];
                input.prescribed[CouplingSignal::STRETCH_RATE] =
                    (lambda[i]-previous_[i])/(1000*dt);

                // A neighbour's stimulus must not split this cell's steps.
                const scalar at = activation_[i];
                const scalar start = at < 0 ? GREAT : 1000*at;
                const scalar stop = start+duration;
                scalar from = end-1000*dt;
                input.stimulated = from >= start && from < stop;
                if (!((start > from && start < end) || (stop > from && stop < end)))
                    continue;

                // Advance uninterrupted lanes together, then split only
                // the lane whose own stimulus changes inside this step.
                if (begin < j) cells.advanceRange(begin, j-begin, from, end);
                begin = j+1;
                for (scalar edge : {start, stop, end})
                {
                    const scalar to = min(edge, end);
                    if (to <= from) continue;
                    input.stimulated = from >= start && from < stop;
                    if (to > from+SMALL) cells.advancePoint(j, from, to);
                    from = to;
                }
            }
            if (begin < cells.lanes())
                cells.advanceRange(begin, cells.lanes()-begin, end-1000*dt, end);
            for (label j=0; j<cells.lanes(); ++j)
            {
                const label i = first+j;
                publish(i, end, cells.output(j, end), ta);
                previous_[i] = lambda[i];
            }
        }
    }
}

}
}
