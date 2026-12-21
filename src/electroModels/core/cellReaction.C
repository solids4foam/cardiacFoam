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


#include "cellReaction.H"
#include "cellModelAssembly.H"
#include "activeTensionModel.H"

namespace Foam
{

cellReaction::cellReaction
(
    ionicPopulations& populations, const scalarField& activation
)
:
    populations_(populations),
    ionic_(populations.model()),
    activation_(&activation),
    pulses_(populations.size())
{
    forAll(pulses_, k)
    {
        pulses_[k] = populations_[k].model.activationPulseDuration();
    }
}

bool cellReaction::readRestartState(const fvMesh& mesh)
{
    ionicLoaded_ = ionic_.readRestartState(mesh);
    return ionicLoaded_;
}

void cellReaction::report() const
{
    label onDevice = 0;
    for (const auto& b : blocks_) onDevice += b.cells->onDevice();
    const label total = returnReduce(blocks_.size(), sumOp<label>());
    reduce(onDevice, sumOp<label>());
    Info<< "Shared cellular reaction: " << ionic_.type() << " + "
        << tension_->type() << ", troponin feedback "
        << Switch(tension_->selectedExchanges() != 0) << ", on the "
        << (onDevice == total ? "device" : onDevice ? "device and host" : "host")
        << nl;
}

void cellReaction::bind
(
    activeTensionModel& tension, const dictionary& dict,
    const scalarField& stretch, scalarField& ta, bool tensionLoaded
)
{
    if (!blocks_.empty() || ionic_.step().size() != tension.nIntegrationPoints())
        FatalIOErrorInFunction(dict) << "Invalid reaction population" << exit(FatalIOError);

    // Stretch and its rate come from the domain at every step.
    const couplingSignalSet stretchSignals =
        couplingSignalBit(CouplingSignal::STRETCH)
      | couplingSignalBit(CouplingSignal::STRETCH_RATE);
    const couplingSignalSet exchanges = tension.selectedExchanges();

    const auto mount = [&](block& b)
    {
        b.cells = cellModelAssembly::mount
        (
            {{&b.member, nullptr}, {&tension, b.points}},
            b.member.step().size(), dict, stretchSignals, exchanges
        );
        // The first adaptive step of every cell is the model's own.
        for (label i=0; i<b.cells->size(); ++i)
        {
            b.cells->step(i, b.member.step()[i]);
        }
    };
    for (label k=0; k<populations_.size(); ++k)
    {
        // Validate every member even when its region is empty on this rank.
        blocks_.append(new block(populations_[k].model, populations_[k].points));
        if (activation_) blocks_.last().pulse = pulses_[k];
        mount(blocks_.last());
    }
    // The tension model is shared: once a population runs on the host, so do
    // the populations mounted on the device before it.
    for (auto& b : blocks_)
    {
        if (b.cells->onDevice() && !tension.onDevice()) mount(b);
    }
    if (ionicLoaded_ != tensionLoaded)
    {
        FatalErrorInFunction
            << "Incomplete coupled restart. Missing "
            << (ionicLoaded_ ? "active tension" : "ionic")
            << " state. Restore both model files from the same time."
            << exit(FatalError);
    }

    tension_ = &tension;
    stretch_ = &stretch;
    ta_ = &ta;
}

void cellReaction::advance
(
    scalar start, scalar dt, const scalarField& voltage, scalarField& current
)
{
    if (!tension_)
    {
        ionic_.advanceReaction(start, dt, voltage, current);
        return;
    }
    advanceBound(start, dt, &voltage, &current);
}

void cellReaction::advance(scalar start, scalar dt)
{
    advanceBound(start, dt, nullptr, nullptr);
}

void cellReaction::advanceBound
(
    scalar start, scalar dt, const scalarField* voltage, scalarField* current
)
{
    const label n = tension_ ? tension_->nIntegrationPoints() : -1;
    if
    (
        !tension_
     || (voltage ? voltage->size() != n || current->size() != n : !activation_)
     || (activation_ && activation_->size() != n)
     || stretch_->size() != n || ta_->size() != n
     || ionic_.step().size() != n || dt <= 0
    )
    {
        FatalErrorInFunction << "Invalid reaction fields or interval" << exit(FatalError);
    }

    activeTensionModel& tension = *tension_;
    const scalarField& stretch = *stretch_;
    scalarField& ta = *ta_;

    const scalar from = 1000*start, to = 1000*(start+dt);
    for (auto& b : blocks_)
    {
        auto& member = b.member;
        auto& cells = *b.cells;
        for (label local=0; local<cells.size(); ++local)
        {
            const label i = b.point(local);
            auto& input = cells.inputs(local);
            input = cellOdeInputs();
            if (voltage)
            {
                member.prepareReaction(local, (*voltage)[i], input);
                // Voltage ramps are in domain order (V/s equals mV/ms).
                if (input.prescribedVoltage)
                    input.voltageRate = ionic_.VmRateSI(i);
            }
            input.prescribed[CouplingSignal::STRETCH] = stretch[i];
            input.prescribed[CouplingSignal::STRETCH_RATE] =
                (stretch[i]-tension.previousStretch(i))/(1000*dt);
        }

        // The member's own interval, as the composite model hands it over
        if (voltage)
        {
            b.voltage.setSize(cells.size());
            forAll(b.voltage, local) b.voltage[local] = (*voltage)[b.point(local)];
            if (ionic_.hasVmRate())
            {
                b.voltageRate.setSize(cells.size());
                forAll(b.voltageRate, local)
                    b.voltageRate[local] = ionic_.VmRateSI(b.point(local));
                member.setVmRate(b.voltageRate);
            }
        }
        member.beginReaction(start, dt, voltage ? &b.voltage : nullptr);

        // A point excited at its activation time is stimulated at the trial
        // times inside its pulse window.
        for (label local=0; activation_ && local<cells.size(); ++local)
        {
            auto& input = cells.inputs(local);
            const scalar at = (*activation_)[b.point(local)];
            input.stimulusOn = at < 0 ? GREAT : 1000*at;
            input.stimulusOff = input.stimulusOn + b.pulse;
        }
        cells.advance(0, cells.size(), from, to);

        if (cells.onDevice())
        {
            // The rate signals of the accepted states, then the current; the
            // tension model keeps its stretch history on the host.
            cells.observeDevice(to);
            member.endReactions(b.current);
            b.tension.setSize(cells.size());
            cells.deviceSignal(CouplingSignal::ACTIVE_TENSION, b.tension);
            for (label local=0; local<cells.size(); ++local)
            {
                const label i = b.point(local);
                const cellOdeInputs& input = cells.inputs(local);
                if (current) (*current)[i] = b.current[local];
                tension.acceptReaction(i, to, input, input.prescribed);
                ta[i] = b.tension[local];
            }
        }
        else
        {
            for (label local=0; local<cells.size(); ++local)
            {
                const label i = b.point(local);
                const auto stage = cells.observe(local, to);
                const scalar Iion = member.endReaction
                (
                    local, cells.inputs(local), stage, cells.exchanges()
                );
                if (current) (*current)[i] = Iion;
                tension.acceptReaction(i, to, cells.inputs(local), stage);
                ta[i] = stage[CouplingSignal::ACTIVE_TENSION];
            }
        }
        member.finishReaction();
        member.clearVmRate();
    }
}

}
