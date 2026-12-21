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

    for (label k=0; k<populations_.size(); ++k)
    {
        ionicModel& member = populations_[k].model;
        const labelList* points = populations_[k].points;
        // Validate every member even when its region is empty on this rank.
        blocks_.append(new block(member, points));
        if (activation_) blocks_.last().pulse = pulses_[k];
        auto& cells = blocks_.last().cells;
        cells = cellModelAssembly::mount
        (
            {{&member, nullptr}, {&tension, points}}, member.step().size(),
            dict, stretchSignals, exchanges
        );
        // The first adaptive step of every cell is the model's own.
        for (label i=0; i<cells->size(); ++i)
        {
            cells->step(i, member.step()[i]);
        }
    }
    Info<< "Shared cellular reaction: " << ionic_.type() << " + " << tension.type()
        << ", troponin feedback " << Switch(exchanges != 0) << nl;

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

        // Advance uninterrupted points together; split a point only where
        // its own pulse starts or ends inside the interval.
        label begin = 0;
        for (label local=0; activation_ && local<cells.size(); ++local)
        {
            auto& input = cells.inputs(local);
            const scalar at = (*activation_)[b.point(local)];
            const scalar on = at < 0 ? GREAT : 1000*at;
            const scalar off = on + b.pulse;
            input.stimulated = from >= on && from < off;
            if (!((on > from && on < to) || (off > from && off < to)))
            {
                continue;
            }
            if (begin < local) cells.advance(begin, local-begin, from, to);
            begin = local+1;
            scalar edgeFrom = from;
            for (const scalar edge : {on, off, to})
            {
                const scalar edgeTo = min(edge, to);
                if (edgeTo <= edgeFrom) continue;
                input.stimulated = edgeFrom >= on && edgeFrom < off;
                if (edgeTo > edgeFrom+SMALL)
                {
                    cells.advance(local, 1, edgeFrom, edgeTo);
                }
                edgeFrom = edgeTo;
            }
        }
        if (begin < cells.size())
        {
            cells.advance(begin, cells.size()-begin, from, to);
        }

        for (label local=0; local<cells.size(); ++local)
        {
            const label i = b.point(local);
            const auto stage = cells.observe(local, to);
            if (current)
            {
                (*current)[i] =
                    member.reactionCurrent(local, to, stage, cells.exchanges());
            }
            tension.acceptReaction(i, to, cells.inputs(local), stage);
            ta[i] = stage[CouplingSignal::ACTIVE_TENSION];
        }
    }
}

void cellReaction::refreshIonicOutputs(scalar t)
{
    const scalar time = 1000*t;
    for (auto& b : blocks_)
    {
        auto& cells = *b.cells;
        for (label local=0; local<cells.size(); ++local)
        {
            (void)b.member.reactionCurrent
            (
                local, time, cells.observe(local, time), cells.exchanges()
            );
        }
    }
}

}
