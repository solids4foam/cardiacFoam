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


#ifndef cellReaction_H
#define cellReaction_H

#include "cellPopulation.H"
#include "ionicPopulations.H"
#include "PtrList.H"
#include "autoPtr.H"

namespace Foam
{
class fvMesh;
class activeTensionModel;

// The reaction of the cells of a domain: its ionic populations and, once
// bound, an active tension model in the same cell system. The populations,
// the tension model and the bound fields must outlive it.
class cellReaction
{
    // One native ionic population per block. The optional point list maps
    // member-local indices to the mesh-order tension model and domain fields.
    struct block
    {
        ionicModel& member;
        const labelList* points;
        autoPtr<cellPopulation> cells;
        //- Pulse fired at the activation time, in ms
        scalar pulse = 0;
        //- Voltage (V) and its rate (V/s) of the member's points
        scalarField voltage, voltageRate;
        //- Current and active tension of the member's points on the device
        scalarField current, tension;

        block(ionicModel& model, const labelList* map)
        :
            member(model), points(map)
        {}

        label point(label i) const { return points ? (*points)[i] : i; }
    };

    ionicPopulations& populations_;
    ionicModel& ionic_;
    //- Activation time of every point (s), when the points are excited
    //  at it instead of reading a voltage
    const scalarField* activation_ = nullptr;
    //- Pulse of each ionic population (ms)
    scalarField pulses_;
    PtrList<block> blocks_;
    bool ionicLoaded_ = false;
    activeTensionModel* tension_ = nullptr;
    const scalarField* stretch_ = nullptr;
    scalarField* ta_ = nullptr;

    void advanceBound
    (
        scalar start, scalar dt, const scalarField* voltage,
        scalarField* current
    );

public:

    explicit cellReaction(ionicPopulations& populations)
    :
        populations_(populations),
        ionic_(populations.model())
    {}

    //- Points that integrate their own voltage, each excited at its
    //  activation time (s) by the first pulse of its ionic model's
    //  singleCellStimulus; a negative time never excites
    cellReaction(ionicPopulations& populations, const scalarField& activation);

    cellReaction(const cellReaction&) = delete;
    void operator=(const cellReaction&) = delete;

    ionicModel& ionic() { return ionic_; }

    // Read the ionic restart state; true when it was found.
    bool readRestartState(const fvMesh& mesh);

    // Mount the tension model with the ionic model, one system per ionic
    // population. Stretch is read and the unscaled tension written at every
    // advance. Both models must restart from the same time.
    void bind
    (
        activeTensionModel& tension, const dictionary& dict,
        const scalarField& stretch, scalarField& ta, bool tensionLoaded
    );

    // Log the bound models, the feedback and the backend over all ranks.
    // Collective: every rank calls it. bind itself communicates nothing,
    // so a rank may bind a cell of its own (pre-pacing).
    void report() const;

    // Domain time is in seconds and voltage in V. Advance the cells once
    // and publish the current (and the tension, when bound) from the
    // accepted state.
    void advance
    (
        scalar start, scalar dt, const scalarField& voltage, scalarField& current
    );

    // Advance the bound points excited at their activation time once, and
    // publish the tension from the accepted state.
    void advance(scalar start, scalar dt);
};

}
#endif
