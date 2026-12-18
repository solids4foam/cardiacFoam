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

#ifndef cellModelAssembly_H
#define cellModelAssembly_H

#include "cellIntegrationGroup.H"
#include "cellComponent.H"
#include "PtrList.H"

namespace Foam
{
class ElectromechanicalSignalProvider;
class ionicModel;
class activeTensionModel;

namespace cellModelAssembly
{

// Both parts of a shared reaction must come from the same restart time.
void checkRestart(bool ionicLoaded, bool tensionLoaded);

// One native ionic population per block. The optional point list maps
// member-local indices to the mesh-order tension model and domain fields.
struct reactionBlock
{
    ionicModel& member;
    const labelList* points;
    PtrList<cellIntegrationGroup> groups;
    //- Pulse fired at the activation time (ms); zero unless activated
    scalar pulse = 0;

    reactionBlock(ionicModel& model, const labelList* map)
    :
        member(model), points(map)
    {}

    label point(label i) const { return points ? (*points)[i] : i; }
};

using reactionBlocks = PtrList<reactionBlock>;

// The optional exchanges switched on by the tension model's dictionary:
// troponinFeedback selects the troponin binding rate.
couplingSignalSet selectedExchanges(const activeTensionModel& tension);

// Mount each ionic population with the tension model. With activated,
// the caller prescribes the activation time instead of a voltage: every
// member integrates its own voltage and fires its activation pulse.
void mountReaction
(
    ionicModel& ionic, activeTensionModel& tension, const dictionary& dict,
    reactionBlocks& blocks, bool activated = false
);

// Domain time is in seconds and voltage in V. Advance the pair once,
// then publish current and unscaled tension from the accepted state.
void advanceReaction
(
    reactionBlocks& blocks, ionicModel& ionic,
    activeTensionModel& tension, scalar start, scalar dt,
    const scalarField& voltage, scalarField& current,
    const scalarField& stretch, scalarField& ta
);

// Advance blocks mounted activated, without a tissue equation. Domain time
// and the activation time of each point are in seconds; a negative
// activation time never excites. A point is stimulated from its activation
// time for its block's pulse, and its interval is split at both pulse
// edges. Publish unscaled tension from the accepted state; no current. With
// refresh, recompute the ionic model's output variables at the end.
void advanceActivatedReaction
(
    reactionBlocks& blocks, activeTensionModel& tension, scalar start,
    scalar dt, const scalarField& activation, const scalarField& stretch,
    scalarField& ta, bool refresh
);

// One model of a shared cell system. The optional point list maps the
// population index to the model's own point index.
struct mountedModel
{
    cellComponent* model;
    const labelList* points;
};

// Mount the members in one system per point, in the order given. Each
// model must have storage for the population. The caller names the
// signals it prescribes in the inputs at every step and the optional
// exchanges between the models that are switched on; a provider supplies
// any signal still missing. The models, their backing arrays and the
// provider must outlive the groups.
void mount
(
    const std::vector<mountedModel>& members, label count, const dictionary& dict,
    PtrList<cellIntegrationGroup>& groups, couplingSignalSet prescribed = 0,
    couplingSignalSet exchanges = 0,
    const ElectromechanicalSignalProvider* provider = nullptr
);


}
}
#endif
