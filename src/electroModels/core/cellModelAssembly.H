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

    reactionBlock(ionicModel& model, const labelList* map)
    :
        member(model), points(map)
    {}

    label point(label i) const { return points ? (*points)[i] : i; }
};

using reactionBlocks = PtrList<reactionBlock>;

void mountReaction
(
    ionicModel& ionic, activeTensionModel& tension, const dictionary& dict,
    reactionBlocks& blocks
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

// Mount the selected components in one system per point. Each model must
// have storage for the population. The models, their backing arrays
// and any external provider must outlive the groups.
void mount
(
    ionicModel* ionic, activeTensionModel* tension,
    label count, const dictionary& dict, PtrList<cellIntegrationGroup>& groups,
    const ElectromechanicalSignalProvider* provider = nullptr,
    const labelList* tensionPoints = nullptr
);

}
}
#endif
