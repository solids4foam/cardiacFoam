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
#include "PtrList.H"
#include "autoPtr.H"

namespace Foam
{
class fvMesh;
class ionicModel;
class activeTensionModel;

// The reaction of the cells of a domain: the ionic model and, once bound,
// an active tension model in the same cell system. The ionic model, the
// tension model and the bound fields must outlive it.
class cellReaction
{
    // One native ionic population per block. The optional point list maps
    // member-local indices to the mesh-order tension model and domain fields.
    struct block
    {
        ionicModel& member;
        const labelList* points;
        autoPtr<cellPopulation> cells;

        block(ionicModel& model, const labelList* map)
        :
            member(model), points(map)
        {}

        label point(label i) const { return points ? (*points)[i] : i; }
    };

    ionicModel& ionic_;
    PtrList<block> blocks_;
    bool ionicLoaded_ = false;
    activeTensionModel* tension_ = nullptr;
    const scalarField* stretch_ = nullptr;
    scalarField* ta_ = nullptr;

public:

    explicit cellReaction(ionicModel& ionic) : ionic_(ionic) {}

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

    // Domain time is in seconds and voltage in V. Advance the cells once
    // and publish the current (and the tension, when bound) from the
    // accepted state.
    void advance
    (
        scalar start, scalar dt, const scalarField& voltage, scalarField& current
    );
};

}
#endif
