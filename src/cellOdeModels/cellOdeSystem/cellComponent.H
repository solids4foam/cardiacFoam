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

#ifndef cellComponent_H
#define cellComponent_H

#include "cellOdeModel.H"
#include "dictionary.H"

namespace Foam
{

// What a model family exposes so that its cells can be mounted with those
// of other families in one system per cell. The assembly sees a model only
// through this interface.
class cellComponent
{
public:
    virtual ~cellComponent() = default;

    //- Equations of one cell, or nullptr for a model that cannot be mounted
    virtual const cellOdeModel* cellOde() const { return nullptr; }

    //- Native state storage for the selected exchanges
    virtual cellStateView cellStorage(unsigned) { return {}; }

    //- Whether the model's states are resident on the device
    virtual bool onDevice() const { return false; }
    //- Keep the model's states on the host: its cells are mounted in a
    //  system that runs on the host
    virtual void useHost() {}
    //- State-major batched storage, or one row per point
    virtual bool isBatched() const { return false; }

    //- Dictionary that holds the model's ODESolver block
    virtual const dictionary& cellSettings() const = 0;

    //- The method the model selected for its cells from its ODESolver
    virtual cellOdeMethods::method cellMethod() const = 0;

    //- Model name for messages
    virtual word cellName() const = 0;
};

}
#endif
