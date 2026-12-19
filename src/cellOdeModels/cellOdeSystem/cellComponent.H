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

    //- State-major batched storage, or one row per point
    virtual bool isBatched() const { return false; }

    //- Whether the cells can advance on a device in a shared system:
    //  the model selected one and has device stages
    virtual bool cellDevice() const { return false; }

    //- The shared system runs on the host: from now on so does the
    //  model. Stops when the model's backend asks for the device; reason
    //  says why the host is used.
    virtual void releaseCellDevice(const std::string& reason) { (void)reason; }

    //- Dictionary that holds the model's ODESolver block
    virtual const dictionary& cellSettings() const = 0;

    //- Model name for messages
    virtual word cellName() const = 0;
};

}
#endif
