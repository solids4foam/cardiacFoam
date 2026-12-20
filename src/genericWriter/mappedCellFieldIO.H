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


Function
    Foam::writeMappedCellField

Description
    Write a cell field of a sub-mesh on its support mesh, zero outside it.

SourceFiles
    mappedCellFieldIO.C

\*---------------------------------------------------------------------------*/

#ifndef mappedCellFieldIO_H
#define mappedCellFieldIO_H

#include "volFields.H"

namespace Foam
{

//- Write subField on supportMesh, zero outside it; cellMap is the
//  support-mesh cell of each sub-mesh cell
void writeMappedCellField
(
    const volScalarField& subField,
    const fvMesh& supportMesh,
    const labelUList& cellMap
);

} // End namespace Foam

#endif

// ************************************************************************* //
