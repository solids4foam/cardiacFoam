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

Namespace
    Foam::conformingRegions

Description
    The check that two regions hold the same mesh with the same cell order,
    on every processor, as a coupling that passes fields by cell index needs.
    Cell centres of the undeformed meshes are compared within a tenth of the
    cell thickness.

SourceFiles
    conformingRegions.C
\*---------------------------------------------------------------------------*/

#ifndef conformingRegions_H
#define conformingRegions_H

#include "fvMesh.H"

namespace Foam
{
namespace conformingRegions
{

//- Stop unless cell i of electroMesh is cell i of solidMesh, on every
//  processor
void check(const fvMesh& electroMesh, const fvMesh& solidMesh);

} // End namespace conformingRegions
} // End namespace Foam

#endif

// ************************************************************************* //
