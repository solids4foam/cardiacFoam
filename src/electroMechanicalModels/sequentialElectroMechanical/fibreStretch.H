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

Description
    The fibre stretch lambda = |F f0| of a displacement D in the total
    Lagrangian convention, F = I + grad(D)^T.

SourceFiles
    fibreStretch.C
\*---------------------------------------------------------------------------*/

#ifndef fibreStretch_H
#define fibreStretch_H

#include "volFields.H"

namespace Foam
{

//- Fill lambda with the stretch of the fibres f0 under the displacement D
void fibreStretch
(
    const volVectorField& D,
    const volVectorField& f0,
    scalarField& lambda
);

} // End namespace Foam

#endif

// ************************************************************************* //
