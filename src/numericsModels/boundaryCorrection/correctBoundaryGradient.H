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
    Foam::correctBoundaryGradient

Description
    Wall values of a cell gradient, with the correction of a
    nonOrthogonalFixedValue wall taken from the new gradient.

SourceFiles
    correctBoundaryGradient.C
\*---------------------------------------------------------------------------*/

#ifndef correctBoundaryGradient_H
#define correctBoundaryGradient_H

#include "gaussGrad.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Wall values of the cell gradient gGrad of vsf, with the correction of a
//  nonOrthogonalFixedValue patch taken from gGrad; with nonOrthogonalOnly,
//  on the nonOrthogonalFixedValue patches only
void correctBoundaryGradient
(
    const volScalarField& vsf,
    volVectorField& gGrad,
    const bool nonOrthogonalOnly = false
);

//- Wall values of the cell gradient of a non-scalar field
template<class Type>
void correctBoundaryGradient
(
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    GeometricField
    <
        typename outerProduct<vector, Type>::type, fvPatchField, volMesh
    >& gGrad,
    const bool nonOrthogonalOnly = false
)
{
    if (!nonOrthogonalOnly)
    {
        fv::gaussGrad<Type>::correctBoundaryConditions(vf, gGrad);
    }
}

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
