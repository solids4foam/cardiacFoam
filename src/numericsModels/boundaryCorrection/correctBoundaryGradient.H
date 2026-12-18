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
    Wall values of a cell gradient, as gaussGrad::correctBoundaryConditions
    sets them: the tangential part from the patch values of the gradient, the
    normal part from the patch normal gradient of the field.

    On a nonOrthogonalFixedValue patch, the normal gradient carries the
    correction k.grad(q)_P. The patch takes grad(q)_P from the registry, which
    while a gradient scheme computes a new gradient still holds the previous
    one, so the wall values would lag one evaluation behind. Here the
    correction uses the new gradient itself, whatever the patch's gradName.
    When the scheme computes that gradient from the field alone, as
    sealedWallLeastSquares does, the wall values are a function of the field
    alone too, which a Newton solve of a residual that contains them needs.
    correctedGauss starts by default from the stored gradient, so its result
    stays a function of the previous one; with start gauss it is a function
    of the field, equal to the converged corrected gradient only when nCorr
    is large enough.

    With nonOrthogonalOnly, only the nonOrthogonalFixedValue patches are
    set, for a gradient whose other wall values are already set.

    The template calls gaussGrad::correctBoundaryConditions, for fields other
    than scalar ones, where no nonOrthogonalFixedValue patch exists.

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
