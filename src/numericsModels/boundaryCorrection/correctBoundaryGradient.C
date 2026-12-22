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

#include "correctBoundaryGradient.H"
#include "nonOrthogonalFixedValueFvPatchScalarField.H"

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

void Foam::correctBoundaryGradient
(
    const volScalarField& vsf,
    volVectorField& gGrad,
    const bool nonOrthogonalOnly
)
{
    auto& gGradbf = gGrad.boundaryFieldRef();

    forAll(vsf.boundaryField(), patchi)
    {
        const fvPatchScalarField& psf = vsf.boundaryField()[patchi];

        if (psf.coupled())
        {
            continue;
        }

        const vectorField n
        (
            vsf.mesh().Sf().boundaryField()[patchi]
          / vsf.mesh().magSf().boundaryField()[patchi]
        );

        const auto* nonOrthPtr =
            isA<nonOrthogonalFixedValueFvPatchScalarField>(psf);

        if (nonOrthogonalOnly && !nonOrthPtr)
        {
            continue;
        }

        const scalarField snGrad
        (
            nonOrthPtr
          ? nonOrthPtr->snGradFromGradient
            (
                vectorField(gGrad.primitiveField(), psf.patch().faceCells())
            )
          : psf.snGrad()
        );

        gGradbf[patchi] += n*(snGrad - (n & gGradbf[patchi]));
    }
}


// ************************************************************************* //
