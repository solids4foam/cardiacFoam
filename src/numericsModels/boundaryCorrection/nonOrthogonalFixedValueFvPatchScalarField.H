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

Class
    Foam::nonOrthogonalFixedValueFvPatchScalarField

Description
    Fixed value whose face normal gradient carries the non-orthogonal
    correction of the boundary face (nonOrthogonalFixedValue).

SourceFiles
    nonOrthogonalFixedValueFvPatchScalarField.C
\*---------------------------------------------------------------------------*/

#ifndef nonOrthogonalFixedValueFvPatchScalarField_H
#define nonOrthogonalFixedValueFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
          Class nonOrthogonalFixedValueFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class nonOrthogonalFixedValueFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{
    // Private Data

        //- Name of the registered cell gradient of the field
        word gradName_;

        //- Whether the missing-gradient note has been printed
        mutable bool warned_;


    // Private Member Functions

        //- Explicit correction k.grad(q)_P on each face, from the owner
        //  cell gradients ownerGrad
        tmp<scalarField> correction(const vectorField& ownerGrad) const;

        //- Explicit correction with the registered cell gradient
        tmp<scalarField> correction() const;


public:

    //- Runtime type information
    TypeName("nonOrthogonalFixedValue");


    // Constructors

        //- Construct from patch and internal field
        nonOrthogonalFixedValueFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        nonOrthogonalFixedValueFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping onto a new patch
        nonOrthogonalFixedValueFvPatchScalarField
        (
            const nonOrthogonalFixedValueFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy construct
        nonOrthogonalFixedValueFvPatchScalarField
        (
            const nonOrthogonalFixedValueFvPatchScalarField&
        );

        //- Copy construct setting internal field reference
        nonOrthogonalFixedValueFvPatchScalarField
        (
            const nonOrthogonalFixedValueFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new nonOrthogonalFixedValueFvPatchScalarField(*this)
            );
        }

        //- Clone with an internal field reference
        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new nonOrthogonalFixedValueFvPatchScalarField(*this, iF)
            );
        }


    // Member Functions

        //- Face normal gradient with the non-orthogonal correction
        virtual tmp<scalarField> snGrad() const;

        //- Face normal gradient with the correction from the given owner
        //  cell gradients, e.g. those a gradient scheme has just computed
        tmp<scalarField> snGradFromGradient(const vectorField& ownerGrad) const;

        //- Boundary coefficients of the face normal gradient
        virtual tmp<scalarField> gradientBoundaryCoeffs() const;

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
