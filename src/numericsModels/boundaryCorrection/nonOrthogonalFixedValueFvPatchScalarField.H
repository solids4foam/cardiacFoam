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
    correction of the boundary face.

    OpenFOAM's fixedValue takes the normal gradient of a boundary face as
    (q_b - q_P)/(n.d), with d = C_f - C_P. That is the derivative along d,
    not along n, unless d is normal to the face: on a boundary face whose
    owner centre is not on the face normal through the face centre, the
    flux carries an O(1) relative error, of random sign from face to face.
    In a convergence study this gives an O(h) error confined to the first
    cell layer, so about h^1.5 in L2 and h in Linf.

    This condition corrects the cell value to the foot of the face normal,
    P' = C_P + k with k = (I - n n).d:

        snGrad = (q_b - (q_P + k.grad(q)_P))/(n.d)

    with grad(q)_P the cell gradient registered on the mesh under gradName
    (default grad(<field>)), lagged to its last evaluation. The implicit
    coefficient is that of fixedValue; the correction is explicit. Until the
    gradient is registered (in the first evaluation of the gradient itself)
    the correction is zero. A gradient scheme that sets the wall values of
    the gradient from snGrad should use correctBoundaryGradient, which takes
    the correction from the gradient it has just computed;
    sealedWallLeastSquares and correctedGauss do.

    The correction is only as good as the wall-cell gradient: with
    leastSquares, which pairs the face-centre value with the normal vector
    delta(), the wall-cell gradient is itself inconsistent. Use it with a
    gradient that takes boundary values at the face centres, such as
    sealedWallLeastSquares with the field's wall states published.

Usage
    \verbatim
    wall
    {
        type        nonOrthogonalFixedValue;
        value       uniform 0;
        gradName    grad(activationTime);  // optional
    }
    \endverbatim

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
