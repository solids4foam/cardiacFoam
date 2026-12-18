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

#include "nonOrthogonalFixedValueFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::nonOrthogonalFixedValueFvPatchScalarField::
nonOrthogonalFixedValueFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    gradName_("grad(" + iF.name() + ")"),
    warned_(false)
{}


Foam::nonOrthogonalFixedValueFvPatchScalarField::
nonOrthogonalFixedValueFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict),
    gradName_
    (
        dict.getOrDefault<word>("gradName", "grad(" + iF.name() + ")")
    ),
    warned_(false)
{}


Foam::nonOrthogonalFixedValueFvPatchScalarField::
nonOrthogonalFixedValueFvPatchScalarField
(
    const nonOrthogonalFixedValueFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    gradName_(ptf.gradName_),
    warned_(false)
{}


Foam::nonOrthogonalFixedValueFvPatchScalarField::
nonOrthogonalFixedValueFvPatchScalarField
(
    const nonOrthogonalFixedValueFvPatchScalarField& ptf
)
:
    fixedValueFvPatchScalarField(ptf),
    gradName_(ptf.gradName_),
    warned_(ptf.warned_)
{}


Foam::nonOrthogonalFixedValueFvPatchScalarField::
nonOrthogonalFixedValueFvPatchScalarField
(
    const nonOrthogonalFixedValueFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(ptf, iF),
    gradName_(ptf.gradName_),
    warned_(ptf.warned_)
{}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::tmp<Foam::scalarField>
Foam::nonOrthogonalFixedValueFvPatchScalarField::correction() const
{
    const volVectorField* gradPtr =
        db().cfindObject<volVectorField>(gradName_);

    if (!gradPtr)
    {
        if (!warned_)
        {
            Info<< type() << " on patch " << patch().name() << ": "
                << gradName_ << " is not registered yet; the correction is"
                << " zero until it is" << endl;
            warned_ = true;
        }
        return tmp<scalarField>::New(size(), Zero);
    }

    return correction
    (
        vectorField(gradPtr->primitiveField(), patch().faceCells())
    );
}


Foam::tmp<Foam::scalarField>
Foam::nonOrthogonalFixedValueFvPatchScalarField::correction
(
    const vectorField& ownerGrad
) const
{
    // Tangential part of C_f - C_P: the owner centre moved to the foot of
    // the face normal through the face centre
    const vectorField n(patch().nf());
    const vectorField k((I - sqr(n)) & (patch().Cf() - patch().Cn()));

    return k & ownerGrad;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::scalarField>
Foam::nonOrthogonalFixedValueFvPatchScalarField::snGrad() const
{
    return
        patch().deltaCoeffs()
       *(*this - (patchInternalField() + correction()));
}


Foam::tmp<Foam::scalarField>
Foam::nonOrthogonalFixedValueFvPatchScalarField::snGradFromGradient
(
    const vectorField& ownerGrad
) const
{
    return
        patch().deltaCoeffs()
       *(*this - (patchInternalField() + correction(ownerGrad)));
}


Foam::tmp<Foam::scalarField>
Foam::nonOrthogonalFixedValueFvPatchScalarField::gradientBoundaryCoeffs() const
{
    return patch().deltaCoeffs()*(*this - correction());
}


void Foam::nonOrthogonalFixedValueFvPatchScalarField::write(Ostream& os) const
{
    fixedValueFvPatchScalarField::write(os);
    os.writeEntry("gradName", gradName_);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        nonOrthogonalFixedValueFvPatchScalarField
    );
}

// ************************************************************************* //
