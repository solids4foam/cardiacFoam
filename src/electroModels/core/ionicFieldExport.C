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

#include "ionicFieldExport.H"
#include "ionicModel.H"
#include "ionicModelIO.H"
#include "electroVerificationModel.H"

void Foam::ionicFieldExport::allocate
(
    const ionicModel& ionic,
    const fvMesh& mesh,
    const IOobject::writeOption w,
    PtrList<volScalarField>& fields
)
{
    const wordList exportedNames = ionic.exportedFieldNames();

    fields.setSize(exportedNames.size());
    forAll(exportedNames, i)
    {
        fields.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    ionicModelIO::exportFieldName(exportedNames[i]),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    w
                ),
                mesh,
                dimless,
                "zeroGradient"
            )
        );

        if (fields[i].name() != exportedNames[i])
        {
            Info<< "Export " << exportedNames[i] << " written as "
                << fields[i].name() << nl;
        }
    }
}


void Foam::ionicFieldExport::allocateVerification
(
    electroVerificationModel* verifier,
    ionicModel& ionic,
    volScalarField& Vm,
    const wordList& preNames,
    PtrList<volScalarField>& preFields,
    const wordList& postNames,
    PtrList<volScalarField>& postFields
)
{
    if (!verifier)
    {
        return;
    }

    electroVerificationModel::allocateFields
    (
        preNames,
        Vm.mesh(),
        "preProcess_",
        preFields
    );

    electroVerificationModel::allocateFields
    (
        postNames,
        Vm.mesh(),
        "postProcess_",
        postFields
    );

    verifier->preProcess(ionic, Vm, preFields);
}

// ************************************************************************* //
