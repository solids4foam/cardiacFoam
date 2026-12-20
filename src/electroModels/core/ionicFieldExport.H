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
    Foam::ionicFieldExport

Description
    The fields a domain writes for its ionic model: one per exported
    variable, and the pre- and post-processing fields of a verification
    model.

SourceFiles
    ionicFieldExport.C
\*---------------------------------------------------------------------------*/

#ifndef ionicFieldExport_H
#define ionicFieldExport_H

#include "volFields.H"
#include "PtrList.H"

namespace Foam
{

class ionicModel;
class electroVerificationModel;

namespace ionicFieldExport
{

//- One field of mesh per variable that ionic exports, named for writing,
//  with write option w
void allocate
(
    const ionicModel& ionic,
    const fvMesh& mesh,
    const IOobject::writeOption w,
    PtrList<volScalarField>& fields
);

//- With a verifier: its pre- and post-processing fields on the mesh of Vm,
//  then its pre-processing at Vm
void allocateVerification
(
    electroVerificationModel* verifier,
    ionicModel& ionic,
    volScalarField& Vm,
    const wordList& preNames,
    PtrList<volScalarField>& preFields,
    const wordList& postNames,
    PtrList<volScalarField>& postFields
);

} // End namespace ionicFieldExport
} // End namespace Foam

#endif

// ************************************************************************* //
