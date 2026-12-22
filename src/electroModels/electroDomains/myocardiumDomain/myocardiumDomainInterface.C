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

#include "myocardiumDomainInterface.H"
#include "electroDictionaries.H"

namespace Foam
{
    defineTypeNameAndDebug(myocardiumDomainInterface, 0);
    defineRunTimeSelectionTable(myocardiumDomainInterface, dictionary);
}


Foam::autoPtr<Foam::myocardiumDomainInterface>
Foam::myocardiumDomainInterface::New
(
    const fvMesh& mesh,
    const electroDictionaries& dicts,
    const scalar initialDeltaT
)
{
    const word& model = dicts.myocardiumModel();
    auto* ctorPtr = dictionaryConstructorTable(model);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dicts.myocardium(),
            "myocardiumModel",
            model,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(mesh, dicts, initialDeltaT);
}


void Foam::myocardiumDomainInterface::bindCellReaction
(
    activeTensionModel&,
    const dictionary& options,
    const scalarField&,
    scalarField&,
    bool
)
{
    FatalIOErrorInFunction(options)
        << "This domain cannot assemble a cell reaction."
        << exit(FatalIOError);
}


// ************************************************************************* //
