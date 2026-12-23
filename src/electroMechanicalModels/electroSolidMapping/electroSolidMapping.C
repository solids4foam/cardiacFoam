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

#include "electroSolidMapping.H"
#include "pointIOField.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(electroSolidMapping, 0);
    defineRunTimeSelectionTable(electroSolidMapping, dictionary);
}


// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

bool Foam::electroSolidMapping::movedOnDisk(const fvMesh& mesh)
{
    return mesh.pointsInstance() != mesh.facesInstance();
}


void Foam::electroSolidMapping::checkFieldSizes
(
    const scalarField& electroField,
    const scalarField& solidField
) const
{
    if
    (
        electroField.size() != electroMesh_.nCells()
     || solidField.size() != solidMesh_.nCells()
    )
    {
        FatalErrorInFunction
            << "Expected one value per cell. The electro field has "
            << electroField.size() << " values for " << electroMesh_.nCells()
            << " cells, the solid field " << solidField.size()
            << " values for " << solidMesh_.nCells() << " cells."
            << abort(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::electroSolidMapping::electroSolidMapping
(
    const dictionary&,
    const fvMesh& electroMesh,
    const fvMesh& solidMesh
)
:
    electroMesh_(electroMesh),
    solidMesh_(solidMesh)
{}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::electroSolidMapping>
Foam::electroSolidMapping::New
(
    const dictionary& dict,
    const fvMesh& electroMesh,
    const fvMesh& solidMesh
)
{
    const word mappingType
    (
        dict.lookupOrDefault<word>("electroSolidMapping", "directMap")
    );

    Info<< "Selecting electroSolidMapping " << mappingType << endl;

    auto* ctorPtr = dictionaryConstructorTable(mappingType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "electroSolidMapping",
            mappingType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return autoPtr<electroSolidMapping>
    (
        ctorPtr(dict, electroMesh, solidMesh)
    );
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::pointField Foam::electroSolidMapping::referencePoints
(
    const fvMesh& mesh
)
{
    if (!movedOnDisk(mesh))
    {
        return mesh.points();
    }

    return pointIOField
    (
        IOobject
        (
            "points",
            mesh.facesInstance(),
            polyMesh::meshSubDir,
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
}


// ************************************************************************* //
