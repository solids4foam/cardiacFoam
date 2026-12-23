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

#include "cellVolumeWeightElectroSolidMapping.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

namespace electroSolidMappings
{

defineTypeNameAndDebug(cellVolumeWeightElectroSolidMapping, 0);
addToRunTimeSelectionTable
(
    electroSolidMapping, cellVolumeWeightElectroSolidMapping, dictionary
);


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

autoPtr<polyMesh> cellVolumeWeightElectroSolidMapping::referenceMesh
(
    const fvMesh& mesh
)
{
    if (!movedOnDisk(mesh))
    {
        return nullptr;
    }

    auto meshPtr = autoPtr<polyMesh>::New
    (
        IOobject
        (
            mesh.name() + "Reference",
            mesh.facesInstance(),
            mesh.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        referencePoints(mesh),
        faceList(mesh.faces()),
        labelList(mesh.faceOwner()),
        labelList(mesh.faceNeighbour())
    );

    const polyBoundaryMesh& patches = mesh.boundaryMesh();
    polyPatchList newPatches(patches.size());
    forAll(patches, patchI)
    {
        newPatches.set(patchI, patches[patchI].clone(meshPtr->boundaryMesh()));
    }
    meshPtr->addPatches(newPatches);

    return meshPtr;
}


void cellVolumeWeightElectroSolidMapping::checkOverlap() const
{
    const auto nWithout = [](const labelListList& addressing)
    {
        label n = 0;
        for (const labelList& cells : addressing)
        {
            if (cells.empty())
            {
                ++n;
            }
        }
        return returnReduce(n, sumOp<label>());
    };

    const label nElectro = nWithout(map_.srcToTgtCellAddr());
    const label nSolid = nWithout(map_.tgtToSrcCellAddr());
    const label nSolidCells =
        returnReduce(solidMesh().nCells(), sumOp<label>());

    Info<< "    Electro cells outside the solid (stretch 1): " << nElectro
        << " of " << returnReduce(electroMesh().nCells(), sumOp<label>()) << nl
        << "    Solid cells outside the electro mesh (no active tension): "
        << nSolid << " of " << nSolidCells << nl << endl;

    if (nSolid == nSolidCells)
    {
        FatalErrorInFunction
            << "The meshes of regions " << electroMesh().name() << " and "
            << solidMesh().name() << " do not overlap." << nl
            << "Bounds of " << electroMesh().name() << ": "
            << electroMesh().bounds() << nl
            << "Bounds of " << solidMesh().name() << ": "
            << solidMesh().bounds()
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

cellVolumeWeightElectroSolidMapping::cellVolumeWeightElectroSolidMapping
(
    const dictionary& dict,
    const fvMesh& electroMesh,
    const fvMesh& solidMesh
)
:
    electroSolidMapping(dict, electroMesh, solidMesh),
    electroReference_(referenceMesh(electroMesh)),
    solidReference_(referenceMesh(solidMesh)),
    map_
    (
        electroReference_
      ? *electroReference_
      : static_cast<const polyMesh&>(electroMesh),
        solidReference_
      ? *solidReference_
      : static_cast<const polyMesh&>(solidMesh),
        meshToMesh::interpolationMethod::imCellVolumeWeight,
        meshToMesh::procMapMethod::pmAABB,
        false
    )
{
    checkOverlap();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void cellVolumeWeightElectroSolidMapping::electroToSolid
(
    const scalarField& electroField,
    scalarField& solidField
) const
{
    checkFieldSizes(electroField, solidField);
    solidField = 0.0;
    map_.mapSrcToTgt(electroField, plusEqOp<scalar>(), solidField);
}


void cellVolumeWeightElectroSolidMapping::solidToElectro
(
    const scalarField& solidField,
    scalarField& electroField
) const
{
    checkFieldSizes(electroField, solidField);
    electroField = 1.0;
    map_.mapTgtToSrc(solidField, plusEqOp<scalar>(), electroField);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace electroSolidMappings

} // End namespace Foam

// ************************************************************************* //
