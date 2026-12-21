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

#include "conformingRegions.H"
#include "primitiveMeshTools.H"
#include "pointIOField.H"

namespace Foam
{

namespace
{

//- Cell centres and thicknesses (volume over largest face area) of the
//  undeformed mesh. A solid model that moves its mesh writes the deformed
//  points to the time directories, so on a restart the points are read from
//  the instance of the faces, which the motion does not change.
void referenceCellGeometry
(
    const fvMesh& mesh,
    vectorField& centres,
    scalarField& thickness
)
{
    pointField points(mesh.points());

    if (mesh.pointsInstance() != mesh.facesInstance())
    {
        points = pointIOField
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

    vectorField faceCentres(mesh.nFaces());
    vectorField faceAreas(mesh.nFaces());
    primitiveMeshTools::makeFaceCentresAndAreas
    (
        mesh, points, faceCentres, faceAreas
    );

    centres.setSize(mesh.nCells());
    thickness.setSize(mesh.nCells());
    primitiveMeshTools::makeCellCentresAndVols
    (
        mesh, faceCentres, faceAreas, centres, thickness
    );

    const cellList& cells = mesh.cells();
    forAll(cells, cellI)
    {
        scalar maxArea = VSMALL;
        for (const label faceI : cells[cellI])
        {
            maxArea = max(maxArea, mag(faceAreas[faceI]));
        }
        thickness[cellI] = mag(thickness[cellI])/maxArea;
    }
}


} // End anonymous namespace


void conformingRegions::check(const fvMesh& electroMesh, const fvMesh& solidMesh)
{
    if
    (
        returnReduce
        (
            electroMesh.nCells() != solidMesh.nCells(),
            orOp<bool>()
        )
    )
    {
        FatalErrorInFunction
            << "electroSolidMapping directMap requires conforming meshes "
            << "(same cell count). Solid has "
            << returnReduce(solidMesh.nCells(), sumOp<label>())
            << " cells, electro has "
            << returnReduce(electroMesh.nCells(), sumOp<label>())
            << " cells"
            << (
                   Pstream::parRun()
                 ? "; in parallel the counts must match on every processor."
                 : "."
               )
            << abort(FatalError);
    }

    vectorField electroCentres;
    vectorField solidCentres;
    scalarField electroThickness;
    scalarField solidThickness;
    referenceCellGeometry(electroMesh, electroCentres, electroThickness);
    referenceCellGeometry(solidMesh, solidCentres, solidThickness);

    // Allow for points written with different precisions: the centres of two
    // neighbouring cells are further apart than this
    const scalar tolerance = 0.1;

    label nMismatched = 0;
    scalar maxDistance = 0;
    forAll(electroCentres, cellI)
    {
        const scalar distance =
            mag(electroCentres[cellI] - solidCentres[cellI]);
        if
        (
            distance
          > tolerance*min(electroThickness[cellI], solidThickness[cellI])
        )
        {
            ++nMismatched;
            maxDistance = max(maxDistance, distance);
        }
    }
    reduce(nMismatched, sumOp<label>());
    reduce(maxDistance, maxOp<scalar>());

    if (nMismatched)
    {
        FatalErrorInFunction
            << "electroSolidMapping directMap requires the same mesh, with "
            << "the same cell order, in both regions: it passes the active "
            << "tension and the fibre stretch by cell index. The cell centres "
            << "of regions " << electroMesh.name() << " and "
            << solidMesh.name() << " differ in " << nMismatched << " of "
            << returnReduce(electroMesh.nCells(), sumOp<label>())
            << " cells, by up to " << maxDistance << " m." << nl
            << "Copy one mesh to both regions, renumber it before copying, "
            << "and decompose both regions in the same way."
            << abort(FatalError);
    }
}

} // End namespace Foam

// ************************************************************************* //
