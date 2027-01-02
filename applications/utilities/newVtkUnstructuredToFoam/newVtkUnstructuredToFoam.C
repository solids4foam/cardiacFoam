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

Application
    newVtkUnstructuredToFoam

Group
    grpMeshConversionUtilities

Description
    Convert a legacy ascii VTK unstructured grid to an OpenFOAM mesh and fields,
    including tensor fields.

Usage
    newVtkUnstructuredToFoam <XXX.vtk>

Note
    The VTK file holds no boundary information.
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "fvMesh.H"
#include "IFstream.H"
#include "vtkUnstructuredReader.H"

#include "columnFvMesh.H"
#include "scalarIOField.H"
#include "vectorIOField.H"
#include "volFields.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
void constructVolFields(fvMesh& mesh, const vtkUnstructuredReader& reader)
{
    const auto fields(reader.cellData().csorted<IOField<Type>>());
    for (const auto& field : fields)
    {
        Info<< "Constructing volField " << field.name() << endl;

        auto tfld = GeometricField<Type, fvPatchField, volMesh>::New
        (
            field.name(),
            mesh,
            dimless
        );
        auto& fld = tfld.ref();
        fld.instance() = mesh.time().timeName();
        fld.writeOpt() = IOobject::AUTO_WRITE;

        fld.internalFieldRef().field() =
            UIndirectList<Type>(field, reader.cellMap());

        const auto& map = reader.faceMap();
        if (map.size())
        {
            for (auto& pfld : fld.boundaryFieldRef())
            {
                const auto& pp = pfld.patch();

                forAll(pfld, i)
                {
                    const label bFacei = pp.patch().offset()+i;
                    pfld[i] = field[map[bFacei]];
                }
            }
        }

        regIOobject::store(std::move(tfld));
    }
}


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Convert a legacy ASCII VTK unstructured grid to an OpenFOAM mesh and "
        "write its float CELL_DATA arrays as dimensionless fields."
    );

    argList::noParallel();
    argList::addArgument("vtk-file", "The input legacy ascii vtk file");

    #include "setRootCase.H"
    #include "createTime.H"

    IFstream mshStream(args.get<fileName>(1));

    vtkUnstructuredReader reader(runTime, mshStream);

    polyMesh mesh
    (
        IOobject
        (
            polyMesh::defaultRegion,
            runTime.constant(),
            runTime
        ),
        std::move(reader.points()),
        reader.cells(),
        faceListList(),
        wordList(),
        wordList(),
        "defaultFaces",
        polyPatch::typeName,
        wordList()
    );

    IOstream::defaultPrecision(10);

    Info<< "Writing mesh ..." << endl;

    mesh.removeFiles();
    mesh.write();


    {
        Info<< "Re-reading mesh ..." << endl;
        #include "createMesh.H"

        constructVolFields<scalar>(mesh, reader);
        constructVolFields<vector>(mesh, reader);
        constructVolFields<sphericalTensor>(mesh, reader);
        constructVolFields<symmTensor>(mesh, reader);
        constructVolFields<tensor>(mesh, reader);

        mesh.thisDb().write();
    }


    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
