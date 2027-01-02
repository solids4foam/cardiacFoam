# newVtkUnstructuredToFoam

Extended VTK unstructured grid importer that reads scalar, vector, and tensor
CELL_DATA fields in addition to the mesh topology. Produces `constant/polyMesh`
and the imported fields in the current time directory (`0/` by default).

## Usage

```bash
newVtkUnstructuredToFoam myMesh.vtk -case ./myCase
```

## After import

Imported coordinates are at source units, and every float or double CELL_DATA
field is written dimensionless — VTK carries no unit information. Integer
arrays are not written. Scaling the mesh to
SI metres and fixing field dimensions are always required next; see
[utilities: Importing an external mesh](../README.md#importing-an-external-mesh)
for the full sequence and which tool owns each step.

## Known limitations

- Import supports the documented VTK subset only; unsupported CELL_DATA
  types are skipped.
- No coordinate scaling: import is at source units.
- The point ordering of prisms differs between some exporters (for example
  from CGNS), and the face orientation of triangle strips is not verified.

## Reader

`vtkUnstructuredReader` reads one `POINTS` and one `CELLS` entry. `CELLS` is
split into cells, faces and lines; `CELL_DATA` and `POINT_DATA` are stored in
object registries in VTK order (`faceMap()` gives the VTK entry of a face).
