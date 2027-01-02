# setFieldDimensions

Assigns correct SI dimensions to field files that were produced by
`newVtkUnstructuredToFoam`, which writes every float or double CELL_DATA
field as dimensionless `[0 0 0 0 0 0 0]`; the VTK format carries no unit
information.

The utility changes **only the `dimensions` entry**. The file is read and
written back whole, but `internalField` and `boundaryField` are not parsed or
altered.

## Built-in catalogue

| Field                    | Applied dimensions    | Physical meaning      |
|--------------------------|-----------------------|-----------------------|
| `conductivity`, `Conductivity`, `ConductivityIntracellular`, `ConductivityExtracellular` | `[-1 -3 3 0 0 2 0]` | Conductivity tensors S/m |
| `bodyAndOrgansConductivity` | `[-1 -3 3 0 0 2 0]` | Torso conductivity S/m |

Fields that are **not** in the catalogue (`fiber`, `sheet`, `uvc_transmural`,
`tags`) are genuinely dimensionless and are left unchanged.

## Usage

```bash
# Fix all catalogue fields in 0/ (typical post-VTK-import step)
setFieldDimensions -case ./myCase

# Fix a specific field
setFieldDimensions -field conductivity -case ./myCase

# Fix a custom field with explicit dimensions
setFieldDimensions -field myField -dim "[-1 -3 3 0 0 2 0]" -case ./myCase

# Process a different time directory
setFieldDimensions -time 0.1 -case ./myCase

# Preview without writing
setFieldDimensions -dryRun -case ./myCase
```

This is one step of the mesh-import sequence in
[utilities: Importing an external mesh](../README.md#importing-an-external-mesh).
