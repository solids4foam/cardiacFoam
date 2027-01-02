# checkMeshGeometry

Checks whether a mesh is in SI metres. Detection is read-only by default;
rescaling requires an explicit option.

The utility detects the unit by inspecting the maximum bounding-box dimension
of `constant/polyMesh`:

| Max dimension range | Detected unit | Automatic scale factor |
|---|---|---|
| \< 20 | m (already correct) | none |
| 20 – 999 | mm | 1e-3 |
| 1 000 – 999 999 | µm | 1e-6 |
| ≥ 1 000 000 | m (no automatic scaling) | none |

When rescaling is requested, the utility writes the scaled points of the
selected region to the start time directory (`<startTime>/polyMesh/points`, or
`<startTime>/<region>/polyMesh/points`) and prints the original and scaled
bounding boxes. The points in `constant/` are not changed.

## Usage

```bash
checkMeshGeometry
checkMeshGeometry -rescale
checkMeshGeometry -scale 0.001
checkMeshGeometry -region <name>
```

## Options

- `-rescale` — apply the automatically detected factor and write the scaled
  points.
- `-scale <factor>` — apply an explicit factor and write the scaled points;
  this overrides automatic detection.
- `-region <name>` — operate on the named mesh region (default: `region0`).

## Notes

- Runs in serial only (`noParallel`).
- Without `-rescale` or `-scale`, the utility only reports its detection and
  does not modify the mesh.
- No other mesh files (boundary, faces, owner, neighbour) are modified; only
  `points` is written, via `polyMesh::movePoints` + `write()`.
- Run this utility before any solver that requires SI-unit coordinates.
