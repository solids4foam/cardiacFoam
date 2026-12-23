# Square heart

## What it does

A whole heart reduced to a 2D slice of hex cells: four closed chambers, atria
over ventricles, insulated from each other and joined only by a conduction
network. It exercises what a full heart needs, at a cost of seconds: two
tissues in one mesh, the insulating boundary between them, and an atrial wave
that reaches the ventricles through the AV delay.

| Case | Tissue | Network |
|---|---|---|
| [`eikonal`](eikonal/README.md) | eikonal | eikonal, started at the atrial time by a second pass |
| [`monodomain`](monodomain/README.md) | monodomain | eikonal, started by the atrial wave |

## Regression

Each case has its own; see its README.

## Geometry

`mesh/prepareMesh`, called by each `Allrun`, builds the mesh in the case:
47,104 cells of 0.25 mm, one cell thick, with `empty` front and back.

| Part | x (mm) | y (mm) | Cavities, x by y (mm) |
|---|---|---|---|
| `ventricles` (cellZone) | 0-80 | 0-60 | RV 4-32 by 10-56, LV 42-70 by 10-56 |
| `atria` (cellZone) | 0-80 | 60-90 | RA 3-35 by 63-87, LA 39-77 by 63-87 |

The chambers are closed by muscle, without valves or vessels.

### Insulating wall

Atria and ventricles touch along y = 60 mm. `topoSet` collects the faces
between the two zones, `createBaffles` turns them into the patches
`av_wall_atrial` and `av_wall_ventricle`, and `mergeOrSplitBaffles -split`
separates their points, so the zones share no face. With
`sealedHeartBoundary true` no current crosses either side. The fibres next to
the wall lie at 30 degrees to it, so that the sealed condition is not the
trivial one of a fibre along or across the wall. `prepareMesh` stops unless
`checkMesh` finds two regions.

The mesh tools rewrite the fields they find in `0/`, so the initial fields are
in `0.orig/` and `prepareMesh` copies them after the wall is made.

### Fibres

`mesh/setFibreAngleDict` writes `0/fibreAngle`, the angle to the x axis: along
each wall, except the 30 degree strips from y = 56 to 63 mm.

### Conduction network

`mesh/purkinjeEdges` holds the 17 nodes and 16 edges, included by each case's
`constant/purkinjeGraph`:

- node 0, in the atrial septum, is the AV entry;
- edge 0-1 crosses the insulating wall. Its conductance of 5.78e-4 slows it to
  0.08 m/s, an AV delay of 100 ms over 8 mm;
- from node 2 one branch follows each ventricular cavity, down the septum and up
  the free wall, with four junctions each.

## Limits

A 2D slice has no torso and no base-to-apex anatomy: read the ECG for the order
and the timing of its waves, not for their amplitudes.
