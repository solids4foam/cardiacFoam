# leadFieldECG/sphericalShell

## What it does

Runs the lead-field ECG against an exact torso potential on a curved heart: a
heart shell `0.5 < |x| < 1` between the bath ball `bloodPool` (`|x| < 0.5`)
and the outer bath `1 < |x| < 1.5`, on a cubed sphere (`-mesh hex`, default)
or gmsh tetrahedra (`-mesh tet`). Current generated in the heart crosses both
spheres into the torso, the heart conductivities are rotated full tensors
whose fibre angle varies with the radius, and the bath conductivity varies in
space. The parent case [leadFieldECG](../README.md) has the lead-field method
and its slab and layered references.

- **Exercises:** the lead-field reciprocity and the transmission solution
  across curved heart-torso interfaces, with rotated heart tensors, a
  spatially varying torso conductivity and a pure-Neumann conductor with a
  pin; the manufactured sources are added to both the lead-field channel and
  the direct solve (`manufacturedShellLeadFieldECGVerifier`). No other
  regression checks the lead field on curved heart-torso interfaces against an
  exact solution.
- **Use it for:** verifying a change to the lead-field conductor, its
  interface conductivities or its source assembly on curved and skewed
  interfaces; starting the curved convergence study in `setup/studies/`.

## Regression

Tier: `regression` (`Alltest-regression`).

`regression/regressionTest.sh` runs the case defaults (hex cubed sphere,
`N = 12`, one time step of `0.001`) serially and compares
`postProcessing/manufacturedLeadFieldECGSummary_ECG.dat` with
`regression/sphericalShell.reference` (12 rows):

- the reciprocity gaps `leadField-direct_relative` and
  `leadFieldStatic-directStatic` (Linf), checked against zero within `1e-8`;
- the lead field on the exact `Vm` against the exact potential at the
  electrode-cell centroids (Linf): the largest over the electrodes, three
  body-surface electrodes (`surface2`, `surface4`, `surface5`) and the
  bath-ball probe `pool`;
- the direct static potential against the exact one over all cells (L2,
  Linf), over the band of cells next to the spheres (L2) and over the cells of
  the outer surface (L2, Linf).

The non-zero values are frozen from an earlier run, with an absolute
tolerance of `1e-7`. Marker: `regression/needs-solids4foam` (exit 77 under
`CARDIAC_REGRESSION_BUILD_MODE=lightweight` or without a solids4foam tree).
The `leadField` and `leadFieldDirect` solves also need cardiacFoam built with
PETSc. Run it alone with:

```bash
./regression/regressionTest.sh
```

## Problem

The exact fields are the transmission solution of
[`shell_mms.py`](https://github.com/svcHeidi/cardiac-mms/blob/v1/shell_mms.py)
(`ecgVerification/manufacturedShellLeadFieldECGReference.H`):

```text
heart:   div((Gi + Ge) grad phi) = -div(Gi grad Vm) + S_H
torso:   div(sigmaB grad phi)    = S_B
spheres: phi and n.(Gi grad Vm + (Gi + Ge) grad phi) = n.sigmaB grad phi
         continuous, n.Gi grad Vm = 0
outer:   n.sigmaB grad phi = g, the exact current on |x| = 1.5
```

This is the lead-field conductor: the passive bulk conductor `Gi + Ge` in the
heart, the same for a monodomain and a bidomain myocardium, with the source
`Vm` sealed at the walls.

`S_H`, `S_B` and `g` are the solution's own sources. The lead field `z_e` of
electrode `e` solves the transpose of the discrete forward operator, so the
electrode potential is `z_e` applied to the whole right-hand side:

```text
phi_e = sum_cells z_e V (b(Vm) + s) + c_e
s     = S in every cell, minus g |S_f|/V in the owner cell of each outer face
```

with the volume mean of `s` removed (the outer boundary carries no data in
the conductor, so the problem is pure Neumann with a pin). The verifier adds
`s` to the direct forward solve and `sum z_e V s` to the lead-field channel,
for the exact `Vm` at the heart cell centres, and compares both with the
exact potential at the electrodes (rows `leadFieldStatic-*`,
`directStatic-*`). The pinned constant is that of the conductor's
`phiERefPoint`.

The verifier stops when a cell centre lies in another zone of the solution
than the conductor's myocardium/torso split, when Gi, Ge or the torso
conductivity differ from the solution's at the cell centres, or when an
electrode lies in the myocardium.

## Stack

- myocardium: `myocardiumModel bidomain` on the cellZone `myocardium`,
  `sealedHeartBoundary true`, `conductivitySource field`, one time step of
  `BuenoOrovio` (the static rows do not use the computed `Vm`);
- conductivities: `0/ConductivityIntracellular`,
  `0/ConductivityExtracellular` and `0/bodyAndOrgansConductivity` written by
  `setManufacturedFields` from the solution at the cell centres;
- ECG domain: `torsoECG` with `torsoCoupling leadField`, torso cellZones
  `bloodPool` and `bath`,
  `distanceWeightedHarmonic`, pinned in the outer bath; body-surface
  electrodes `surface1` to `surface8`, spread over the outer sphere at
  `|x| = 1.47`, 0.03 below it and inside its faceted surface at every
  level of the studies, and the
  interior probes `outerNear`, `outerSide`, `outerFar` (outer bath) and
  `pool` (bath ball);
- verifier: `manufacturedShellLeadFieldECGVerifier`;
- schemes: `sealedWallLeastSquares` for `Vm` and `phiE`, `leastSquares`
  elsewhere, `Gauss linear corrected`.

## Mesh

- `-mesh hex` (`system/blockMeshDict`): cubed sphere, an inner cube and three
  six-block layers with the faces at `r = 0.5`, `1` and `1.5` projected onto
  the spheres; `N`, a multiple of 4, gives `N` radial heart cells per unit
  length. The cells next to the spheres are nearly orthogonal to them.
- `-mesh tet` (`shell.geo.template`): gmsh Delaunay tetrahedra of size
  `1/N`, interfaces on the spheres; the cells next to the spheres are skewed.

## Run

```bash
./Allrun [parallel] [-mesh hex|tet] [-N n] [-seed n] [-solution transmission|bathShell] [-interface distanceWeightedHarmonic|conormalHarmonic]
```

| option | sets | default |
|---|---|---|
| `parallel` | `decomposePar` (6 subdomains, scotch), `buildLeadFields` and `cardiacFoam` in parallel | serial |
| `-mesh hex\|tet` | cubed sphere or gmsh tetrahedra | `hex` |
| `-N n` | cells per unit length | 12 |
| `-seed n` | gmsh seed of `-mesh tet` | 1 |
| `-solution transmission\|bathShell` | exact solution of the verifier: the transmission solution of `shell_mms.py`, or the bath shell of `bath_shell_bidomain_mms.py` with the outer sphere insulated, whose `Vm` has a non-zero intracellular wall current (it tests the wall-current term of the lead-field source; the two-way solve of the same fields is [`bathBidomain/sphericalShell`](../../bathBidomain/sphericalShell/README.md)) | transmission |
| `-interface distanceWeightedHarmonic\|conormalHarmonic` | `interfaceConductivityInterpolation` of the conductor; `conormalHarmonic` uses the jump-aware interface gradient in the cross term of the heart-torso faces, as [`bathBidomain/sphericalShell`](../../bathBidomain/sphericalShell/README.md) does by default | distanceWeightedHarmonic |

Dictionaries: `constant/electroProperties` selects `electroModel
electrophysiology`, `torsoCoupling leadField` and `ecg yes`;
`constant/myocardiumProperties` holds the myocardium (`myocardiumModel
bidomain`), `constant/ionicProperties` its cell model,
`constant/torsoProperties` the conductor and `constant/ecgProperties` the ECG
domain with its electrodes and verifier. `-solution` is written to
`local/verification`, included by the verifier in `ecgProperties`, and
`-interface` to `local/torso`, included by `torsoProperties`.

The verifier writes `postProcessing/manufacturedLeadFieldECG_ECG.dat` and
`postProcessing/manufacturedLeadFieldECGSummary_ECG.dat`.

## Studies

`setup/studies/` holds one study per question. Each study is run in copies of
the case, with the commands in its README. `setup/studies/summarize.py` prints
its tables.

| study | question |
|---|---|
| [curvedConvergence](setup/studies/curvedConvergence/README.md) | order of the lead field and of the direct solve against the exact transmission potential at the electrodes and over the field, on the cubed sphere and on tetrahedra |
