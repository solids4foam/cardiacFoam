# NiedererEtAl2011verification/eikonal

The Niederer et al. (2011) slab solved with the eikonal model: the geometry,
stimulus block, probe points and probe lines of the
[monodomain tutorial](../monodomain/README.md), with `myocardiumModel eikonal` in place
of `myocardiumModel monodomain`. One steady solve gives the activation time.

## What it does

A 20 x 3 x 7 mm slab with the benchmark's corner block as the seed. The solve
writes `activationTime` and its gradient `gradPsi` at time 1, and
`activationTime` at the nine `system/Niedererpoints` probes and along the
`system/Niedererlines` diagonal.

- **Exercises:** the eikonal solver on a cell-wise tissue tensor with fibres
  along x or rotating across the slab, and the three wall treatments of the
  solver.
- **Use it for:** comparing the eikonal activation times with the monodomain and
  bidomain tutorials on one geometry, and for the effect of the wall treatment
  on a slab whose fibres are oblique to the walls.

## Regression

Tier: `full`.

`regression/regressionTest.sh` runs `./Allrun parallel -dx 5e-4 -fibres rotated
-wall sealedWall` (40 x 6 x 14 cells, 6 subdomains) and compares seven
`activationTime` values at time 1 against `regression/eikonal.reference`
(tolerance 1e-7 s): the probes at three slab corners and the centre, and the
line points at 2 mm, 10 mm and the far corner. The run must also converge: the
outer iteration reaching its cap fails the test. The serial and parallel runs
agree to 3e-11 s. The regression takes about a minute.

```bash
./regression/regressionTest.sh
```

## Folder structure

```text
tutorials/benchmarks/NiedererEtAl2011verification/eikonal/
├── 0/
│   └── activationTime
├── constant/
│   ├── electroProperties
│   ├── myocardiumProperties
│   └── physicsProperties
├── system/
│   ├── blockMeshDict
│   ├── controlDict
│   ├── decomposeParDict
│   ├── fvSchemes
│   ├── fvSolution
│   ├── setExprFieldsDict.aligned
│   ├── setExprFieldsDict.rotated
│   ├── Niedererlines
│   └── Niedererpoints
├── regression/
│   ├── regressionTest.sh
│   ├── eikonal.reference
│   └── tier
├── Allrun
├── Allclean
└── README.md
```

## Usage

```bash
./Allrun [parallel] [options]
./Allclean
```

Every option writes a file in `local/`, which the dictionaries include; with no
options the case runs the dictionary defaults. `Allclean` removes `local/`, the
mesh and the tissue tensor template. `Allrun` stops with `run ./Allclean first`
if a mesh log exists.

| option | effect | default |
|---|---|---|
| `parallel` | `decomposePar` (6 subdomains, scotch), parallel `cardiacFoam`, `reconstructPar` | serial |
| `-dx x` | isotropic cell size in metres; `0.02/x`, `0.003/x` and `0.007/x` must be integers (`5e-4`: 40 x 6 x 14, `1e-4`: 200 x 30 x 70 cells) | `2e-4` (100 x 15 x 35 cells) |
| `-fibres aligned\|rotated` | fibres along x, or turning from -60 to +60 degrees across the 3 mm y extent | `aligned` |
| `-wall default\|sealedFlux\|sealedWall` | wall treatment, see below | `sealedWall` |
| `-c0 x` | speed coefficient `c0` | `66` |
| `-tolerance x` | outer fixed-point residual tolerance | `1e-8` |
| `-relaxation x` | equation relaxation of `activationTime` | `0.5` |
| `-iterations n` | outer iteration cap | `8000` |

After the run, `postProcess -func Niedererpoints -latestTime` and
`-func Niedererlines -latestTime` write
`postProcessing/Niedererpoints/0/activationTime` and
`postProcessing/Niedererlines/0/activationTime`.

## Tissue tensor

The tensor is a cell-wise field. `Allrun` writes a template `0/Conductivity`
with zero-gradient walls, and `setExprFields -dict
system/setExprFieldsDict.<fibres>` fills it:

- `aligned`: `diag(0.1334177215, 0.01760617761, 0.01760617761)`, the monodomain
  tensor.
- `rotated`: `G = ST I + (SL - ST) f f^T` with `f = (cos theta, 0, sin theta)`
  and `theta` turning linearly from -60 to +60 degrees across the 3 mm y extent
  of the cell centres, `SL` and `ST` the longitudinal and transverse
  conductivities of the monodomain tensor.

## Wall treatments (`-wall`)

| `-wall` | `sealedHeartBoundary` | gradient of `activationTime` |
|---|---|---|
| `default` | `false` | `leastSquares` |
| `sealedFlux` | `true` | `leastSquares` |
| `sealedWall` (default) | `true` | `sealedWallLeastSquares` |

With `-fibres aligned` the walls are normal to the tensor axes, so the three
treatments give the same field; with `-fibres rotated` they differ by up to 8%
of the maximum activation time at 0.5 mm.

## Agreement with the archived study

The 0.5 mm runs reproduce the activation-time fields of the five arms of the P1
eikonal slab wall-treatment study (aligned fibres with `default` and
`sealedFlux`, rotated fibres with `default`, `sealedFlux` and `sealedWall`;
`c0 66`, `relaxation 0.5`, tolerance 1e-8) cell by cell to 7e-10 of the maximum
activation time, the level of the outer-iteration tolerance. The study's cases
are `-dx 5e-4`, `2e-4` and `1e-4`; the 0.2 and 0.1 mm levels were not rerun.
One case:

```bash
./Allrun parallel -wall sealedWall -fibres rotated -dx 5e-4
```

## Notes on dictionary entries

`constant/electroProperties` selects `electroModel electrophysiology`
(`torsoCoupling none;`, `conductionSystem no;`, `ecg no;`) and
`constant/myocardiumProperties` starts with `myocardiumModel eikonal;`; the
eikonal model integrates no cell model, so there is no
`constant/ionicProperties`. `constant/myocardiumProperties` sets
`eikonalAdvectionDiffusionApproach true`, the bounded advection-diffusion
form, `conductivitySource field` and the stimulus block of the monodomain
tutorial as the seed. `c0` and `sealedHeartBoundary` can be overridden by
`local/c0` and `local/sealed`, included directly after their defaults.

`system/controlDict` runs one step (`deltaT 1`, `endTime 1`) with
`writePrecision 15` and the `nativeGradient` function object that writes
`gradPsi`. `system/fvSchemes` takes the gradient of `activationTime` from
`sealedWallLeastSquares`, overridden by `local/wallGradient`.
`system/fvSolution` solves `activationTime` with PCG/DIC and the asymmetric
solve with PBiCGStab/DILU, both to `1e-11`; `local/outer`, `local/tolerance` and
`local/relaxation` set the outer iteration cap, its tolerance and the
relaxation. `system/blockMeshDict` reads the cell counts `_nx`, `_ny`, `_nz` from
`local/mesh`.
