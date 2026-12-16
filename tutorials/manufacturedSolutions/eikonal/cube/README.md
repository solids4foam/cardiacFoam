# eikonal/cube

## What it does

Eikonal-diffusion manufactured solution on the unit cube, on Cartesian
hexahedra (`-mesh hex`, default) or gmsh Delaunay tetrahedra (`-mesh tet`),
with the exact activation time imposed on every face and on the cells whose
centre has the smallest x, y or z (on hexahedra the first cell layer). The
case writes the activation-time errors against the exact solution and, in 3D,
the eikonal-driven ECG errors against its reference integral.

- **Exercises:** the interior discretisation of the eikonal myocardium (the
  metric term, the corrected Laplacian, the cell-gradient reconstruction, the
  outer fixed point) and `eikonalECG` with its template. It does not check a
  wall treatment, the zero-gradient outer boundary of ordinary runs or the
  placement of internal seeds; sealed curved walls are checked by
  [sphericalShell](../sphericalShell/README.md). Only this case's regression
  checks `eikonalECG` against an exact reference.
- **Use it for:** verifying a change to the eikonal operators, the outer
  iteration or `eikonalECG`; starting a convergence study (`setup/studies/`);
  checking a new mesh type against an exact solution (`-mesh tet` shows how a
  gmsh mesh enters the case).

## Regression

Tier: `regression` (`Alltest-regression`).

`regression/regressionTest.sh` runs `./Allrun parallel` with the case
defaults only (3D hexahedra, rotated conductivity, `N = 20`, advection-diffusion
formulation, `leastSquares`, outer tolerance `1e-8`, E1-E5, single-event
template, six ranks with scotch); none of the other `Allrun` options is run.
It compares 30 rows: `regression/cube.reference` (20 rows) holds the cell
count, 9 error norms of `activationTime` with its bulk, boundary and gradient
rows, and the ECG values of E1-E5 at `t = 10`, on the upstroke, and `t = 75`,
on repolarisation; `regression/cube.ecg.reference` (10 rows) holds the L2 and
Linf ECG errors of E1-E5 against the reference integral. The expected values
are frozen from an earlier run, with absolute tolerances of about `1e-5` of
each value, so the check fails on any change of the results, not only on a
loss of accuracy. The script requires the `End` line of `log.cardiacFoam`; it
does not check that the outer iteration converged, so a run that stops at
`nOuterCorrectors` passes if its errors match. No marker applies.

```bash
./regression/regressionTest.sh
```

## Problem

Origin: this work, for both the activation-time and the eikonal-driven ECG
problems.

The activation-time field (`-conductivity rotated`, default, or `axis`;
1D/2D/3D) and the eikonal-driven ECG are defined in the construction document
[eikonal_mms.pdf](https://github.com/svcHeidi/cardiac-mms/blob/v1/docs/eikonal/eikonal_mms.pdf),
sections "Cartesian eikonal field" and "Eikonal-driven ECG", with the generators
[`cartesian_eikonal_mms.py`](https://github.com/svcHeidi/cardiac-mms/blob/v1/cartesian_eikonal_mms.py)
and
[`eikonal_ecg_mms.py`](https://github.com/svcHeidi/cardiac-mms/blob/v1/eikonal_ecg_mms.py)
and the NumPy references
[`cartesian_eikonal.py`](https://github.com/svcHeidi/cardiac-mms/blob/v1/reference/cartesian_eikonal.py)
and
[`eikonal_ecg.py`](https://github.com/svcHeidi/cardiac-mms/blob/v1/reference/eikonal_ecg.py).
The exact activation time is imposed on every face and on the cells of smallest
centre `x`, `y` or `z`. The solver evaluates the ECG with the reconstructed
`grad psi` of the computed field; the reference is a Gauss-Legendre order-48
quadrature of the exact integrand.

### Single-event template

`template singleEvent;` in the ECG `verificationModel` (the default) is one
action-potential-like event. `templateDuration` and `templateRise`, defaults
`64` and `4`, are set from the activation range `e^3 - 1 = 19.1`:

- `templateDuration` (about the range over 0.3) exceeds the range, so upstroke
  and repolarisation never meet in one sample and `U'(t - psi)` keeps one sign
  across the cube;
- `templateRise` (about 0.2 times the range) keeps the upstroke near one cell
  wide at `x = y = z = 1`, where `|grad psi|` is twenty times its value at the
  origin, on the coarsest mesh.

The sampling window, `-6` to `92` by `0.25`, covers the whole event at every
point. `sigmaExtracellular` is `1/(4 pi)` = `0.07957747154594767`, for which
`1/(4 pi sigmaExtracellular)` is exactly 1 in double precision, so the ECG is
the unscaled sum the reference integrates.

### Sine template

`template sine;` (`-template sine`) selects the periodic template, sampled from
`0` to `2` by `0.01`. The sine repeats
about 19 times across the activation range, so its ECG integrand changes sign
many times over the cube and the integral cancels. The integrand is also
spatially under-resolved on coarse meshes, so its quadrature error falls
faster than the discretisation order there, and the ECG can appear to converge
while the activation field does not. The studies
([cartesianConvergence](setup/studies/cartesianConvergence/README.md),
[tetConvergence](setup/studies/tetConvergence/README.md)) measure both
templates.

### Stack

- myocardium model: `myocardiumModel eikonal`, the metric term `c0 |grad psi|_M`
  as the bounded convection term `u . grad psi`
  (`div(phiU,activationTime) Gauss linearUpwind limitedGrad`) or evaluated
  explicitly (`-formulation`)
- outer fixed point: `nOuterCorrectors 8000`, relaxation 0.9, residual
  tolerance `1e-8` (`-tolerance`)
- field verifier: `manufacturedEikonalVerifier`
- ECG: `eikonalECG` with `manufacturedEikonalECGVerifier` (`domain cube`,
  the default, where `sphericalShell/` uses `domain shell`)
- gradient: `leastSquares`, `Gauss linear` or `correctedGauss 1 0.5`
  (`-gradient`)
- prescribed walls: `fixedValue`, or `nonOrthogonalFixedValue`, with
  `sealedWallLeastSquares` for `grad(activationTime)` under `leastSquares`
  (`-wallTreatment`)

## Mesh

- `-mesh hex` (`system/blockMeshDict.<d>D`): `N` cells per unit length along
  each of the `d` directions.
- `-mesh tet` (`box.geo.template`, 3D): Delaunay tetrahedra of size `1/N` from
  `gmsh -setnumber lc 1/N -setnumber seed <seed>`, imported with `gmshToFoam`.

## Usage

```bash
./Allrun [parallel] [options]
./Allclean
```

The electro dictionaries are the variant files
`constant/electroProperties.eikonalECG|noECG`,
`constant/myocardiumProperties.rotated|axis` and
`constant/ecgProperties.five|all`. The plain names
`constant/electroProperties`, `constant/myocardiumProperties` and
`constant/ecgProperties` are symbolic links tracked in git, which `Allrun`
points at the variants of the run: `-conductivity` selects the myocardium,
`-dim 3` the root with the ECG and `-electrodes` the `ecgProperties`,
`-dim 1|2` the root without ECG. Default: `electroProperties.eikonalECG`,
`myocardiumProperties.rotated`, `ecgProperties.five`. An edit through a
plain name changes the variant file it points to. Every other option writes
a file in `local/`, which the dictionaries include; `Allclean` removes
`local/` and the mesh and points the links back at the defaults.
`Allrun` stops with `run ./Allclean first` if a mesh log exists.

| option | effect | default |
|---|---|---|
| `parallel` | `decomposePar` (6 subdomains, scotch), parallel `cardiacFoam`, `reconstructPar -latestTime` | serial |
| `-mesh hex\|tet` | blockMesh box or gmsh tetrahedra (3D) | hex |
| `-dim 1\|2\|3` | dimension of the hex box; the ECG runs in 3D only (`electroProperties.eikonalECG` or `.noECG`) | 3 |
| `-N n` | cells per unit length; tet: element size `1/n` | 20 |
| `-seed n` | gmsh random seed (`-mesh tet`) | 1 |
| `-conductivity rotated\|axis` | conductivity tensor (`myocardiumProperties.rotated` or `.axis`) | rotated |
| `-formulation advectionDiffusion\|explicit` | metric term as a bounded convection term or explicit | advectionDiffusion |
| `-gradient leastSquares\|GaussLinear\|correctedGauss` | cell-gradient reconstruction; `correctedGauss` is Gauss with skewness-corrected face values, one lagged correction per outer iteration | leastSquares |
| `-wallTreatment stock\|corrected` | prescribed walls: `fixedValue`, or `nonOrthogonalFixedValue` with a wall-cell gradient that takes the wall values at the face centres, `sealedWallLeastSquares` under `-gradient leastSquares` (see [Corrected walls](#notes-on-dictionary-entries)); `corrected` does not take `-gradient GaussLinear` | stock |
| `-tolerance x` | outer fixed-point residual tolerance | `1e-8` |
| `-electrodes five\|all` | ECG at E1-E5, or at E1-E5 and the 156 random electrodes R1-R156 (`ecgProperties.five` or `.all`) | five |
| `-template singleEvent\|sine` | manufactured ECG template and its sampling | singleEvent |
| `-errorField` | write `activationTimeError` and the cell centres to the final time | off |

E1-E5 lie outside the cube; R1-R156 are the electrodes of
[monodomain/cube](../../monodomain/cube/README.md). The ECG runs in 3D
only.

`postProcessing/manufacturedEikonalActivationTime.dat` holds the activation-time
errors and the bulk, boundary and gradient rows of [Bulk, boundary and gradient
rows](../../README.md#bulk-boundary-and-gradient-rows); in 3D,
`postProcessing/eikonalECG.dat` holds the electrode traces,
`postProcessing/manufacturedEikonalECG_ECG.dat` the traces with their
references, and `postProcessing/manufacturedEikonalECGSummary_ECG.dat` the L1,
L2 and Linf error over time of every electrode.

## Studies

`setup/studies/` holds one study per question, each run in copies of the case
with the commands in its README; `setup/studies/summarize.py` prints the
tables.

| study | question |
|---|---|
| [cartesianConvergence](setup/studies/cartesianConvergence/README.md) | spatial order of the activation time on hexahedra, 1D/2D/3D, and of the 3D ECG |
| [tetConvergence](setup/studies/tetConvergence/README.md) | spatial order on tetrahedra: `leastSquares` against `Gauss linear`, axis against rotated conductivity, the two formulations; isolated gradient reconstruction |
| [nonlinearControl](setup/studies/nonlinearControl/README.md) | share of the outer stopping tolerance in the tetrahedral errors |
| [errorLocalisation](setup/studies/errorLocalisation/README.md) | bulk and boundary-adjacent parts of the tetrahedral activation error, both gradients |

## Variants

- [sphericalShell](../sphericalShell/README.md): sealed curved walls crossed by
  a rotated conductivity, with a pinned stimulus ball; `-ecg` adds the ECG of
  the shell field.

## Notes on dictionary entries

**Boundary condition of `0/activationTime`.** `0/activationTime` holds `-1`
for "not yet activated". On the cube, the values on every non-empty patch face
are overwritten each step by `manufacturedEikonalVerifier::applyConstraints`
with the exact manufactured solution. Only the patch *type* matters: a
Dirichlet type keeps those values, whereas `zeroGradient` would extrapolate
them away from the interior and silently invalidate the verification. On the
spherical shell both spheres are sealed walls: the verifier pins the cells
near the stimulus point and imposes no value on a patch.

**Corrected walls (`-wallTreatment corrected`).** `fixedValue` takes the
normal gradient of a wall face as `(psi_b - psi_P)/(n.d)` with
`d = C_f - C_P`, which is the derivative along `d`, not along the normal,
wherever the owner centre is off the face normal: on tetrahedra and on any
mesh whose first cell layer is not orthogonal to the wall. The flux error is
then O(1) relative in the wall cells, so the activation-time error is O(h) in
the first layer: about `h^1.5` in L2 and `h` in Linf. `leastSquares` adds a
second O(1) error in the wall cells: it takes the wall value at the face
centre but uses the normal vector `delta()` to it. The corrected walls fix
both: `nonOrthogonalFixedValue` moves the cell value to the foot of the face
normal with the cell gradient, and the wall-cell gradient takes the wall
values at the face centres: `sealedWallLeastSquares` (with the wall states
published by `sealedHeartBoundary true`, which seals no patch here, since
every wall is prescribed) or `correctedGauss`. Either fix alone leaves the
order near 1.5. Pairwise L2 orders of the activation time on
`-mesh tet -conductivity axis -formulation explicit`, `N = 10, 20, 30, 40`,
seed 1:

| gradient | walls | L2 orders | L2 error, `N = 40` | Linf orders |
|---|---|---|---|---|
| leastSquares | stock | 1.61, 1.49, 1.46 | 2.94e-3 | 0.84, 0.50, 1.29 |
| leastSquares | corrected | 2.24, 1.97, 2.17 | 3.18e-4 | 1.66, 1.50, 2.38 |
| correctedGauss | stock | 1.63, 1.47, 1.41 | 2.60e-3 | 0.76, 0.50, 1.25 |
| correctedGauss | corrected | 2.08, 1.97, 2.14 | 3.18e-4 | 1.68, 1.51, 1.49 |

Seeds 2 and 3, the rotated conductivity and the advection-diffusion
formulation give 1.9 to 2.2 with the corrected walls. The default stays
`stock`, the setting of the regression reference.

**Electrodes.** The cube uses the 161 electrodes of `monodomain/cube`:
`E1-E5`, then `R1-R156` with a direction uniform on the sphere and a standoff
uniform in `[0.05, 1.0]`. The spherical shell uses five directions with
`|e| = 1.2, 1.4, 1.6, 1.8, 2.0`, as in `monodomain/sphericalShell`.

**Spherical shell.** The mesh is the cubed-sphere shell described in
[sphericalShell](../sphericalShell/README.md#mesh). The eikonal-driven ECG of
the shell field is off unless `Allrun -ecg` selects
`electroProperties.eikonalECG` (`ecg yes`), which reads that case's
`ecgProperties`; the template, its parameters and its sampling are those of the
cube case, and `-template sine` writes `local/ecgSampling` and
`local/ecgTemplate`. The reference integrates the same kernel over the shell
with a spherical Gauss rule; electrodes lie outside the outer sphere `|x| = 1`.
