# eikonal/sphericalShell

## What it does

Eikonal manufactured solution on a spherical heart shell, meshed as a cubed
sphere (`-mesh hex`, default) or with gmsh tetrahedra (`-mesh tet`): sealed
curved boundaries approximated by planar faces, a rotated anisotropic
conductivity with all six tensor components that turns through the wall, and
an activation time whose conormal flux vanishes on both spheres and whose
wavefronts collide on the walls. The case writes the activation-time errors
against the exact solution, split into bulk, boundary and wall-gradient rows,
and with `-ecg` the eikonal ECG errors.

- **Exercises:** the sealed-wall operators and the outer iteration of the
  eikonal solver on a field with non-zero normal and tangential gradients on
  the walls, and with `-ecg` the eikonal ECG of that field. It does not check
  a stimulus region (the verifier pins the cells near the stimulus point) or
  a time dependence of the activation time. Only this case's regression
  checks the eikonal solver with an anisotropic conductivity at a sealed
  curved wall.
- **Use it for:** verifying a change to the sealed-wall gradient, the eikonal
  metric term or the outer iteration (`-wallGradient stock`, `-formulation`,
  `-relaxation` and `-iterations` give the alternatives); starting a
  convergence study on a curved geometry (`setup/studies/`); checking a new
  mesh type of a curved wall against an exact solution.

## Regression

Tier: `regression` (`Alltest-regression`).

`regression/regressionTest.sh` runs `./Allrun parallel` with the case
defaults (hex cubed sphere, `N = 12`, sealed-wall gradient,
advection-diffusion formulation, relaxation `0.9`, no ECG, four ranks with
scotch); no gmsh is needed. It compares the 8 rows of
`regression/sphericalShell.reference` with `postProcessing/3D_hex_12_cells.dat`:
the cells per direction, the final time, and 6 error norms against the exact
solution (`activationTime` L2 and Linf, its bulk and boundary L2, and two
wall-gradient rows). The expected values are frozen from an earlier run, with
absolute tolerances of about `1e-4` of each value, set by the outer residual
tolerance `1e-8`. The script requires the `End` line of `log.cardiacFoam`; it
does not check that the outer iteration converged, so a run that stops at
`nOuterCorrectors` passes if its errors match. The ECG of the shell is not in
the regression. No marker applies.

The script also runs the same case in serial with `-nonlinearSolver newton`
and two initial Picard sweeps. It checks the SNES absolute tolerance,
convergence and the same reference values. A second Newton run disables
the verifier and checks that two seeds with different activation times
stay held. Both Newton runs are skipped for builds without PETSc and
when checking existing outputs with `--check-only`.

```bash
./regression/regressionTest.sh
```

## Problem

Origin: this work.

The sealed shell field is defined in the construction document
[eikonal_mms.pdf](https://github.com/svcHeidi/cardiac-mms/blob/v1/docs/eikonal/eikonal_mms.pdf), section
"Sealed spherical shell", with the generator
[`shell_eikonal_mms.py`](https://github.com/svcHeidi/cardiac-mms/blob/v1/shell_eikonal_mms.py) and the NumPy
reference [`shell_eikonal.py`](https://github.com/svcHeidi/cardiac-mms/blob/v1/reference/shell_eikonal.py); the
conductivity is that of the
[monodomain shell](../../monodomain/sphericalShell/README.md). The
inner sphere is the patch `endocardium` and the outer sphere the patch
`epicardium`. The sealed problem fixes `psi` up to a constant, so the verifier
pins the cells whose centre lies within `0.15` of the stimulus point to the
exact `psi` (the nearest cell when the mesh is too coarse to have a centre in
that ball) and imposes no value on a patch. `python3 shell_eikonal_mms.py
--report`, in [the cardiac-mms repository](https://github.com/svcHeidi/cardiac-mms/blob/v1/README.md), lists the
critical points of `psi` on the walls.

### Stack

- myocardium model: `myocardiumModel eikonal` with `useGraphPrePopulation true` and
  `eikonalAdvectionDiffusionApproach true`: the metric term is the convection
  term `u . grad psi`, `u = c0 M grad psi/|grad psi|_M`, discretised by
  `div(phiU,activationTime) Gauss linearUpwind limitedGrad` with
  `limitedGrad cellMDLimited leastSquares 1` (`system/fvSchemes`);
  `-formulation explicit` evaluates the metric from the cell gradient instead
- verifier: `manufacturedShellEikonalVerifier`
- ECG (`-ecg` only): `eikonalECG` with `manufacturedEikonalECGVerifier`,
  `domain shell`
- conductivity: `conductivitySource field`; `0/Conductivity` written by
  `setManufacturedFields`
- walls: `sealedHeartBoundary true`
- gradient: `sealedWallLeastSquares hybrid` for `grad(activationTime)` and
  `grad(activationTime.component(0))` (`system/fvSchemes`): wall cells take no
  value from the sealed walls; `leastSquares` elsewhere. On tets (and in any
  poorly conditioned cell) the fit uses point neighbours instead, with the
  sealed condition n·M∇ψ = 0 of each wall face as a row of the fit. On the hex
  mesh no cell is switched, so `hybrid` changes nothing there. On tets it is
  more robust and more accurate: see
  [Gradient on tets](#gradient-on-tets)
- stimulus box: none. With the verifier active `applyConstraints` rewrites
  the activation time of every cell before the constraints are collected, so
  the manufactured field supplies the seeds
- solver controls (`system/fvSolution`): those of
  [eikonal/cube](../cube/README.md) (`nOuterCorrectors 8000`, outer residual
  tolerance `1e-8`, equation relaxation `0.9` on every outer iteration, `PBiCGStab`/`DILU` for the
  advection-diffusion matrix), with `PCG`/`DIC` at tolerance `1e-11` for the
  symmetric matrix of the explicit metric; see
  [Outer iteration](#outer-iteration)

## Mesh

- `-mesh hex` (`system/blockMeshDict`): six projected blocks of a cubed
  sphere. `N`, a multiple of 4, sets `k = N/4`: `3k` cells along a cube-face
  edge and `2k` radially, so the shell has `N` radial cells per unit length.
- `-mesh tet` (`shell.geo.template`): Delaunay tetrahedra of size `1/N` from
  `gmsh -setnumber lc 1/N -setnumber seed <seed>`, with one thread, so a gmsh
  version gives the same mesh for the same `N` and seed; imported with
  `gmshToFoam`.

The mesh has exactly two patches, `endocardium` and `epicardium`, and one
cellZone, `myocardium`.

## Usage

```bash
./Allrun [parallel] [options]
./Allclean
```

The electro dictionaries are `constant/myocardiumProperties`,
`constant/ecgProperties` and the variant files
`constant/electroProperties.noECG|eikonalECG`. `constant/electroProperties`
is a symbolic link tracked in git, which `Allrun` points at one of the two.
Default: `electroProperties.noECG` (`ecg no`), with which `ecgProperties` is
not read; `-ecg` selects `electroProperties.eikonalECG` (`ecg yes`), which
reads it. An edit through `constant/electroProperties` changes the variant
file it points to. Every
other option writes a file in `local/`, which the dictionaries include;
`Allclean` removes `local/`, `0/Conductivity` and the mesh and points the
link back at the default. `Allrun` stops
with `run ./Allclean first` if a mesh log exists, and, for `-mesh tet`, when
`gmsh` or `gmshToFoam` is missing or gmsh reports an error.

| option | effect | default |
|---|---|---|
| `parallel` | `decomposePar` (4 subdomains, scotch), parallel `cardiacFoam`, `reconstructPar -latestTime` | serial |
| `-mesh hex\|tet` | cubed sphere or gmsh tetrahedra | hex |
| `-N n` | hex: a multiple of 4, radial cells per unit length; tet: element size `1/n` | 12 |
| `-seed n` | gmsh random seed (`-mesh tet`) | 1 |
| `-wallGradient sealed\|sealedFaceFit\|stock` | `sealedWallLeastSquares hybrid`, `sealedWallLeastSquares` without `hybrid`, or the stock `leastSquares` for `grad(activationTime)` | sealed |
| `-formulation explicit\|advectionDiffusion` | `eikonalAdvectionDiffusionApproach` false or true | advectionDiffusion |
| `-iterations n` | at most `n` outer iterations | 8000, stopped by the residual control |
| `-exactStart` | start the iteration from the exact field outside the pinned cells (`initialiseExact`); with `-iterations 1` the field after one linearised solve from the exact one | off |
| `-c0 x` | eikonal `c0` | 1 |
| `-conormalStabilisation` | conormal magnitude as the implicit diffusion coefficient (`eikonalConormalStabilisation true`) | off |
| `-nonlinearSolver picard\|newton` | outer fixed point or PETSc Newton (`eikonalNonlinearSolver`); see [Newton solver](#newton-solver) | picard |
| `-relaxation x\|none` | equation relaxation of `activationTime`; `none` removes the `relaxationFactors` block | 0.9 |
| `-eigenvalues "a b c"` | conductivity eigenvalues in place of the default tensor | default tensor |
| `-fibreAngles "a b"` | fibre angle at the inner wall and its rotation across the wall, in degrees, with `-eigenvalues` | -20, 90 |
| `-pinnedRadius x` | radius of the ball of pinned cells | 0.15, the header's `rPin` |
| `-ecg` | the eikonal ECG at E1-E5 and its shell reference (root `electroProperties.eikonalECG`, which reads `ecgProperties`) | off |
| `-template singleEvent\|sine` | with `-ecg`: the manufactured ECG template and its sampling (writes `local/ecgSampling` and `local/ecgTemplate` for `sine`) | singleEvent |

`postProcessing/3D_<hex|tet>_<N>_cells.dat` holds the error summary
(`field L1 L2 Linf`), with the header lines `# h`, `# cellsPerDirection`,
`# pinnedCells` and `# pinnedRadius` and the `activationTime`, bulk, boundary
and gradient rows of
[Bulk, boundary and gradient rows](../../README.md#bulk-boundary-and-gradient-rows).
The outer residual history is the `Initial residual` of the
`activationTime` solves in `log.cardiacFoam`.

## ECG (`-ecg`)

The ECG domain is `constant/ecgProperties`; it is read only with the root
`electroProperties.eikonalECG` (`ecg yes`), which `-ecg` selects, so without
`-ecg` the case runs no ECG. `eikonalECG` reconstructs
`Vm = U(t - psi)` from the computed activation time and sums
`G grad Vm . (x - e)/|x - e|^3 V` over the cells, with
`grad Vm = -U'(t - psi) grad psi` and `grad psi` the cell gradient of
`fvSchemes` (so `-wallGradient` reaches the ECG). The verifier's reference at
electrode `e` and sample time `t` is the same functional of the exact field
(the ECG section of [eikonal_mms.pdf](https://github.com/svcHeidi/cardiac-mms/blob/v1/docs/eikonal/eikonal_mms.pdf)),
with `psi`, `grad psi`, `G`, `r1` and `r2` from
`manufacturedShellEikonalReference.H` and `c0` from `myocardiumProperties`
(unscaled, as in the cube case). The integrand does not
separate in space and time, so the verifier evaluates `psi` and the kernel
once at the nodes of each order and forms every sample as the sum of the
kernel times `U'(t - psi)`; in parallel the radial nodes are shared out among
the ranks.

Order `q` is a spherical tensor rule: `q` Gauss-Legendre nodes in `r`
(Jacobian `r^2`), `q` in `mu = cos(theta)` and `2q` trapezoid nodes in `phi`.
The smoothed distance of `psi` has a near-conical tip at the stimulus point
(width `0.05/sqrt(lambda)`, 0.002 to 0.008, with `lambda` the eigenvalues of
`M(xs)^-1`), so the rule converges algebraically rather than spectrally:

| template | reference | checks | error of the reference (relative to the trace maximum) |
|---|---|---|---|
| singleEvent | `q = 128` | `24 48 96` | at most `1.3e-5`, at `t = 0` when the front is at the stimulus point |
| sine | `q = 192` | `48 96 128` | at most `6e-4`: `U'` repeats about 28 times across the activation range |

The errors were measured against an independent evaluation (a smooth cut-off
of radius `0.15` around the stimulus point, the inner part in coordinates
centred there with the radius mapped so the smoothed distance is
`0.05 cosh v`, the outer part with this rule at `q = 384`). The singleEvent
reference costs about 40 s and 0.3 GB, the sine reference about 30 s and
1.2 GB, in serial; the `deltaQuadrature` columns compare the checks with the
reference. The verifier stops if an electrode lies on or inside `|x| = 1`,
or if `chi`, `Cm` or the ECG conductivity are not those of the header.

The template, its parameters and the sampling are those of the
[cube case](../cube/README.md#single-event-template): `templateDuration 64`,
`templateRise 4`, sampled from `-6` to `92` by `0.25` (singleEvent), or
`sin(2 pi s)` from `0` to `2` by `0.01` (sine). On the shell `psi` runs from
0.05 to 28.07, so the single event no longer ends inside the window
everywhere: the last-activated points are still repolarising at `t = 92`.

| electrode | position | `\|e\|` |
|---|---|---|
| E1 | (0.4, -0.8, 0.8) | 1.2 |
| E2 | (0.6, 1.2, 0.4) | 1.4 |
| E3 | (-0.96, 0, -1.28) | 1.6 |
| E4 | (-0.6, 1.2, -1.2) | 1.8 |
| E5 | (1.2, -0.96, -1.28) | 2.0 |

Outputs: `postProcessing/eikonalECG.dat`,
`postProcessing/manufacturedEikonalECG_ECG.dat` (per sample: numeric,
`refQ<q>`, `errQ<q>`, `deltaQuadratureQ<q>_Q<qRef>`) and
`postProcessing/manufacturedEikonalECGSummary_ECG.dat` (L1, L2, Linf over the
samples). The field outputs are the same with and without `-ecg`.

```bash
./Allrun -mesh tet -N 10 -wallGradient stock -ecg -template singleEvent
```

## Outer iteration

The eikonal equation is steady. `cardiacFoam` solves it with an outer fixed
point: each outer iteration recomputes the velocity
`u = c0 M grad psi/|grad psi|_M` from the current activation time, assembles
the linear advection-diffusion equation with that velocity, and solves it.
The run stops when the initial residual of an `activationTime` solve falls
below the `residualControl` tolerance `1e-8`, or after `nOuterCorrectors`
iterations. `log.cardiacFoam` ends with `PIMPLE: converged in <n>
iterations` in the first case and `PIMPLE: not converged within <n>
iterations` in the second; the error summary is written in both cases, so
check the log before using a result.

The case relaxes the `activationTime` equation by `0.9` on every outer
iteration (`relaxationFactors/equations` in `system/fvSolution`; the pattern
`"activationTime.*"` also matches the final iteration `activationTimeFinal`).
Equation relaxation adds `(1/0.9 - 1)` times the matrix diagonal to both
sides of the equation, with the current activation time on the right. It
does not change a converged solution, because the added terms cancel when
the activation time stops changing, but it shortens every outer step.

- Why the case relaxes. Without relaxation the outer iteration converges
  quickly on coarse meshes, but on finer meshes it does not settle: the
  residual stops falling and oscillates, or slowly rises, while the
  activation time keeps changing. With relaxation `0.9` every level of the
  studies converges to `1e-8`. Where both converge, the two give the same
  errors to within what the `1e-8` tolerance allows.
- What it costs. Each relaxed step moves the activation time only part of
  the way, so the number of outer iterations grows roughly with the square of
  `N`. The default cap `nOuterCorrectors 8000` is reached on the finer levels
  of the studies; raise it with `-iterations n`, which writes `local/outer`.
  A larger cap only removes the stop; it does not change the solution, and a
  run that converges stops at the tolerance whatever the cap.
- Changing the relaxation: use `-relaxation x|none`, which writes
  `local/relaxation`. Do not use
  `foamDictionary -set` or `-remove` on `system/fvSolution` or
  `constant/myocardiumProperties`: it rewrites the file without its
  `#includeIfPresent` lines, so `-iterations` and `-formulation` no longer
  reach the case. Then watch the residual in `log.cardiacFoam`: a residual
  that stops decreasing well above `1e-8` and keeps fluctuating, or rises, is
  the outer iteration failing to converge, and more iterations will not fix
  it.
- Larger `c0`. The case has `c0 = 1`. The cell Peclet number
  `c0 h/sqrt(m)`, with `m` an eigenvalue of `M`, is at most about 4 on the
  coarsest study meshes and falls below 1 in every direction from tet
  `N = 20` and hex `N = 40`, so diffusion carries much of the equation.
  `c0` is read from `constant/myocardiumProperties`
  (`-c0 x`), and the exact solution and its source follow
  it (`psi` scales as `1/c0`), so the same case runs with advection
  dominating. With larger `c0` the outer
  iteration does not reach `1e-8` on the tested meshes, with or without
  relaxation.

The iterations each level needs, the levels where the unrelaxed iteration
fails, and the larger-`c0` runs are in the study READMEs
([hexConvergence](setup/studies/hexConvergence/README.md#outer-iterations-and-relaxation),
[tetConvergence](setup/studies/tetConvergence/README.md#outer-iterations-and-relaxation)).

### Newton solver

`eikonalNonlinearSolver newton` (in `constant/myocardiumProperties`;
`-nonlinearSolver newton` here) replaces the outer fixed point with a Newton solve of the same
discrete equation, through PETSc SNES. It needs `cardiacFoam` built with
PETSc (`PETSC_DIR` set) and `eikonalAdvectionDiffusionApproach true`. After
`eikonalNewtonPicardIterations` outer iterations (default 1), the residual
`R = (A(psi) psi - b(psi))/V` of the assembled advection-diffusion equation,
with every coefficient, flux and explicit correction rebuilt from the current
`psi`, is driven to zero; relaxation does not enter it. The converged solution is
the same as for the outer iteration with the same held seeds.

- `eikonalNewtonJacobian mf` (default): Jacobian-free Newton-Krylov. The
  Jacobian is applied by differencing the residual; the assembled outer
  iteration matrix is only the preconditioner.
- `eikonalNewtonJacobian fdcolor` (serial only; parallel runs fall back to
  `mf`): the Jacobian is assembled by coloured finite differences on the cell-point-cell stencils of each cell and its face
  neighbours. It is exact for the gradient schemes with stencils inside that
  pattern (Gauss, least squares, `sealedWallLeastSquares`), and takes fewer
  Krylov iterations and more residual evaluations than `mf`.
- PETSc defaults: line-searched Newton, GMRES(200) with hypre BoomerAMG
  (ILU or block Jacobi without hypre), stopped when `|R|_2` falls below
  `1e-11 sqrt(nCells)` or by a factor `1e-12`. Options in
  `system/petscOptions.eikonal`, if present, override them.
- The seeds stay held throughout, including all Picard sweeps before Newton.
  First-arrival release applies only to the Picard solver.

`log.cardiacFoam` ends the solve with `eikonalSnes: reason <r>, Newton
iterations ...`; a negative reason is a failed solve and is also reported as
a warning. The [hex study](setup/studies/hexConvergence/README.md#newton-solver)
and [tet study](setup/studies/tetConvergence/README.md#newton-solver) compare
convergence with the outer iteration.

## Gradient on tets

The exact solution satisfies only the conormal condition n·M∇ψ = 0 on the
sealed walls; its normal derivative is not zero (on average about 0.4 |∇ψ|).
So the zero-gradient wall values are wrong by O(h), and a fit that uses them
(the stock `leastSquares` or `pointCellsLeastSquares`) has an O(1) gradient
error in the wall cells and gives a first-order solution.
`sealedWallLeastSquares` leaves those values out.

A tet has only four face neighbours. With them the outer iteration can stall
in a few cells (with the Newton solver of the advection-diffusion form, on 3
of 24 meshes from N10 to N160). The point-neighbour fit is more robust (cf.
Syrakos et al., Int. J. Numer. Meth. Fluids 83, 2017), but without the wall
values it loses order on tets. `hybrid` keeps the wall information as the
sealed condition itself, one row m·g = 0 of the fit per sealed face with
m = M n/|M n|.

L2 error of the activation time on tets (seed 2, `-convection LUST`, the
Newton solver; eigenvalues `(0.17 0.019 0.01)`, fibre angles `(-60 120)`):

| N | 20 | 28 | 40 | 56 | 80 | 160 |
|---|---|---|---|---|---|---|
| `sealedFaceFit` | 0.191 | 0.112 | 0.0618 | 0.0380 | 0.0212 | 0.00335 (stalls) |
| `sealed` (`hybrid`) | 0.160 | 0.0759 | 0.0337 | 0.0206 | 0.00877 | 0.00106 |

With `hybrid` the solve converged on every tet mesh tested (seeds 1 to 3,
N10 to N80, and seeds 2 and 3 at N160), and the error is 1.4 to 3.2 times
lower from N28 (7 to 17% higher at N10). The fitted order from N40 to N160 is
about 2.5. On the hex mesh no cell is switched (the largest face-neighbour
condition number is about 2.4) and the results are unchanged.

## Studies

`setup/studies/` holds one study per question, each run in copies of the case
with the commands in its README; `setup/studies/summarize.py` prints the
tables, with the outer-iteration counts and residuals.

| study | question |
|---|---|
| [hexConvergence](setup/studies/hexConvergence/README.md) | spatial order and outer iteration on the cubed sphere, sealed-wall against stock gradient, one iteration from the exact field, explicit formulation |
| [tetConvergence](setup/studies/tetConvergence/README.md) | spatial order and outer iteration on gmsh tetrahedra, sealed-wall against stock gradient |
