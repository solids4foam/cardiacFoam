# leadFieldECG

## What it does

Runs the lead-field ECG (`ecgSolver torsoECG` with `torsoCoupling leadField`
and the lead fields of `buildLeadFields`) on a heart slab between two torso
slabs (`-problem slab`, default), with layered torso slabs and a current
across them (`-problem layered`) or with a wall current (`-problem
wallCurrent`). The myocardium is a monodomain or a bidomain solver on the
cellZone `myocardium`; the torso (`constant/torsoProperties`) exists only as
the conductor of the ECG, and no bath forward solve is run. The verifier
`manufacturedLeadFieldECGVerifier` compares each channel with a direct forward
solve of the same conductor and with the exact torso potential.

- **Exercises:** the lead-field reciprocity: the lead field is the discrete
  adjoint `A^-T e` of the finite-volume operator `A`, so the channel equals
  the converged direct forward solve of the same conductor to the tolerance of
  the linear solves, on hexahedra and tetrahedra; and the convergence of both
  to an exact torso potential. It also exercises the assembled-matrix PETSc
  solves (`leadField`, `leadFieldDirect`) and, with `-problem wallCurrent`,
  the wall-current transfer of the conductor's heart source. `-problem
  layered` is the only regression in which a current crosses the heart walls
  and an interface between torso zones of different conductivity.
- **Use it for:** verifying a change to `buildLeadFields`, `torsoECG` or the
  passive conductor against the direct solve and the exact potential; checking
  a mesh type or a scheme before using the lead field on an anatomical torso;
  starting the convergence, reciprocity and organ-jump studies in
  `setup/studies/`.

## Regression

Tier: `regression` (`Alltest-regression`).

`regression/regressionTest.sh` runs `Allrun parallel` twice on the default
mesh (hex, `N = 10`, monodomain, `dt = 0.01`, `endTime = 0.05`, two ranks,
scotch): the defaults (`-problem slab`) and `-problem layered` (`alpha =
0.01`). Each run compares the rows of
`postProcessing/manufacturedLeadFieldECGSummary_ECG.dat`:

- the reciprocity gaps `leadField-direct_relative` and
  `leadFieldStatic-directStatic` (Linf), checked against zero within `1e-9`
  and `1.4e-9`;
- the static errors against the exact potential at the electrode-cell
  centroids, and `phiStatic_surface` over the cells of the outer boundary.
  `regression/leadFieldECG.reference` (slab, 10 rows) checks `torsoLeftFar`
  and `nearLeft` against zero within `1e-9`, and `torsoRight`, `nearRight`,
  `surface3` and `phiStatic_surface` against values frozen from an earlier
  run (absolute tolerances of about `1e-5` of each value).
  `regression/leadFieldECGLayered.reference` (layered, 11 rows) checks the
  left electrodes `torsoLeft` and `nearLeft`, where the current crosses the
  torso layer interface `x = -0.5`, against zero within `1e-9`, and the right
  electrodes (where the current also crosses both heart walls) and
  `phiStatic_surface` against the slab's frozen values.

Markers: `regression/needs-solids4foam` (exit 77 under
`CARDIAC_REGRESSION_BUILD_MODE=lightweight` or without a solids4foam tree).
The `leadField` and `leadFieldDirect` solves also need cardiacFoam built with
PETSc. `--check-only` is not supported: each problem needs its own run. Run it
alone with:

```bash
./regression/regressionTest.sh
```

## Problem

The verifier `manufacturedLeadFieldECGVerifier` evaluates each sample in four
ways:

- **leadField**: the channel `z_e^T b(Vm_h) + c_e`.
- **direct**: a direct forward solve of the same conductor on the same
  `Vm_h`, with the same reference and boundary values. It solves
  `A phi = b` with the assembled matrix through PETSc and stops on the true
  residual of the assembled system (`residualTolerance 1e-10` of
  `leadFieldDirect`).
- **leadFieldStatic** and **directStatic**: the same two, applied to the
  exact `Vm` at the heart cell centres.

It compares these with the exact potential at the electrode point and at the
centroid of the electrode's cell.

### `-problem slab`: insulated heart slab

The heart is a slab `0 <= x <= 1` between torso slabs `-1 <= x <= 0` and
`1 <= x <= 2`, on `[-1, 2] x [0, 1]^2`. Every outer face is insulated. With
`S = sqrt(1 + t)` the fields are:

```text
Vm  = S cos(pi x)                                0 <= x <= 1
phi = -k S cos(pi x) + C                         0 <= x <= 1
phi = -k S + C       (x <= 0),     k S + C       (x >= 1)
k   = Gi_xx/(Gi_xx + Ge_xx)
```

where `phi` solves the forward problem:

- `div((Gi + Ge) grad phi) = -div(Gi grad Vm)` in the heart;
- `div(sigma_b grad phi) = 0` in the torso;
- `phi` and the current are continuous at `x = 0` and `x = 1`;
- the outer boundary carries no current.

These are the fields of the FDA bath slab
([bathBidomain](../bathBidomain/README.md)) with `alpha = 0`. The torso
potential is constant in each slab, so the torso conductivity
`sigma_b = 0.0230827345` does not enter.

`C` is fixed by the pin `phiERefPoint (-0.9013 0.0437 0.0437)` with value 0.
The verifier gauges the exact potential to 0 at the centroid of the pinned
cell. The exact ECG between the two slabs is `2 k S`.

Electrodes: eight on the body surface, 0.003 inside the outer faces of the
torso slabs, and five interior probes:

| name | position | exact potential |
|---|---|---|
| `surface1`, `surface2` | `(-0.997 0.3137 0.6871)`, `(-0.997 0.7213 0.2419)` (face `x = -1`) | 0 |
| `surface3`, `surface4` | `(1.997 0.4127 0.5813)`, `(1.997 0.8317 0.1733)` (face `x = 2`) | `2 k S` |
| `surface5`, `surface6` | `(-0.3713 0.003 0.4419)`, `(-0.6871 0.5371 0.997)` (faces `y = 0`, `z = 1`) | 0 |
| `surface7`, `surface8` | `(1.3317 0.997 0.6137)`, `(1.7219 0.2713 0.003)` (faces `y = 1`, `z = 0`) | `2 k S` |
| `torsoLeft`, `torsoLeftFar` | `(-0.4567 0.4137 0.5871)`, `(-0.8713 0.2311 0.7129)` | 0 (a null lead) |
| `torsoRight` | `(1.5433 0.6173 0.3311)` | `2 k S` |
| `nearLeft`, `nearRight` | `(-0.0213 0.4521 0.5317)`, `(1.0187 0.3719 0.4613)` | 0, `2 k S` |

`nearLeft` and `nearRight` lie in torso cells next to the heart. No
electrode lies on a hexahedral face at `N = 10, 20, 40, 80`. The verifier
also writes the error of the direct solve over the cells of the outer
boundary (`phiStatic_surface`). The exact
potential is constant in each torso slab, so the point value and the
centroid value are equal.

Intracardiac electrodes are not supported: `buildLeadFields` and
`torsoECG` stop with a fatal error when an electrode's cell is a
myocardium cell.

Conductivities, as `diag(xx, yy, zz)` in S/m:

| myocardium | conductivity | Gi | Ge |
|---|---|---|---|
| `monodomain` | `G_m = diag(0.111453302, 0.121585420, 0.030396355)` | `(2 + sqrt 2) G_m` | `sqrt 2 G_m` |
| `bidomain` | `Gi = diag(0.111453302, 0.121585420, 0.030396355)`, `Ge = diag(0.046165469, 0.050362330, 0.012590582)` | the solver's | the solver's |

In both rows `k = 1/sqrt 2`, and the monodomain row has
`G_m = Gi (Gi+Ge)^-1 Ge`. These are the set `anisotropic`. Each set has its
own dictionary, which `-conductivity` selects:
`constant/myocardiumProperties.<myocardium>.<set>` holds the heart
conductivities, for the monodomain heart `conductivity` with the Gi and Ge
that the lead fields are built from. `-conductivity isotropic` uses the `xx`
value in every direction. `-conductivity unequal` keeps Gi and every `xx`
value and
sets `Ge_yy = Gi_yy`, `Ge_zz = 0.1 Gi_zz` (`G_m` follows), so the
anisotropy ratios of Gi and Ge differ.

The fields depend on `x` only and the tensors have no `xy` or `xz`
components, so only the `xx` values enter the exact solution, and it is the
same for all three choices. What the static rows measure depends on the
choice:

- `anisotropic` and `isotropic`: `Ge` is proportional to `Gi`. The discrete
  operator is linear in the conductivity, so `phi = -k Vm + c` at the heart
  cell centres satisfies the heart rows exactly, on any mesh, apart from
  their coupling across the interface. The static error is that of the
  interface and the torso; on the hexahedra it is one constant offset per
  torso slab.
- `unequal`: on tetrahedra the `yy` and `zz` parts of `Gi - k (Gi+Ge)` act
  on the `x`-only `Vm` through the cell stencils, so the heart interior
  carries a truncation error and the passive heart operator is exercised.
  On the Cartesian hexahedra those parts give zero and the result equals
  that of `anisotropic`.

The myocardium runs the 1D FDA manufactured solution on the 3D heart mesh:

- ionic models `monodomainFDAManufactured` and `bidomainFDAManufactured`, with
  `dimension "1D"`;
- verifiers `manufacturedFDAMonodomainVerifier` and
  `manufacturedFDABidomainVerifier`;
- `chi = 3`, `Cm = 2`.

So `Vm_h` approximates the `Vm` above.

### `-problem layered`: torso layers and a current across the slab

The slab, with each torso slab split into two layers at `x = -0.5` and
`x = 1.5`: the cellZone `torsoInner` (`-0.5 < x < 0` and `1 < x < 1.5`,
conductivity `sigma_1 = 0.1`) next to the heart and `torsoOuter`
(`x < -0.5` and `x > 1.5`, `sigma_2 = 0.02`) beyond it. The torso faces
between the two zones take the distance-weighted harmonic mean of the two
conductivities. A current enters through the outer faces as the surface
currents of `constant/torsoProperties.layered`:

```text
surfaceCurrentPatches { xMin -alpha; xMax alpha; }     (-alpha, default 0.01)
```

that is `n . sigma grad phi = -alpha` on `xMin` and `alpha` on `xMax`, the
forward's fixed gradient `I/(n . sigma . n)`. The current density is
`-alpha` along `x` everywhere, and the potential is the slab's plus a
piecewise linear part:

```text
phi = phi_slab + alpha R(x),     R(x) = integral from 0 to x of dx'/sigma(x')
sigma = (Gi + Ge)_xx in the heart, sigma_1 or sigma_2 in the torso layers
```

`Vm` is the slab's. `R` is continuous and `sigma R' = 1` in every layer, so
the potential and the current are continuous at `x = -0.5, 0, 1, 1.5`; the
sides stay insulated because the potential depends on `x` only and the
conductivities have no `xy` or `xz` components. `-alpha 0` takes
`constant/torsoProperties.layeredInsulated`, which has no surface currents
and leaves the outer boundary insulated: the torso
potential is then constant in each torso slab, and the exact ECG is the
slab's `2 k S` for any `sigma_1`, `sigma_2`.

The verifier (`reference layered`, `layerInterfaces (-0.5 1.5)`) takes
`alpha` from the surface currents and the layer conductivities from the
torso cells. It stops with a fatal error when a torso cell crosses a layer
interface, when a layer has more than one conductivity, when the surface
currents are not along `x` or carry a net current. With a current the
heart slope is `alpha/(Gi + Ge)_xx`: the lead-field conductor is the
passive bulk conductor of reciprocity for either myocardium, with
`Gi + Ge` on the heart side of the walls and no wall current (`Vm'` = 0 at the walls),
so the current part of the solution is exact on the hex mesh for the
monodomain and the bidomain myocardium alike. The pin and the
electrodes are those of the slab: `surface1`, `surface2`, `surface6` and
`torsoLeftFar` lie in the pinned outer layer, `surface5`, `torsoLeft` and
`nearLeft` in the inner left layer, `surface7` and `nearRight` in the inner
right layer and `surface3`, `surface4`, `surface8` and `torsoRight` in the
outer right layer. With
`alpha != 0` the exact potential varies in the torso, so the point and the
centroid values differ.

### `-problem wallCurrent`: the slab with a wall current

The slab with `Vm` given a wall slope, so that the intracellular wall
current `q = n.Gi grad(Vm)` of the source is non-zero on both walls:

```text
Vm  = S (cos(pi x) + x/2)                        0 <= x <= 1
phi = -k Vm + C                                  0 <= x <= 1
phi = -k S + C       (x <= 0),     -k Vm(1) + C = k S/2 + C   (x >= 1)
```

The total current `(Gi + Ge) grad(phi) + Gi grad(Vm)` vanishes in the
heart, so the insulated torso slabs are at the potentials of the walls; the
exact ECG between the two slabs is `3 k S/2`. The myocardium solver does not
solve this `Vm`, so only the static rows (the exact `Vm` at the heart cell
centres) verify it.

The lead-field wall face carries `Gi + Ge` on the heart side, and its
two-point flux assumes `n.(Gi + Ge) grad(phi) = sigma_b d phi/dn`, which is
wrong by `q`. The conductor's heart source therefore moves the share
`w q |S|`, `w = k_T/(k_H + k_T)`, `k = n.sigma.n/d`, of each wall face
from the heart cell, where the insulated source counts the wall current, to
the torso cell. `q` is evaluated at the face from a quadratic least-squares
fit of `Vm` about the heart cell (`passiveConductor::transferWallLayer`),
which is second order at the wall where the cell gradient is first order.
Without the term the lead field is first order wherever `q != 0`
(hexahedra, bidomain heart, `directStatic-exactPoint` Linf at `N = 10, 20,
40`: 1.84e-2, 1.36e-2, 7.94e-3); with it, 1.10e-2, 4.03e-3, 1.09e-3. The
slab (`q = 0`) gives the same numbers as `wallCurrent` with the term,
because the wall slope is reproduced exactly.

### Stack

- myocardium:
  - `myocardiumModel monodomain` or `bidomain` on the cellZone `myocardium`;
  - `solutionAlgorithm implicit`, `timeCouplingScheme godunov`;
  - `ddt(Vm)` `backward`;
  - the bidomain heart `phiE` is pinned at `(0.1137 0.0437 0.0437)`.
- torso: `torsoProperties`, with `torsoCoupling leadField` in
  `electroProperties`:
  cellZone `bath` (`layered`: `torsoInner` and `torsoOuter`, and the surface
  currents), `bodyAndOrgansConductivity`, `distanceWeightedHarmonic`, pinned
  at `(-0.9013 0.0437 0.0437)`;
- ECG domain:
  - `torsoECG`, whose lead fields take Gi and Ge from `myocardiumProperties`;
  - the verifier `manufacturedLeadFieldECGVerifier` with `reference slab`,
    `layered` or `wallCurrent`.
- sealing: `sealedHeartBoundary true` for both myocardium models;
- schemes:
  - gradient `leastSquares`, and `sealedWallLeastSquares` for `Vm` and
    `phiE`;
  - laplacian and snGrad `corrected` or `orthogonal` (`-snGrad`); the
    lead-field build refuses nonlinear schemes such as `limited`.
- linear solvers:
  - `phiE|phiEFinal`: `PCG`/`DIC`, `relTol 0`, absolute tolerance `1e-15`,
    for the bidomain heart potential;
  - `leadField` (the lead fields, `(M + C^T) z = e`) and `leadFieldDirect`
    (the verifier's direct solve, `(M + C) phi = b`): `solver petsc` with the
    assembled matrix `A = M + C` (implicit part plus the probed explicit
    corrections), GMRES (restart 200, right preconditioning, unpreconditioned
    residual norm, `ksp_rtol 1e-12`, `ksp_max_it 5000`) preconditioned by
    `gamg`, and a stop on the true residual of the real operator at
    `residualTolerance 1e-10`; a solve that does not converge is fatal.
    They need cardiacFoam built with PETSc and the full solids4foam.
- `nNonOrthogonalCorrectors 0`. The explicit corrections are part of the
  assembled matrix of the lead-field and direct solves.

## Mesh

The meshes are those of [bathBidomain](../bathBidomain/README.md).

- `-mesh hex` (`system/blockMeshDict`): three blocks of `N^3` cells.
- `-mesh tet` (`three_domain_box.geo.template`): gmsh Delaunay tetrahedra of
  size `1/N`, with the interfaces `x = 0` and `x = 1` as shared internal
  faces.

`topoSet` builds the cellZones `myocardium` and `bath`.
`setTorsoOrganConductivityField` writes `0/bodyAndOrgansConductivity`.

`-problem layered` uses the `.layered` dictionaries and
`layered_box.geo.template`:

- `-mesh hex` (`system/blockMeshDict.layered`): five blocks, `N` cells per
  unit length along `x`, so every level has faces at `x = -0.5` and
  `x = 1.5` (`N` even);
- `-mesh tet`: the same gmsh tetrahedra with the planes `x = xLeft` and
  `x = xRight` (`DefineConstant`, set by `Allrun`) as further shared
  internal faces;
- `topoSet` (`system/topoSetDict.layered`) builds `myocardium`, `torsoInner`
  and `torsoOuter`, and `setTorsoOrganConductivityField`
  (`system/setTorsoOrganConductivityFieldDict.layered`) sets their
  conductivities.

`Allrun` defines the layer interfaces (`layerLeft`, `layerRight`) and writes
them to `local/layers` (with the cells across each torso layer at its `N`),
which `blockMeshDict.layered` and `topoSetDict.layered` include, to the
verifier's `layerInterfaces` (`local/reference`) and to gmsh (`-setnumber`).
`blockMeshDict.layered`, `topoSetDict.layered` and `layered_box.geo.template`
hold the same interfaces as defaults, and `blockMeshDict.layered` the cells
across each layer at its default `N 10`; `Allrun` stops when one of them
differs.

## Usage

```bash
./Allrun [parallel] [options]
./Allclean
```

`Allrun` meshes the case, then runs `buildLeadFields` and `cardiacFoam`.
`-myocardium`, `-conductivity`, `-problem` and `-alpha 0` select dictionaries
([Dictionaries](#dictionaries)); the other parameters are written to files in
`local/`, which the dictionaries include if present, and without `local/` the
dictionaries give the defaults of the table. `Allclean` removes `local/`,
`0/`, the mesh and the lead fields and points the dictionary links back at
the defaults.

| option | effect | default |
|---|---|---|
| `parallel` | `decomposePar` (2 subdomains, scotch); `buildLeadFields` and `cardiacFoam` in parallel | serial |
| `-problem slab\|layered\|wallCurrent` | exact passive solution | slab |
| `-alpha x` | surface current of `layered` (`-alpha` on `xMin`, `alpha` on `xMax`; 0: insulated) | 0.01 |
| `-mesh hex\|tet` | blockMesh boxes or gmsh tetrahedra | hex |
| `-N n` | cells per unit length; tet: element size `1/n` | 10 |
| `-seed n` | gmsh random seed (`-mesh tet`) | 1 |
| `-myocardium monodomain\|bidomain` | myocardium model | monodomain |
| `-conductivity anisotropic\|isotropic\|unequal` | heart conductivities | anisotropic |
| `-snGrad corrected\|orthogonal` | laplacian and snGrad correction | corrected |
| `-dt x` | time step | 0.01 |
| `-endTime x` | end time | 0.05 |
| `-solveTolerance x` | `ksp_rtol` of the lead-field and direct PETSc solves (`leadField`, `leadFieldDirect` in `system/fvSolution`) | 1e-12 |

Outputs in `postProcessing/`:

- `torsoECG.dat`: the channels.
- `manufacturedLeadFieldECG_ECG.dat`: for every sample and electrode,
  `leadField`, `direct`, `exactPoint`, `exactCentroid`, `leadFieldStatic` and
  `directStatic`, at full precision.
- `manufacturedLeadFieldECGSummary_ECG.dat`: one row `name L1 L2 Linf` (over
  the samples) per error and electrode, and the maximum over the electrodes
  (no suffix). The rows are:
  - `leadField-direct`, and `leadField-direct_relative`, which is that
    maximum divided by the largest `|direct|`;
  - `leadFieldStatic-directStatic`;
  - `leadFieldStatic-exactPoint`, `leadFieldStatic-exactCentroid`;
  - `directStatic-exactPoint`, `directStatic-exactCentroid`;
  - `localisation` (`exactPoint - exactCentroid`).
- `1D_<cells>_cells.dat`: the myocardium verifier's `Vm` errors.

### Dictionaries

`constant/` holds one file per variant, `constant/<file>.<variant>`. The
plain names `constant/myocardiumProperties`, `constant/ionicProperties` and
`constant/torsoProperties` are symbolic links tracked in git, which `Allrun`
points at the files of its options. An edit through a plain name changes the
variant file it points to. The first comment of each variant file names its
variant. `constant/electroProperties` and `constant/ecgProperties` are plain
files, the same for every option: `-myocardium` selects the model through
the `myocardiumModel` of `myocardiumProperties.<myocardium>.<set>` and the
cell model of `ionicProperties.<myocardium>`.

| dictionary | variants | selected by |
|---|---|---|
| `myocardiumProperties` | `<myocardium>.<set>`: `monodomain.anisotropic`, `monodomain.isotropic`, `monodomain.unequal`, `bidomain.anisotropic`, `bidomain.isotropic`, `bidomain.unequal` | `-myocardium`, `-conductivity` |
| `ionicProperties` | `monodomain`, `bidomain` | `-myocardium` |
| `torsoProperties` | `slab`, `layered`, `layeredInsulated` | `-problem` (`slab` and `wallCurrent`: `slab`; `layered`: `layered`, or `layeredInsulated` with `-alpha 0`) |

Default: `-myocardium monodomain -conductivity anisotropic -problem slab`,
that is `myocardiumProperties.monodomain.anisotropic`,
`ionicProperties.monodomain` and `torsoProperties.slab`, with
`electroProperties` and `ecgProperties`.

Two options reach these dictionaries through `local/`: `-problem` writes the
verifier's `reference` (and the `layerInterfaces` of `layered`) to
`local/reference`, included by `ecgProperties`, and a non-zero `-alpha`
writes `xMin` and `xMax` to `local/surfaceCurrents`, included by the
`surfaceCurrentPatches` of `torsoProperties.layered`.

## Curved heart

[sphericalShell](sphericalShell/README.md) is a separate case: a heart shell
between a bath ball and an outer bath, rotated heart tensors and a varying
bath conductivity, with the exact transmission solution, so the current
generated in the heart crosses both curved heart-torso interfaces.

## Studies

`setup/studies/` holds one study per question. Each study is run in copies of
the case, with the commands in its README, and uses the bidomain myocardium
(`-myocardium bidomain`). `setup/studies/summarize.py` prints the tables.

| study | question |
|---|---|
| [leadFieldConvergence](setup/studies/leadFieldConvergence/README.md) | order of the lead field and of the direct solve against the exact slab potential at the torso electrodes, on hexahedra and tetrahedra, with Ge proportional to Gi and with unequal anisotropy ratios |
| [leadFieldReciprocity](setup/studies/leadFieldReciprocity/README.md) | gap between the lead field and the direct forward solve, on hexahedra and tetrahedra, serial and parallel |
| [leadFieldOrganJump](setup/studies/leadFieldOrganJump/README.md) | order of the lead field and of the direct solve with torso layers of different conductivity and a current across them, and the independence of the insulated ECG from the layer conductivities |
