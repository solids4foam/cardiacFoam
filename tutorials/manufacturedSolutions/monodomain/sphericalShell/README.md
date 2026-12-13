# monodomain/sphericalShell

## What it does

Monodomain manufactured solution on a spherical heart shell, meshed as a
cubed sphere (`-mesh hex`, default) or with gmsh tetrahedra (`-mesh tet`):
sealed curved boundaries approximated by planar faces, a rotated anisotropic
conductivity with all six tensor components that turns through the wall, and
a solution whose conormal flux vanishes on both spheres. The case writes the
field errors against the exact solution, split into bulk, boundary and
wall-gradient rows, and with `-ecg` the pseudo-ECG errors.

- **Exercises:** the sealed-wall operators (the `sealedWallLeastSquares`
  wall-cell gradient, the face flux at a sealed wall) with a field whose
  normal and tangential gradients do not vanish on the walls, and with `-ecg`
  the pseudo-ECG of that field. It does not check a stimulus or a wall that
  carries current. Its regression is the monodomain check of the sealed
  curved wall on the cubed sphere;
  [coupled1D3DShell](../coupled1D3DShell/README.md) checks the same wall on
  tetrahedra, with a Purkinje junction.
- **Use it for:** verifying a change to the sealed-wall gradient or the wall
  flux (`-wallGradient stock` gives the stock gradient for comparison);
  starting a convergence study on a curved geometry (`setup/studies/`);
  checking a new mesh type of a curved wall against an exact solution.

## Regression

Tier: `regression` (`Alltest-regression`).

`regression/regressionTest.sh` runs `./Allrun parallel` with the case
defaults only (hex cubed sphere, `N = 12`, `T = 0.2`, sealed-wall gradient,
no pseudo-ECG, four ranks with scotch); no gmsh is needed. It compares the 10
rows of `regression/sphericalShell.reference` with
`postProcessing/3D_hex_12_cells.dat`: the cells per direction, the final time,
and 8 error norms against the exact solution (`Vm` L2 and Linf, `u1` and `u2`
L2, and the `Vm` bulk, `Vm` boundary and two wall-gradient rows). The expected
values are frozen from an earlier run, with absolute tolerances of about
`1e-5` of each value. The pseudo-ECG of the shell is not in the regression.
No marker applies.

```bash
./regression/regressionTest.sh
```

## Problem

Origin: this work.

The shell field and its conductivity are defined in the construction document
[monodomain_mms.pdf](https://github.com/svcHeidi/cardiac-mms/blob/v1/docs/monodomain/monodomain_mms.pdf),
section "Sealed spherical shell", with the generator
[`shell_monodomain_mms.py`](https://github.com/svcHeidi/cardiac-mms/blob/v1/shell_monodomain_mms.py) and the
NumPy reference
[`shell_monodomain.py`](https://github.com/svcHeidi/cardiac-mms/blob/v1/reference/shell_monodomain.py). The
inner sphere is the patch `endocardium` and the outer sphere the patch
`epicardium`.

### Stack

- myocardium model: `myocardiumModel monodomain`, `solutionAlgorithm implicit`,
  `timeCouplingScheme godunov`
- ionic model: `monodomainFDAManufactured` (`dimension "3D"`)
- verifier: `manufacturedShellMonodomainVerifier`
- conductivity: `conductivitySource field`; `0/Conductivity` written by
  `setManufacturedFields`
- pseudo-ECG (`-ecg` only): `pseudoECG` with `manufacturedPseudoECGVerifier`,
  `domain shell`
- walls: `sealedHeartBoundary true`
- gradient: `sealedWallLeastSquares` for `grad(Vm)` and `grad(Vm.component(0))`
  (`system/fvSchemes`): wall cells take no value from the sealed walls;
  `leastSquares` elsewhere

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
`constant/ionicProperties`, `constant/ecgProperties` and the variant files
`constant/electroProperties.noECG|pseudoECG`. `constant/electroProperties` is
a symbolic link tracked in git, which `Allrun` points at one of the two.
Default: `electroProperties.noECG` (`ecg no`), with which `ecgProperties` is
not read; `-ecg` selects `electroProperties.pseudoECG` (`ecg yes`), which
reads it. An edit through `constant/electroProperties` changes the variant
file it points to. Every
other option writes a file in `local/`, which the dictionaries include;
`Allclean` removes `local/`, `0/` and the mesh and points the link back at
the default. `Allrun` stops with
`run ./Allclean first` if a mesh log exists, and, for `-mesh tet`, when `gmsh`
or `gmshToFoam` is missing or gmsh reports an error.

| option | effect | default |
|---|---|---|
| `parallel` | `decomposePar` (4 subdomains, scotch), parallel `cardiacFoam`, `reconstructPar -latestTime` | serial |
| `-mesh hex\|tet` | cubed sphere or gmsh tetrahedra | hex |
| `-N n` | hex: a multiple of 4, radial cells per unit length; tet: element size `1/n` | 12 |
| `-seed n` | gmsh random seed (`-mesh tet`) | 1 |
| `-wallGradient sealed\|stock` | `sealedWallLeastSquares` or the stock `leastSquares` for `grad(Vm)` | sealed |
| `-dt x` | time step | `endTime/ceil(endTime/(0.00892857 (10/N)^2))` |
| `-endTime x` | end time | 0.2 |
| `-ecg` | the pseudo-ECG at E1-E5 and its shell reference (root `electroProperties.pseudoECG`, which reads `ecgProperties`) | off |
| `-electrodes file` | with `-ecg`: extra `name (x y z);` electrodes, `\|x\| > 1` (copied to `local/electrodes`) | none |

`postProcessing/3D_<hex|tet>_<N>_cells.dat` holds the error summary
(`field L1 L2 Linf`), with the header lines `# h`, `# time` and
`# cellsPerDirection` and the `Vm`, `u1`, `u2`, bulk, boundary and gradient
rows of
[Bulk, boundary and gradient rows](../../README.md#bulk-boundary-and-gradient-rows).

## Pseudo-ECG (`-ecg`)

The ECG domain is `constant/ecgProperties`; it is read only with the root
`electroProperties.pseudoECG` (`ecg yes`), which `-ecg` selects, so without
`-ecg` the case runs no ECG. The verifier's reference at electrode `e` is the
shell integral of the pseudo-ECG section of
[monodomain_mms.pdf](https://github.com/svcHeidi/cardiac-mms/blob/v1/docs/monodomain/monodomain_mms.pdf), with
`F`, `grad F`, `G`, `r1` and `r2` from `manufacturedShellMonodomainReference.H`
(unscaled, as in the cube case). Order `q` is a spherical tensor
rule; the reference is `q = 96`, checked against `q = 6 12 24 48`
(`deltaQuadrature` columns). The verifier stops if an electrode lies on or
inside `|x| = 1`, or if the ECG conductivity is not `G`. `cardiacFoam` prints
the spatial integral of each electrode to 17 digits.

| electrode | position | `\|e\|` |
|---|---|---|
| E1 | (0.4, -0.8, 0.8) | 1.2 |
| E2 | (0.6, 1.2, 0.4) | 1.4 |
| E3 | (-0.96, 0, -1.28) | 1.6 |
| E4 | (-0.6, 1.2, -1.2) | 1.8 |
| E5 | (1.2, -0.96, -1.28) | 2.0 |

Outputs: `postProcessing/pseudoECG.dat`,
`postProcessing/manufacturedPseudoECG_ECG.dat` (per sample: numeric, `refQ<q>`,
`errQ<q>`, `deltaQuadratureQ<q>_Q96`) and
`postProcessing/manufacturedPseudoECGSummary_ECG.dat` (L1, L2, Linf over the
samples). The field outputs are the same with and without `-ecg`.

```bash
./Allrun -mesh tet -N 10 -wallGradient stock -ecg
```

## Studies

`setup/studies/` holds one study per question, each run in copies of the case
with the commands in its README; `setup/studies/summarize.py` prints the
tables.

| study | question |
|---|---|
| [hexConvergence](setup/studies/hexConvergence/README.md) | spatial order on the cubed sphere, sealed-wall against stock gradient, short and long window |
| [tetConvergence](setup/studies/tetConvergence/README.md) | spatial order on gmsh tetrahedra over three seeds, sealed-wall against stock gradient, short and long window |
