# Electrophysiology on the idealized biventricular heart

## What it does

Three cases run the same idealized biventricular mesh and anatomy with a
grown Purkinje tree coupled to the myocardium and a six-lead pseudo-ECG (an
eikonal ECG for `eikonal`), each with its own solver combination. Each
stimulates the Purkinje root once and runs to 40 ms.

| Case | myocardium (3D) | conduction system (1D) | coupling | ECG |
|---|---|---|---|---|
| [`monodomain/`](monodomain/README.md) | `myocardiumModel monodomain` | `monodomain1DSolver` (full cable) | `reactionDiffusionPvjCoupler` | `pseudoECG` |
| [`hybrid/`](hybrid/README.md) | `myocardiumModel monodomain` | `restitutionEikonalSolver1D` | `eikonalMonodomainPvjCoupler` | `pseudoECG` |
| [`eikonal/`](eikonal/README.md) | `myocardiumModel eikonal` | `eikonalSolver1D` | `eikonalPvjCoupler` | `eikonalECG` |

`eikonal` is the cheapest combination; `hybrid` is the middle ground (full
3D myocardium, cheaper 1D Purkinje). The three cases differ only in the
dictionaries that select and configure these models:

```bash
diff -r monodomain/constant hybrid/constant    # conductionSystemProperties only
diff -r monodomain/constant eikonal/constant
```

- **Exercises:** the three myocardium/Purkinje solver and coupler combinations
  on a 3D anatomy with a grown tree, pre-pacing of the myocardium
  (`prePacingProperties`), and Purkinje-to-myocardium injection at a junction.
  `eikonal` is the only regression that checks values of the all-eikonal
  combination (`myocardiumModel eikonal`, `eikonalSolver1D`,
  `eikonalPvjCoupler`).
  `hybrid` is the only regression of the monodomain tissue with the
  restitution eikonal network on a 3D anatomy; that combination on a 2D
  sheet is also checked by
  [`../../electrophysiologyProtocols/purkinjeRestitution2D`](../../electrophysiologyProtocols/purkinjeRestitution2D/README.md).
- **Use it for:** the healthy baseline of the ventricular cases
  (`../pathos/`, which start from `monodomain/`), comparing the cost and
  activation of the three solver combinations, and as a starting point for
  ventricular activation and pseudo-ECG studies with a Purkinje network.

## Regression

Tier: `full`, one regression per case.

Each case's `regression/regressionTest.sh` runs `./Allrun human parallel`
(6 subdomains, `scotch`) to the case's `endTime 0.04` and compares against
its own `regression/injection.reference` (4 rows each, values frozen from an
earlier run of the code): `activationTime` at the `system/injectionProbe`
junction site (tolerance 1e-4 s; 28.6 ms for `monodomain`, 28.9 ms for
`hybrid`, 7.4 ms for `eikonal`, which writes only time 1), and three ECG
samples, V4 at 25 ms, V2 at 40 ms (35 ms for `eikonal`) and V6 at 40 ms
(tolerance 2e-4). The `eikonal` run must also log `PIMPLE: converged`. The
pig tree is only a different input and is not run.

```bash
./monodomain/regression/regressionTest.sh
```

## Execution

```bash
cd monodomain          # or hybrid, eikonal
./Allrun               # human Purkinje tree, serial
./Allrun pig           # the pig Purkinje tree
./Allrun parallel      # decomposePar, cardiacFoam on the ranks, reconstructPar
./Allclean
```

Every electro dictionary of a case is a plain file in its `constant/`, read as
it is: there are no variant files and no links. The Purkinje tree is the
only run option that changes an input: `Allrun` copies the chosen graph to
`constant/purkinjeGraph`; no dictionary changes.

`python3 ../setup/plot_pseudo_ecg.py --case-dir . --monodomain`
(`--eikonal` in `eikonal/`) plots the ECG of a finished run.

## Mesh and shared anatomy fields

Paths in this README are relative to this directory (`../mesh/`); a case's
`Allrun` reaches the same files as `../../mesh/`.

The mesh (`constant/polyMesh`) and the anatomy fields `fiber`, `sheet`,
`sheetNormal`, `tm`, `tv`, `apicobasal`, and `Conductivity` are written in
`../mesh/` by `../prepareHeartMesh` from the heart/torso mesh
`../mesh/heartTorso` (see `../README.md`), shared with `electroMechHeart` and
`pathos/`. Each case's `Allrun` calls it, then copies them in.

The mesh in `../mesh/` is already scaled to adult-heart-scale SI
metres (from a raw idealized geometry spanning x:[0,4.0] y:[-2.0,3.0]
z:[-2.0,2.0], uniformly scaled by `0.02`), spanning approximately
x:[0,0.08] y:[-0.04,0.06] z:[-0.04,0.04] metres. `Allrun` copies it in
as-is — no scaling happens here.

## Setup & Fields

The transmural convention in this mesh — epicardium = 0,
endocardium = 1 — is specific to this mesh, distinct from standard UVC.

The shipped fields are `fiber` and `sheet` (the fibre/sheet direction
basis), `sheetNormal` (the third orthonormal direction), `tm`
(transmural position), `tv` (chamber/intraventricular position,
LV/RV), `apicobasal` (longitudinal apex-to-base position), and
`Conductivity` (the per-cell anisotropic conductivity tensor,
`volSymmTensorField`, the same field `electroMechHeart` uses).
Each case's `myocardiumProperties` sets `conductivitySource field;` to read it.

`eikonal/0/activationTime` (`uniform -1`, `zeroGradient`) is tracked source
data, not derived: the eikonal myocardium reads it (`MUST_READ`). `monodomain`
and `hybrid` compute `activationTime` as an output and track no
`0/activationTime`; without the file it starts at `-1` with `zeroGradient`.

## Tissue heterogeneity

`ionicHeterogeneity` (in `ionicProperties` of `monodomain` and `hybrid`; in
`myocardiumProperties` of `eikonal`, which has no cell model) classifies
cells into `endocardialCells`/`mCells`/`epicardialCells` regions
(`mode namedRegions;`) from a scalar field that must be 0 at the endocardium
and 1 at the epicardium — the opposite of this mesh's `tm` convention.
`system/setExprFieldsDict` derives `t = 1 - tm` (run by `Allrun` via
`setExprFields`, after preloading `tm` with `readFields`), and
`ionicHeterogeneity` reads `field t;` with `regions` tiling `[0,1]` at the
standard thresholds `endocardialCells { range (0 0.3); }` / `mCells
{ range (0.3 0.7); }` / `epicardialCells { range (0.7 1); }` and a smooth
`transitionWidth 0.1;`/`transitionMode blend;` (all three cases; the smooth
transition is the more physiologically realistic choice).

The `ionicHeterogeneity` of `monodomain` and `hybrid` additionally composes a
`gradientAxes.apicobasal` axis for an apex-to-base APD gradient: `apicobasal`
is used directly as the distance field (0=apex, 1=base, already this mesh's
convention), and `variables (tauSi)` scales the Bueno-Orovio-Cherry-Fenton
model's primary APD-determining time constant. `scalingMin 0.97;`/`scalingMax
1.04;` were calibrated against single-cell APD90 measurements to target
the ~20ms apex-to-base gradient commonly reported in the literature —
shorter APD at the apex, longer at the base. `eikonal` has no ionic
model to scale a constant in (activation-time-only solve), so this
doesn't apply there. In `hybrid` it shifts the regression probe's
activation by <0.001ms and only softens the T wave (still inverted in
V2-V6 over a 0.5s beat): the ~20ms gradient is small against the ~70ms
activation spread.

## Pre-pacing

`constant/prePacingProperties` of `monodomain` and `hybrid` starts the
myocardium from a paced steady state instead of the ionic model's defaults.
Before the run, one single BuenoOrovio cell per tissue region
(`endocardialCells`, `mCells`, `epicardialCells`) is paced at 1000 ms
(`singleCellStimulus`) until its state repeats beat to beat (`tolerance
1e-4`), and every myocardium cell starts from its region's converged state
and Vm. Blend-band cells and the apicobasal tauSi scaling keep their own
constants and start from their dominant region's state. The log reports each
region's beat count and seeded Vm (`prePacing: ...` lines): 51/13/11 beats
for endo/M/epi, a few seconds in total. `eikonal` has no ionic model and no
`prePacingProperties`. The Purkinje network is not pre-paced. Remove the
file to start from the model defaults.

`stim_amplitude 0.4` is in BuenoOrovio stimulus units, applied at
`stim_start 20` ms for `stim_duration 1` ms every `stim_period_S1 1000` ms;
`tolerance` is the maximum relative state change between successive beats.

## Purkinje conduction network

`constant/purkinjeGraph` (copied in by `Allrun` from `../mesh/constant/`)
is a biventricular Purkinje tree grown on this mesh. Its seeds are the LV
and RV endocardial points nearest the basal-septal AHA segments (2 and 3
for the LV, 21 for the RV). Each case's `conductionSystemProperties` reads
it in its `purkinjeNetwork` entry via `graphFile purkinjeGraph;`, root node 0.

All three cases conduct along the tree at ~3.3 m/s: `hybrid`'s
`restitutionEikonalSolver1D` at its calibrated restitution maximum (3.33
m/s), `eikonal`'s `eikonalSolver1D` via `purkinjeCV 3.33`, and
`monodomain`'s `monodomain1DSolver` via `purkinjeConductivity 0.4` S/m (measured
3.16 m/s at 0.35, 5.8 m/s at 1.5 and ~8.7 m/s at 10.0).

Two trees are available, chosen by `Allrun`'s `human`/`pig` argument and
both copied in as `constant/purkinjeGraph`, so no dictionary changes:

| tree | source file | terminals | PVJs (LV/RV) | PVJs inside the wall |
|---|---|---|---|---|
| `human` (default) | `../mesh/constant/purkinjeGraph` | all on the endocardium | 1142 (387/755) | 1% |
| `pig` | `../mesh/constant/purkinjeGraphPig` | transmural insertion | 920 (360/560) | 83% |

The pig tree uses the same His, LV and RV seeds and growth parameters; only
the terminals differ. The LV terminals follow the Garcia-Bustos
subendocardial/intramural proportions (122 subendocardial, 238 intramural),
the RV keeps every leaf, and the terminals of both ventricles extend into
the wall to a random depth of 0.25-0.4 of the wall thickness; 3 of the 560
RV terminals leave the mesh. 46 PVJs on the basal rim sit up to 0.5 mm past
the open base plane. On the pig tree the probe activates at 32.5 ms
(`monodomain`) and 34.5 ms (`hybrid`).

Each junction's current is spread over the tissue within `pvjRadius` of it,
so the radius is the smallest the mesh allows at every junction of both
trees (`1.65e-3`; the coarsest junction cell, mid-wall on the pig tree, is
1.60 mm across). A junction is physiologically a point contact, and a larger
sphere dilutes the current: at `2.5e-3` only 26% of the pig
tree's intramural junctions captured the tissue within 40 ms under
`hybrid`. At `1.65e-3` every junction of both trees captures; at `rPvj 1000`
intramural junctions capture after ~11 ms against ~5 ms at the surface, so
the pig tree activates slightly more slowly than the human tree, and faster below `rPvj` 300.
"Inside the wall" counts PVJs deeper than 0.15 of the wall thickness.

## ECG electrodes

`ECG.electrodePositions` (each case's `ecgProperties`) are placed by angle
around the LV long axis in the LV frame (`L` apex-to-base, `S` LV centre to
RV centre, anterior `A = L x S`, here `-z`):
V1..V6 at 35, 65, 100, 135, 170, 205 deg from `S` toward `A`, each at its
original apex-base height and 25mm from the nearest tissue. V1 thus faces the
anterior RV free wall (which spans about +-54 deg) and V6 the LV lateral
wall. With this placement `hybrid` gives V1 rS, V2 RS, V3-V6 R. The mesh is
mirror-symmetric in `z`, so the choice of `-z` as anterior is the frame's
convention, not anatomy. All three cases share the same positions.

## The `eikonal` case's numerical stability

`eikonal`'s 3D solve (`eikonalMyocardiumDomain`,
`eikonalAdvectionDiffusionApproach true`) writes the metric term as a
convection term, $c_0|\nabla\psi|_M = \mathbf u\cdot\nabla\psi$ with
$\mathbf u = c_0 M\nabla\psi/|\nabla\psi|_M$, and solves it with a bounded
reconstruction (`system/fvSchemes`: `div(phiU,activationTime) Gauss
linearUpwind limitedGrad`, `limitedGrad cellMDLimited leastSquares 1`).
`grad(activationTime)` (`sealedWallLeastSquares`, with `sealedHeartBoundary
true`) sets the direction of $\mathbf u$ and is the activation gradient of the
eikonal ECG.

The outer loop runs until the initial residual of `activationTime` is below
1e-5 (`system/fvSolution`, relaxation 0.7 on every outer iteration). Each solve
logs the face Péclet number (`src/numericsModels/advection/facePeclet.H`).

`c0 29.7` gives 0.56 m/s along the fibre and 0.25 m/s across
($c_0\sqrt{\sigma/(\chi C_m)}$), within measured human ventricular values.

The Purkinje junction radius (`pvjRadius`) seeds a ball of activation, each cell at
the terminal time plus its metric distance over `c0` (`seedProfile front`), and
the curvature of the front leaving it delays activation, so the radius acts weakly
as the junction delay. Keep it fixed when comparing meshes.

## Notes on dictionary entries

**The `eikonal` case** makes both the 3D myocardium and the 1D Purkinje
network eikonal (activation-time-only) solves. It has no intramural box
stimulus: activation is seeded exclusively through the Purkinje graph's
`rootStimulus`. **The `hybrid` case** couples the full 3D reaction-diffusion
myocardium of `monodomain` (the same `myocardiumProperties` and
`ionicProperties`) to an eikonal 1D Purkinje network.

**Apex-to-base APD gradient.** Action potential duration is shorter at the
apex and longer at the base, the direction consistently reported in the
literature (Opthof et al., *J Cardiovasc Electrophysiol*; Sengupta et al.,
*Circulation: Cardiovascular Imaging*). `tauSi` is the primary
APD-determining time constant of the Bueno-Orovio-Cherry-Fenton model;
`scalingMin`/`scalingMax` target a ~20 ms apex-to-base gradient from
single-cell APD90 measurements (RKF45, S1 pacing) rather than the library's
generic wide-range defaults.

**Schemes.** The three cases have identical copies of `system/`. The `fvSchemes` entries for the
advection direction, the bounded `div(phiU,activationTime)` reconstruction and
the `c0 |grad psi|_M` convection term, and the eikonal entries of
`fvSolution`, apply to `eikonal` only; the other two cases do not read them. `system/setExprFieldsDict` preloads `tm` so that the expression
reads it as an owned, mutable field instead of triggering the auto-fetch
path of `setExprFields`. `system/controlDict` sets `endTime 0.04`; the eikonal
myocardium overrides its own time control internally regardless of
`controlDict`, per `eikonalMyocardiumDomain::applyModelTimeControls`.

**Injection probe.** `system/injectionProbe` is a single probe on the LV free
wall at a Purkinje-myocardial-junction site of the shared `purkinjeGraph`
(node 211): the junction with the earliest healthy activation (~3.6 ms) whose
downstream tissue is fully cut off from the root in the `lbbb` variant of
`../pathos/conductionBlock` (severed LV subtree, no alternate path). The
regression uses this point in both places: in the healthy cases it confirms
that Purkinje-to-myocardium injection fires and reaches tissue, and in
`conductionBlock` `lbbb` that it does not.
