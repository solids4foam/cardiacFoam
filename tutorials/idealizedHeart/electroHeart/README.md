# Electrophysiology on the idealized biventricular heart

## What it does

Three solver combinations (`monodomain`, `eikonal`, `hybrid`) on the same
idealized biventricular mesh and anatomy, selected at run time, with a grown
Purkinje tree coupled to the myocardium and a six-lead pseudo-ECG (an eikonal
ECG for `eikonal`). It stimulates the Purkinje root once and runs to 40 ms.

- **Exercises:** the three myocardium/Purkinje solver and coupler combinations
  of the Stack table on a 3D anatomy with a grown tree, pre-pacing of the
  myocardium (`prePacingProperties`), and Purkinje-to-myocardium injection at
  a junction. It is the only regression that checks values of the all-eikonal
  combination (`eikonalSolver`, `eikonalSolver1D`, `eikonalPvjCoupler`) and of
  the `hybrid` combination on a 3D anatomy; `hybrid` on a 2D sheet is also
  checked by `../../electrophysiologyProtocols/purkinjeRestitution2D`.
- **Use it for:** the healthy baseline of the ventricular cases
  (`../pathos/`), comparing the cost and activation of the three solver
  combinations, and as a starting point for ventricular activation and
  pseudo-ECG studies with a Purkinje network.

## Regression

Tier: `full`.

`regression/regressionTest.sh` runs `./Allrun <variant> human parallel` for
`monodomain`, `eikonal` and `hybrid` in turn (6 subdomains, `scotch`), on the
human Purkinje tree only, to the case's `endTime 0.04`. Each variant is
compared against its own `regression/injection.<variant>.reference` (4 rows
each, values frozen from an earlier run of the code): `activationTime` at the
`system/injectionProbe` junction site (tolerance 1e-4 s; 28.6 ms for
`monodomain`, 28.9 ms for `hybrid`, 7.4 ms for `eikonal`, which writes only
time 1), and three ECG samples, V4 at 25 ms, V2 at 40 ms (35 ms for
`eikonal`) and V6 at 40 ms (tolerance 2e-4). The `eikonal` run must also
log `PIMPLE: converged`. The script does not accept `--check-only`, since
each variant needs its own run.

```bash
./regression/regressionTest.sh
```

## Stack

| variant | myocardium (3D) | conduction system (1D) | coupling |
|---|---|---|---|
| `monodomain` (default) | `monodomainSolver` | `monodomain1DSolver` (full cable) | `reactionDiffusionPvjCoupler` |
| `eikonal` | `eikonalSolver` | `eikonalSolver1D` | `eikonalPvjCoupler` |
| `hybrid` | `monodomainSolver` | `restitutionEikonalSolver1D` | `eikonalMonodomainPvjCoupler` |

`eikonal` is the cheapest combination; `hybrid` is the middle ground (full
3D myocardium, cheaper 1D Purkinje).

## Mesh and shared anatomy fields

The mesh (`constant/polyMesh`) and the anatomy fields `fiber`, `sheet`,
`sheetNormal`, `tm`, `tv`, `apicobasal`, and `Conductivity` are written in
the sibling `../mesh/` directory by `../prepareHeartMesh` from the
heart/torso mesh `../mesh/heartTorso` (see `../README.md`), shared with
`electroMechHeart` and `pathos/{conductionBlock,ionicPathology}`. `Allrun`
calls it, then copies them in each run.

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
`myocardiumProperties.*` sets `conductivitySource field;` to read it.

`0/activationTime` (`uniform -1`, `zeroGradient`) is tracked source data,
not derived — only the `eikonal` variant reads it (`MUST_READ`); the
`monodomain` and `hybrid` variants compute `activationTime` as an output
and never read it.

## Tissue heterogeneity

`ionicHeterogeneity` (in `ionicProperties.monodomain`; in
`myocardiumProperties.eikonal` for `eikonal`, which has no cell model)
classifies cells into
`endocardialCells`/`mCells`/`epicardialCells` regions (`mode namedRegions;`)
from a scalar field that must be 0 at the endocardium and 1 at the
epicardium — the opposite of this mesh's `tm` convention.
`system/setExprFieldsDict` derives `t = 1 - tm` (run by `Allrun` via
`setExprFields`, after preloading `tm` with `readFields`), and
`ionicHeterogeneity` reads `field t;` with `regions` tiling `[0,1]` at the
standard thresholds `endocardialCells { range (0 0.3); }` / `mCells
{ range (0.3 0.7); }` / `epicardialCells { range (0.7 1); }` and a smooth
`transitionWidth 0.1;`/`transitionMode blend;` (all three variants; the
smooth transition is the more physiologically realistic choice).

`monodomain`'s and `hybrid`'s `ionicHeterogeneity` additionally compose a `gradientAxes.apicobasal`
axis for an apex-to-base APD gradient: `apicobasal` is used directly
as the distance field (0=apex, 1=base, already this mesh's convention),
and `variables (tauSi)` scales the Bueno-Orovio-Cherry-Fenton model's
primary APD-determining time constant. `scalingMin 0.97;`/`scalingMax
1.04;` were calibrated against single-cell APD90 measurements to target
the ~20ms apex-to-base gradient commonly reported in the literature —
shorter APD at the apex, longer at the base. `eikonal` has no ionic
model to scale a constant in (activation-time-only solve), so this
doesn't apply there. In `hybrid` it shifts the regression probe's
activation by <0.001ms and only softens the T wave (still inverted in
V2-V6 over a 0.5s beat): the ~20ms gradient is small against the ~70ms
activation spread.

## Pre-pacing

`constant/prePacingProperties` starts the myocardium from a paced steady
state instead of the ionic model's defaults. Before the run, one single
BuenoOrovio cell per tissue region (`endocardialCells`, `mCells`,
`epicardialCells`) is paced at 1000 ms (`singleCellStimulus`) until its state
repeats beat to beat (`tolerance 1e-4`), and every myocardium cell starts
from its region's converged state and Vm. Blend-band cells and the
apicobasal tauSi scaling keep their own constants and start from their
dominant region's state. The log reports each region's beat count and
seeded Vm (`prePacing: ...` lines): 51/13/11 beats for endo/M/epi, a few
seconds in total. `monodomain` and `hybrid` read it; `eikonal` has no ionic
model. The Purkinje network is not pre-paced. Remove the file to start from
the model defaults.

## Purkinje conduction network

`constant/purkinjeGraph` (copied in by `Allrun` from `../mesh/constant/`)
is a biventricular Purkinje tree grown on this mesh. Its seeds are the LV
and RV endocardial points nearest the basal-septal AHA segments (2 and 3
for the LV, 21 for the RV). `conductionSystemProperties.*`'s `purkinjeNetwork` entry
reads it via `graphFile purkinjeGraph;`, root node 0.

All three variants conduct along the tree at ~3.3 m/s: `hybrid`'s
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
the open base plane.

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

`ECG.electrodePositions` (`ecgProperties.*`) are placed by angle around the LV long
axis in the LV frame (`L` apex-to-base, `S` LV
centre to RV centre, anterior `A = L x S`, here `-z`): V1..V6 at 35, 65, 100,
135, 170, 205 deg from `S` toward `A`, each at its original apex-base height
and 25mm from the nearest tissue. V1 thus faces the anterior RV free wall
(which spans about +-54 deg) and V6 the LV lateral wall. With this placement the hybrid
variant gives V1 rS, V2 RS, V3-V6 R. The mesh is mirror-symmetric in `z`, so
the choice of `-z` as anterior is the frame's convention, not anatomy.
All three variants share the same positions.

## The `eikonal` variant's numerical stability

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

## Execution

```bash
./Allrun              # monodomain (default)
./Allrun eikonal
./Allrun hybrid
./Allrun monodomain parallel
./Allrun hybrid pig   # any variant on the pig Purkinje tree
```

`python3 setup/plot_pseudo_ecg.py --case-dir . --monodomain` (`--eikonal` for the
`eikonal` variant) plots the pseudo-ECG of a finished run.

The electro dictionaries in `constant/` are tracked per variant as
`<file>.<suffix>`; `Allrun` removes the links of a previous run and links the
selected variant's set under the plain names:

| linked name | `monodomain` (default) | `hybrid` | `eikonal` |
|---|---|---|---|
| `electroProperties` | `.monodomain` | `.monodomain` | `.eikonal` |
| `myocardiumProperties` | `.monodomain` | `.monodomain` | `.eikonal` |
| `ionicProperties` | `.monodomain` | `.monodomain` | none (no cell model) |
| `conductionSystemProperties` | `.monodomain` | `.hybrid` | `.eikonal` |
| `ecgProperties` | `.pseudoECG` | `.pseudoECG` | `.eikonalECG` |

Default: `monodomain`, i.e. `electroProperties.monodomain`,
`myocardiumProperties.monodomain`, `ionicProperties.monodomain`,
`conductionSystemProperties.monodomain` and `ecgProperties.pseudoECG`.
`prePacingProperties` is a plain file shared by the variants. The linked
names are listed in the case's `.gitignore`, and `Allclean` removes them.

`system/controlDict` is shared by the variants (`endTime 0.04`): the
injection probe activates at 28.6 ms (`monodomain`) and 28.9 ms (`hybrid`)
on the human tree, 32.5 and 34.5 ms on the pig tree; `eikonal` overrides its
own time control internally regardless of `controlDict`, per
`eikonalMyocardiumDomain::applyModelTimeControls`.

## Notes on dictionary entries

**Variants.** The `eikonal` files (`electroProperties.eikonal`,
`myocardiumProperties.eikonal`, `conductionSystemProperties.eikonal`,
`ecgProperties.eikonalECG`) make both the 3D myocardium and the
1D Purkinje network eikonal (activation-time-only) solves, the cheapest of the
three solver combinations. `conductionSystemProperties.hybrid` couples the
full 3D reaction-diffusion myocardium of the `monodomain` variant
(`myocardiumProperties.monodomain`, `ionicProperties.monodomain`) to an eikonal
1D Purkinje network, between the monodomain and eikonal variants. Field and
graph file names and electrode positions follow this tutorial's own
convention. The eikonal variant has no intramural box stimulus: activation is
seeded exclusively through the Purkinje graph's `rootStimulus`.

**Apex-to-base APD gradient.** Action potential duration is shorter at the
apex and longer at the base, the direction consistently reported in the
literature (Opthof et al., *J Cardiovasc Electrophysiol*; Sengupta et al.,
*Circulation: Cardiovascular Imaging*). `tauSi` is the primary
APD-determining time constant of the Bueno-Orovio-Cherry-Fenton model;
`scalingMin`/`scalingMax` target a ~20 ms apex-to-base gradient from
single-cell APD90 measurements (RKF45, S1 pacing) rather than the library's
generic wide-range defaults.

**Purkinje conduction velocity** of ~3.3 m/s equals the `hybrid` variant's
restitution maximum (3.33 m/s). **`pvjRadius`** is the smallest radius valid at
every junction of both Purkinje trees; the coarsest junction cell (pig tree,
mid-wall) is 1.60 mm across.

**Pre-pacing.** `prePacingProperties` stimulates each region's cell at
`stim_start 20` ms for `stim_duration 1` ms with `stim_amplitude 0.4`
(BuenoOrovio stimulus units) every `stim_period_S1 1000` ms; `tolerance` is
the maximum relative state change between successive beats.

**Fields and schemes.** `0/activationTime` holds `-1` for "not yet activated".
Only the eikonal variant reads it (`MUST_READ`); the monodomain and hybrid
variants compute `activationTime` as an output. The `fvSchemes` entries for
the advection direction, the bounded `div(phiU,activationTime)`
reconstruction and the `c0 |grad psi|_M` convection term, and the eikonal
entries of `fvSolution`, apply to the eikonal variant only (`.eikonal` and
`.hybrid`). `system/setExprFieldsDict` preloads `tm` so that the expression
reads it as an owned, mutable field instead of triggering the auto-fetch
path of `setExprFields`.

**Injection probe.** `system/injectionProbe` is a single probe on the LV free
wall at a Purkinje-myocardial-junction site of the shared `purkinjeGraph`
(node 211): the junction with the earliest healthy activation (~3.6 ms) whose
downstream tissue is fully cut off from the root in the `lbbb` variant of
`../pathos/conductionBlock` (severed LV subtree, no alternate path). The
regression uses this point in both cases: in healthy `electroHeart` it
confirms that Purkinje-to-myocardium injection fires and reaches tissue, and
in `conductionBlock` `lbbb` that it does not.
