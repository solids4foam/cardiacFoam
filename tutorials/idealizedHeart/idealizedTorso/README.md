# idealizedTorso

The idealized ventricles inside an idealized torso, with the body-surface ECG at
nine electrodes. Two cases run one beat (QRS and T wave), the bidomain
myocardium paced through the Purkinje network, and couple the torso in two
ways; a third applies a shock during re-entry:

| Case | What is solved | ECG |
|---|---|---|
| [`leadField/`](leadField/README.md) | heart-only bidomain; the torso does not feed back | lead fields of the heart-torso conductor (`buildLeadFields`), applied to the heart source of `Vm` every step |
| [`bath/`](bath/README.md) | one `phiE` over the heart and the torso, solved with `Vm` every step (two-way) | `phiE` of the electrode cells |
| [`torsoDefibrillation/`](torsoDefibrillation/README.md) | as `bath`, restarted from a re-entry state at 1.4 s, with a biphasic current from a chest pad to a grounded back pad | `phiE` of the electrode cells |

`leadField` and `bath` use the same heart, mesh, ionic regions, Purkinje
network, time step, wall treatment, electrodes and reference point. Their
difference is the effect of the torso on the heart, together with the wall
rule below. Their dictionaries differ in `constant/electroProperties` alone
(`torsoCoupling leadField` or `bath`):

```bash
diff -r leadField/constant bath/constant
```

`torsoDefibrillation` keeps the mesh, the Purkinje network, the time step, the
sealed wall and the electrodes of `bath`; its cell model, pads and start are
described in "Torso defibrillation" below.

## Regression

`leadField/regression/regressionTest.sh`, tier `full` (expected skip in
lightweight mode; needs solids4foam and PETSc). It runs
`./Allrun sealed parallel -endTime 0.03 -laplacian limited` (6
subdomains, `scotch`; about 45 min on 6 cores): by 30 ms the Purkinje network
has excited the endocardium and the front is in the wall. It compares
`leadField/regression/idealizedTorso.reference` (4 rows, values frozen from an earlier
run of the code): the lowest `Vm` of the myocardium at 25 and 30 ms
(`postProcessing/myocardiumVmMin.dat`, tolerance 1e-4 V) and the electrode
potentials E5 and LL at 30 ms (`postProcessing/torsoECG.dat`, tolerance
2e-5 V). `bath` has no regression; its heart-bath interface is
checked by `manufacturedSolutions/bathBidomain/slab`.

`torsoDefibrillation/regression/regressionTest.sh`, tier `full`, in either
build mode. It runs `./Allrun parallel` from 1.4 to 1.43 s (4 subdomains,
`scotch`; about 17 min on 4 cores) and compares
`torsoDefibrillation/regression/torsoDefibrillation.reference` (5 rows, values
frozen from an earlier run of the code): the mean `phiE` of
`padAnterior` at the end of each phase of the pulse (1125.89 V and -562.95 V,
the second minus half of the first as the current; tolerance 5e-2 V), the
highest and lowest `Vm` of the myocardium during the pulse (391 mV and
-152 mV), and the highest `Vm` 10 ms after it (42 mV, back in the
action-potential range; tolerance 1e-4 V).

```bash
./leadField/regression/regressionTest.sh
./torsoDefibrillation/regression/regressionTest.sh
```

## Geometry

`../mesh/heartTorso` (Git LFS) holds the mesh and its `0/` fields. The
heart cells are those of the idealized ventricles of `../mesh`; the heart/torso
interface is conformal. Its faces use `conormalHarmonic`, the jump-aware interface gradient in
the cross term, in both couplings: on the bath shell
(`manufacturedSolutions/bathBidomain/sphericalShell`) `distanceWeightedHarmonic`
loses second order in the blood pool next to the concave interface.

| Cell zone | Cells | Conductivity (S/m) |
|---|---|---|
| `myocardium` | 180222 | intracellular 0.17 / 0.019, extracellular 0.62 / 0.24 (fibre / cross-fibre) |
| `blood` | 69160 | 0.7 |
| `lungs` | 9394 | 0.0389 |
| `chestWall` | 17202 | 0.05 |
| `torso` | 155218 | 0.22 |

The five zones partition 431196 tetrahedra; the outer patch is `torsoSurface`.
The torso conductivities are the cell field `bodyAndOrgansConductivity`.

The heart conductivities are those of Clerc (1976), as used by Niederer et al.
(2011), transversely isotropic about the fibre. `constant/heartConductivity`
holds them as `(fibre crossFibre)` pairs. Each case's `Allrun` runs its
`setup/heartConductivity.py`, which writes `0/ConductivityIntracellular` and
`0/ConductivityExtracellular` as `sigmaCross I + (sigmaFibre - sigmaCross) f f`
from the fibre field `0/fiber` (the frame fiber, sheet, sheetNormal is
orthonormal). Membrane: `chi` 1400 cm^-1, `cm` 1 µF/cm^2.

## Model

- Myocardium: `myocardiumModel bidomain` on the `myocardium` zone, `implicit`, Godunov
  coupling, `backward` in time, `deltaT` 2e-5 s.
  - Bueno-Orovio with two transmural regions of `t` (`t` = 0 at the
    endocardium): endocardial on `[0, 0.6]`, epicardial on `[0.6, 1]`, blended
    over a width of 0.1.
  - The apicobasal scaling of `tauSi` (0.97 to 1.04), as in `../electroHeart/monodomain`.
  - `constant/prePacingProperties` starts each region from its single-cell
    state paced to steady state at 1000 ms.
- Purkinje network: `monodomain1DSolver`, `purkinjeGraph`, paced at its root
  and coupled one-way to the myocardium.
- Torso: passive, no ground and no surface current, so `torsoSurface` is
  insulated. The potential is pinned at the torso `phiERefPoint` with both
  couplings. The heart phiE takes `bathHeartPhiETrace zeroGradient` at the
  heart wall.
- ECG: `torsoECG` at nine body-surface electrodes, E1-E6 (precordial) and RA,
  LA, LL, written every time step. The precordial leads are
  V*i* = E*i* - (RA + LA + LL)/3.

## The heart wall in the two couplings

Given `Vm`, both couplings solve the same extracellular problem:

- `div((Gi + Ge) grad phi) = -div(Gi grad Vm)` in the heart;
- `div(sigma grad phi) = 0` in the torso;
- `phi` and the total current continuous at the heart wall.

They write the wall condition differently, because only the bath solves `Vm`
and `phi` together.

- **`bath`.** The pair (`Vm`, `phiE`) satisfies intracellular insulation,
  `n.Gi grad(Vm + phiE) = 0`. So the current crossing the wall is extracellular
  only, `n.Ge grad(phiE)`. The heart side of the heart-torso faces carries `Ge`.
  The `Vm` equation and the heart block of the `phiE` operator treat the
  intracellular wall faces alike (`insulatedFaceConductivity`; closed on a
  sealed wall).
- **`leadField`.** `Vm` is given and does not satisfy that identity with the
  torso's `phi`. The wall condition is the total current,
  `n.(Gi + Ge) grad(phi) + n.Gi grad(Vm) = n.sigma grad(phi)`. The heart side of
  the faces carries `Gi + Ge`. The wall current `q = n.Gi grad(Vm)` of each wall
  face is moved from the heart cell to the torso cell
  (`passiveConductor::transferWallLayer`). On a sealed heart `q` is small but
  not zero.

For the bath's own `Vm` the two conditions are the same equation, so the lead
fields applied to a bath `Vm` reproduce the bath's `phiE` up to discretisation
error. Using `Ge` with a given `Vm` would drop `n.Gi grad(phi)` at the wall: a
first-order error wherever current crosses it
([`../../manufacturedSolutions/leadFieldECG`](../../manufacturedSolutions/leadFieldECG/README.md),
layered and `wallCurrent` problems).

## Wall treatment

| Option | `sealedHeartBoundary` | `grad(Vm)`, `grad(phiE)` |
|---|---|---|
| `sealed` (default) | `true` | `sealedWallLeastSquares` |
| `stock` | `false` | `leastSquares` |

`Allrun` writes the choice to `local/wall` and `local/gradSchemes`. The lead
fields depend on it (it enters their signature), so each `leadField` run
builds its own.

## Laplacian of Vm

| Option | `laplacian(interpolate(conductivityIntracellular),Vm)` |
|---|---|
| `-laplacian corrected` (default) | `Gauss linear corrected` |
| `-laplacian limited` | `limitedCorrectionGauss linear corrected MC 0.1` |

`Allrun` writes the choice to `local/laplacianSchemes`. The one entry is used
by the intracellular term of the `Vm` equation, by the source of the heart
`phiE` equation and by the heart source of the lead-field ECG, so the three
stay the same operator. `laplacian(...,phiE)` keeps `Gauss linear corrected`:
the lead fields need a linear operator, and `buildLeadFields` stops on a
limited one.

On these tetrahedra, with fibres oblique to the faces, the explicit correction
of `Gauss linear corrected` draws current out of resting cells just ahead of
the front, and `Vm` there goes below rest. `limitedCorrectionGauss` keeps the
implicit two-point flux and limits only that correction, so the correction
does not deepen a minimum of `Vm` (`src/numericsModels/README.md`). The
explicit `phiE` term of the `Vm` equation is not limited.

With `leadField` and the sealed wall on this mesh:

| | `corrected` | `limited` |
|---|---|---|
| lowest `Vm` farther than `pvjRadius` from every junction, 25 ms | -111.3 mV | -88.9 mV |
| cells below -85 mV farther than `pvjRadius` from every junction, 30 ms | 2161 | 16 |
| lowest `Vm` of the myocardium, 25 ms | -111.3 mV | -99.6 mV, inside a junction ball |
| activated cells, 30 ms | 6610 | 6293 |

Inside the junction balls the dip comes from the explicit junction current,
which the scheme does not limit. The electrode potentials early in the QRS differ
between the two schemes on this mesh, through the ECG source.

After the solve, `Allrun` writes the lowest `Vm` of the myocardium at each
written time to `postProcessing/myocardiumVmMin.dat` (`postProcess -dict
system/myocardiumVmMin`).

## Time and output

`endTime` 0.6 s covers the QRS and the T wave.

- With these conductivities half of the myocardium is activated at 0.1 s.
  Activation then grows by 0.62 % of the myocardium per ms, so the last cells
  activate at about 180 ms, and by 200 ms at the latest.
- A single Bueno-Orovio cell paced at 1000 ms repolarises to -80 mV within
  about 290 ms of its stimulus (endocardial, the longer one).
- The last cell has therefore repolarised by about 0.5 s; 0.6 s adds a margin.

The fields are written every 5 ms (121 writes) and the electrode potentials
every time step (`postProcessing/torsoECG.dat`).

## Torso defibrillation

`torsoDefibrillation` differs from `bath` in its cell model, its torso boundary
and its start.

- Myocardium: `TNNPcompactBatched` (ten Tusscher), epicardial cells
  everywhere, integrated with `RL1`; no ionic regions and no
  pre-pacing. The model has the resting current that holds a cell near rest
  after a shock. `bathPredictorCorrector` keeps its default, with one PIMPLE
  pass (`nOuterCorrectors 1`), as in the run that made the state.
- Pads: `system/topoSetDict` selects the faces of `torsoSurface` within 50 mm
  of a point on the chest and of a point on the back, and
  `system/createPatchDict` makes them the patches `padAnterior` (303 faces,
  8.7579e-3 m²) and `padPosterior` (129 faces). `Allrun` writes
  `local/torsoBoundary`, which `torsoProperties` includes: `padPosterior` is
  grounded (`groundPatches`, 0 V) and `padAnterior` carries the pulse as a
  normal current density (`surfaceCurrentPatches`, a `table` in time: 10 A is
  1141.82 A/m²). The rest of `torsoSurface` stays insulated.
- Start: `../mesh/heartTorsoReentry` (Git LFS) is a re-entry at 1.4 s.
  It was made on the ventricles alone with the monodomain, this case's cell
  model and the conductivity equivalent to its bidomain pair (0.133 S/m along
  the fibre, 0.0176 S/m across): a beat from the Purkinje root, then a
  premature stimulus at 0.36 s (150000 A/m³ for 2 ms in a 24 mm cube centred
  on (0.0700 0.0053 -0.0089)). The state at 1.4 s was carried to the heart
  cells of `heartTorso`; `phiE` is solved again in the first step. It holds the solution
  fields of that time (`Vm`, `phiE`, `activationTime`,
  `ConductivityIntracellular`, `ConductivityExtracellular`, ...) with the pad
  patches, the ionic state of the myocardium (`TNNPcompactBatchedState`, one
  row per cell of the `myocardium` zone) and that of the Purkinje network
  (case root). `Allrun` takes the fixed fields (fibres, coordinates,
  `Conductivity`, `bodyAndOrgansConductivity`) from `../mesh/heartTorso/0`,
  and `createPatch` adds the pads to them. In it 59%
  of the myocardial cells are above -40 mV. Its heart conductivities are those
  of `bath/constant/heartConductivity`.
- Time and output: `deltaT` 2e-5 s, fields written every 5 ms; the functions
  of `system/controlDict` write, every step, the highest and lowest `Vm` of
  the myocardium (`VmMax`, `VmMin`) and the mean `phiE` of `padAnterior`
  (`padAnteriorPhiE`).

The case does not include electroporation. The `electroporation`
sub-dictionary of `myocardiumProperties` adds a pore current that limits the
voltages reached during the pulse (here 391 mV); it becomes an option of
this case once it has been checked on this run.

## Usage

```bash
cd leadField                      # or bath
./Allrun parallel                 # sealed, 6 ranks
./Allclean
./Allrun stock parallel -endTime 0.02
```

| Option | Meaning | Default |
|---|---|---|
| `sealed`, `stock` | wall treatment | `sealed` |
| `parallel` | `decomposePar`, `buildLeadFields` (`leadField`), `cardiacFoam`, `reconstructPar`, `redistributeRestartState` on the ranks of `system/decomposeParDict` (6, scotch) | serial |
| `-endTime t` | end time (s) | 0.6 |
| `-laplacian corrected\|limited` | Laplacian of `Vm` in the heart (see "Laplacian of Vm") | `corrected` |

The electro dictionaries in each case's `constant/`:

| File | Holds |
|---|---|
| `electroProperties` | the root: `electroModel electrophysiology`, `torsoCoupling leadField` or `bath`, `conductionSystem yes`, `ecg yes` |
| `myocardiumProperties` | the bidomain myocardium: `myocardiumModel bidomain`, wall, cell zone, conductivity source, `chi`, `cm`, algorithm, the reference point of the heart-only `phiE` |
| `ionicProperties` | the myocardium's cell model and its regions |
| `conductionSystemProperties` | the Purkinje network, its cell model (`ionic`) and its coupling to the myocardium (`coupling`) |
| `torsoProperties` | the torso conductor, the same in both cases |
| `ecgProperties` | the `torsoECG` electrodes |

The two cases differ in the root alone; every file is a plain file of the
case.

- `stock`: `Allrun` writes `sealedHeartBoundary false` to `local/wall`, which
  `myocardiumProperties` includes when present, directly after its default
  `sealedHeartBoundary true`;
- `bath`: `torsoCoupling bath` in its `electroProperties`. The heart-only
  reference point of `myocardiumProperties` is not read, and
  `bathPredictorCorrector` keeps its default `yes`, so
  each step solves `Vm` and then the two PIMPLE passes (`nOuterCorrectors 2`)
  of the global `phiE` and `Vm`.

`leadField` needs cardiacFoam built with solids4foam and PETSc
(`buildLeadFields`). `bath` runs in either build mode.

`torsoDefibrillation` has its own options:

```bash
cd torsoDefibrillation
./Allrun parallel                 # 10 A, 4 ranks, to 1.43 s
./Allclean
./Allrun parallel -current 5 -endTime 1.9
```

| Option | Meaning | Default |
|---|---|---|
| `parallel` | `decomposePar -latestTime`, `redistributeRestartState -decompose -latestTime` (the ionic state of the `myocardium` zone to the processors) and `cardiacFoam` on the ranks of `system/decomposeParDict` (4, scotch); no reconstruction | serial |
| `-current I` | pulse amplitude (A): `+I` from 1.41 to 1.415 s, then `-I/2` to 1.42 s | 10 |
| `-endTime t` | end time (s) | 1.43 |

Its dictionaries are those of `bath` with three differences: `ionicProperties`
selects `TNNPcompactBatched`; `torsoProperties` includes `local/torsoBoundary`
(the ground and the pulse); and the case has no `prePacingProperties` and no
`heartConductivity`, since its fields come from the re-entry state.

## Cost

Measured on 6 ranks of one Apple workstation, sealed wall:

| Coupling | Time per step | 0.6 s (30000 steps) | Memory | Output |
|---|---|---|---|---|
| `leadField` | 0.64 s (flat over 0-0.1 s); `buildLeadFields` 41 s | about 5.5 h | below `bath` | about 8 GB |
| `bath` | 1.21 s (flat over 0-0.01 s) | about 10 h | 2.35 GB over 6 ranks | about 11 GB |

`torsoDefibrillation`, measured on 4 ranks of the same workstation: 0.64 s per
step, 1.4 to 1.43 s (1500 steps) in about 17 min, about 0.6 GB of output; every
global `phiE` solve reached its 1e-11 tolerance in 231-447 iterations, during
the pulse as before it.

In the bath test (`-endTime 0.01`), every global `phiE` solve reached its 1e-11
tolerance in 254-388 iterations. The second pass reduced the `phiE` initial
residual by about 8 times (median 3.3e-3 to 3.4e-4).

## Outputs

- `postProcessing/torsoECG.dat`: the nine electrode potentials every time step.
- `postProcessing/myocardiumVmMin.dat`: the lowest `Vm` of the myocardium at
  each written time.
- Every 5 ms: the heart fields (`Vm`, `phiE`, `activationTime`, ...) and, with
  `bath`, the global `phiE`, `VmGlobal` and `sigmaTotal`. Each write is
  reconstructed, with the ionic restart state.
- With `leadField`: the lead fields and their build record in `constant/` (or
  `processor*/constant/`).
- With `torsoDefibrillation`: `postProcessing/VmMax`, `VmMin` and
  `padAnteriorPhiE`, every time step, and the fields every 5 ms in the
  processor directories (not reconstructed).

## Folder structure

```text
idealizedTorso/
├── README.md
├── leadField/
│   ├── Allrun
│   ├── Allclean
│   ├── README.md
│   ├── setup/
│   │   └── heartConductivity.py
│   ├── regression/
│   │   ├── regressionTest.sh
│   │   ├── idealizedTorso.reference
│   │   ├── tier
│   │   └── needs-solids4foam
│   ├── constant/
│   │   ├── electroProperties       torsoCoupling leadField
│   │   ├── myocardiumProperties
│   │   ├── ionicProperties
│   │   ├── conductionSystemProperties
│   │   ├── torsoProperties
│   │   ├── ecgProperties
│   │   ├── heartConductivity
│   │   ├── physicsProperties
│   │   └── prePacingProperties
│   └── system/
│       ├── controlDict
│       ├── decomposeParDict
│       ├── fvSchemes
│       ├── fvSolution
│       └── myocardiumVmMin
├── bath/                           the same, with torsoCoupling bath, no
│                                   lead fields and no regression/
└── torsoDefibrillation/
    ├── Allrun
    ├── Allclean
    ├── README.md
    ├── regression/
    │   ├── regressionTest.sh
    │   ├── torsoDefibrillation.reference
    │   └── tier
    ├── constant/
    │   ├── electroProperties       torsoCoupling bath
    │   ├── myocardiumProperties
    │   ├── ionicProperties         TNNPcompactBatched
    │   ├── conductionSystemProperties
    │   ├── torsoProperties         includes local/torsoBoundary (pads)
    │   ├── ecgProperties
    │   └── physicsProperties
    └── system/
        ├── controlDict             VmMax, VmMin, padAnteriorPhiE
        ├── createPatchDict         padAnterior, padPosterior
        ├── decomposeParDict
        ├── fvSchemes
        ├── fvSolution
        └── topoSetDict
```
