# Tutorials

Maintained reference, protocol and verification cases for `cardiacFoam`. The
tables below are the canonical index of the committed runnable cases, grouped by
the equation each case solves. Local research cases and generated sweep
directories are not part of this documented contract.

Every case has its own `README.md`. It opens with the same two sections:
**What it does** (what the case runs, what it exercises, what to use it for)
and **Regression** (its test level, and what the regression runs and checks, or
which case covers it). Inputs, options, cost and outputs follow. The tables
here only say what a case is for and where it is; read the case README before
running it.

## Folder layout

```text
tutorials/
├── electrophysiologyProtocols/    small EP checks: cells, restitution, CV, re-entry, Purkinje
├── electromechanicsProtocols/     small electromechanics checks: supports
├── benchmarks/                    published benchmarks (Niederer et al. 2011 slab: monodomain, bidomain and eikonal)
├── manufacturedSolutions/         verification against known solutions, by equation
│   ├── parity/                    OpenFOAM parity harness of the generated reference headers
│   ├── monodomain/  eikonal/  bidomain/  bathBidomain/  leadFieldECG/  electromechanics/
├── idealizedHeart/                anatomical biventricular cases (EP, EM, pathologies)
├── configurationChecks/           which case-dictionary configurations are accepted
└── regression/                    shared regression library and index check
```

## Run a case

```bash
cd tutorials/manufacturedSolutions/bidomain/cube
./Allrun -h        # options of this case
./Allrun           # mesh, run, post-process
./Allclean         # remove the generated output
```

Most runnable cases provide:

- `Allrun`: run the simulation and, where configured, post-process it;
- `Allclean`: remove generated output;
- optional `regression/regressionTest.sh`: compare the run against the case's
  `regression/*.reference` rows. Every script sources the shared library
  `regression/lib.sh` at this level, which owns the options (`--check-only`,
  `--report PATH`), the build-mode gate, the reference grammar and the
  comparator; a case script only declares its reference, its `Allrun`
  arguments and any case-local check.

`Build mode` below is how `cardiacFoam` has to be built: `lightweight` is
without solids4foam, `full` with it.

## Case dictionaries

The electrophysiology input of a case is a thin root, `electroProperties`,
and one dictionary per domain or model. Each dictionary holds the keywords of
its model directly, and a domain or model is named once.

| File | Holds | Read |
| --- | --- | --- |
| `electroProperties` | `electroModel electrophysiology` (tissue) or `electroModel singleCell`. Tissue: `torsoCoupling none \| bath \| leadField` and the switches `conductionSystem` and `ecg`. Single cell: the switch `activeTension`, the pacing protocol `singleCellStimulus { }` and the write controls `writeAfterTime` and `writeFrequency` | always |
| `myocardiumProperties` | `myocardiumModel monodomain \| bidomain \| eikonal` as its first entry, then the keywords that model reads. Every model: `conductivitySource`, `chi`, `cm`, cell zone, wall treatment, verifier, advance scheme. Monodomain: `conductivity` (with `torsoCoupling leadField` also its Gi and Ge), solution algorithm, stimulus. Bidomain: Gi and Ge, solution algorithm, stimulus, heart `phiE` trace and pin. Eikonal: `conductivity`, the eikonal keywords and its `ionicHeterogeneity` region map | with `electroModel electrophysiology` |
| `ionicProperties` | the cell model of the myocardium: either one `ionicModel` or an `ionicModels { }` block with one sub-block per cell set (`cellZone`, `ionicModel`, `tissue`), never both; heterogeneity, constant overrides, ODE and batched settings, `outputVariables` | with `electroModel singleCell`, and with `myocardiumModel monodomain` and `bidomain` |
| `conductionSystemProperties` | one named entry per network: graph, `conductionSystemSolver` and the keywords that solver reads, root stimulus, outputs, its cell model in `ionic { }` (for `monodomain1DSolver`) and its coupling to the myocardium in `coupling { }`, which selects its coupler with `type` and holds that coupler's keywords | with `conductionSystem yes` |
| `torsoProperties` | the torso conductor: cell zones, conductivity field, interface interpolation, ground and surface-current patches, and the potential pin when no patch is grounded | with `torsoCoupling bath` or `leadField` |
| `ecgProperties` | one named entry per ECG domain, each with its `ecgSolver`, and the shared `electrodePositions` | with `ecg yes` |
| `activeTensionProperties` | the cell-level active-tension model: `activeTensionModel`, `constants`, `initialStates`, its ODE and batched settings, `outputVariables` | single cell: with `activeTension yes`; electromechanics: always |

- **Location.** An electrophysiology case keeps these files in `constant/`.
  An electromechanics case keeps them in `constant/electro/`, the region of
  the electro mesh, with `activeTensionProperties` and
  `electroMechanicalProperties` in the case's `constant/`; the latter names
  `electroMechanicalModel` followed by the coupling keywords of that model.
  `prePacingProperties` is optional and read when present.
- **Single cell.** A single-cell case has `electroProperties`,
  `ionicProperties` and, with `activeTension yes`, `activeTensionProperties`.
  It has no `myocardiumProperties`.
- **Declaration.** A dictionary that the root declares (`conductionSystem
  yes`, `ecg yes`, `torsoCoupling bath` or `leadField`, single-cell
  `activeTension yes`) must exist: a missing one stops the run with
  OpenFOAM's "cannot find file" error. A dictionary whose switch is off, or
  that the selected model has no use for (`ionicProperties` beside
  `myocardiumModel eikonal`), is not read and is ignored when present.
- **Where a keyword lives.** The electro model and the couplings are chosen
  in the root, the myocardium model in `myocardiumProperties`; the heart
  conductivity is in `myocardiumProperties`, also when a torso is present;
  `torsoProperties` describes the conductor only, for both couplings. For a
  monodomain heart recorded through lead fields, the Gi and Ge that the
  lead-field conductor uses in the heart are in `myocardiumProperties`
  beside `conductivity`, with its `conductivitySource`.
- **Selector values and entries.** An unknown value of a selector
  (`electroModel`, `myocardiumModel`, `ionicModel`, the coupler `type`,
  `conductionSystemSolver`, `ecgSolver`, `solutionAlgorithm`, `pvjKernel`)
  stops the run with the list of valid ones. A missing required entry stops
  the run with OpenFOAM's `Entry '<key>' not found` message. A keyword that
  the selected model does not read is ignored.
- **Sibling cases.** Runs of the same geometry with different models or
  couplings are separate case directories under one parent directory
  (`idealizedHeart/electroHeart/{monodomain,hybrid,eikonal}`), each with
  plain dictionaries; the parent's README describes what they share.
- **Variants.** A case whose options change a selector, a switch or a named
  data set of one study or protocol keeps each dictionary they change as
  tracked whole files `constant/<file>.<variant>`; a dictionary that no
  option changes stays a plain `constant/<file>`. The plain name
  `constant/<file>` of a dictionary with variants is a relative symbolic
  link, tracked in git, to the default variant, so a fresh clone reads the
  default as `constant/<file>`. `Allrun` points the link at the chosen
  variant with `ln -nsf <file>.<variant> constant/<file>`, `Allclean` points
  it back at the default, and the case README names the default set. An edit
  made through the plain name changes the variant file it points to. A value
  typed on the `Allrun` command line reaches a dictionary through
  `#includeIfPresent "<case>/local/<name>"`, placed after the same keyword
  written with its default.

## Cases by equation

`Regression` is the script that checks the case against its reference data
(see [Testing the tutorials](#testing-the-tutorials)): `regression`
(`Alltest-regression`), `full` (`Alltest-full`), or `none` with the cases that
cover it. `regression/checkIndex.sh` fails when this column and the scripts
disagree. Every case with an `Allrun` is also run by `Alltest`.

### Ionic models, no tissue equation

Single-cell and meshless cases: an ionic model integrated without a spatial PDE.

| Case | Purpose | Build mode | Regression |
| --- | --- | --- | --- |
| [`electrophysiologyProtocols/singleCell`](electrophysiologyProtocols/singleCell/README.md) | Single-point action-potential runs and ionic-model sweeps | lightweight or full | `regression` |
| [`electrophysiologyProtocols/ionicHeterogeneity`](electrophysiologyProtocols/ionicHeterogeneity/README.md) | Probe transmural ionic heterogeneity without a tissue PDE | lightweight or full | `regression` |
| [`electrophysiologyProtocols/restitutionCurves_s1s2Protocol`](electrophysiologyProtocols/restitutionCurves_s1s2Protocol/README.md) | Generate S1-S2 action-potential-duration restitution curves | lightweight or full | `regression` |

### Monodomain

| Case | Purpose | Build mode | Regression |
| --- | --- | --- | --- |
| [`electrophysiologyProtocols/cableProtocol/monodomain1DCableCV`](electrophysiologyProtocols/cableProtocol/monodomain1DCableCV/README.md) | Measure and refine 1D conduction velocity | lightweight or full | `none` (monodomain: `monodomain/cube`, Niederer) |
| [`electrophysiologyProtocols/rotorInstability`](electrophysiologyProtocols/rotorInstability/README.md) | Exercise sustained re-entry and activation-time behavior | lightweight or full | `full` |
| [`electrophysiologyProtocols/batchedBackends`](electrophysiologyProtocols/batchedBackends/README.md) | Run one slab with the scalar ionic model, the batched model on the CPU and the batched model on a CUDA device, and compare results and times | lightweight or full | `none` (batched and CUDA: `configurationChecks`) |
| [`electrophysiologyProtocols/purkinjeRestitution2D/antegrade`](electrophysiologyProtocols/purkinjeRestitution2D/antegrade/README.md) | Pace a restitution Purkinje network coupled to a 2D slab from its root over several beats: escape, capture and block | lightweight or full | `full` |
| [`electrophysiologyProtocols/purkinjeRestitution2D/retrograde`](electrophysiologyProtocols/purkinjeRestitution2D/retrograde/README.md) | Activate the same network from the tissue through one junction, twice | lightweight or full | `full` |
| [`electrophysiologyProtocols/purkinjeRestitution2D/monodomain`](electrophysiologyProtocols/purkinjeRestitution2D/monodomain/README.md) | Pace a monodomain cable network on the same slab, with the implicit reaction-diffusion coupling | lightweight or full | `full` |
| [`benchmarks/NiedererEtAl2011verification/monodomain`](benchmarks/NiedererEtAl2011verification/monodomain/README.md) | Run the Niederer et al. (2011) slab benchmark with the monodomain model | lightweight or full | `full` |
| [`manufacturedSolutions/monodomain/cube`](manufacturedSolutions/monodomain/cube/README.md) | Verify the monodomain and the pseudo-ECG on the unit cube | lightweight or full | `regression` |
| [`manufacturedSolutions/monodomain/sphericalShell`](manufacturedSolutions/monodomain/sphericalShell/README.md) | Verify the monodomain on a spherical shell with sealed curved walls | lightweight or full | `regression` |
| [`manufacturedSolutions/monodomain/coupled1D3DCube`](manufacturedSolutions/monodomain/coupled1D3DCube/README.md) | Verify the 1D-3D Purkinje-myocardial coupling on the unit cube | lightweight or full | `regression` |
| [`manufacturedSolutions/monodomain/coupled1D3DShell`](manufacturedSolutions/monodomain/coupled1D3DShell/README.md) | Verify the 1D-3D junction against its continuum definition on the shell (needs gmsh) | lightweight or full | `regression` (expected skip without gmsh) |
| [`idealizedHeart/pathos/conductionBlock`](idealizedHeart/pathos/conductionBlock/README.md) | Model left or right bundle-branch block structurally | lightweight or full | `full` |
| [`idealizedHeart/pathos/ionicPathology/ischemia`](idealizedHeart/pathos/ionicPathology/ischemia/README.md) | Model acute ischemia by ionic constant overrides | lightweight or full | `none` (solver: `electroHeart/monodomain`; overrides: `ionicHeterogeneity`) |
| [`idealizedHeart/pathos/ionicPathology/brugada`](idealizedHeart/pathos/ionicPathology/brugada/README.md) | Model Brugada syndrome type-1 by ionic constant overrides | lightweight or full | `none` (solver: `electroHeart/monodomain`; overrides: `ionicHeterogeneity`) |

### Eikonal

| Case | Purpose | Build mode | Regression |
| --- | --- | --- | --- |
| [`electrophysiologyProtocols/cableProtocol/eikonal1DCableCV`](electrophysiologyProtocols/cableProtocol/eikonal1DCableCV/README.md) | Compare eikonal 1D conduction velocity across resolutions | lightweight or full | `none` (eikonal: `eikonal/cube`) |
| [`manufacturedSolutions/eikonal/cube`](manufacturedSolutions/eikonal/cube/README.md) | Verify activation time and the eikonal ECG on the unit cube | lightweight or full | `regression` |
| [`manufacturedSolutions/eikonal/sphericalShell`](manufacturedSolutions/eikonal/sphericalShell/README.md) | Verify the eikonal solver on a spherical shell with sealed curved walls | lightweight or full | `regression` |
| [`manufacturedSolutions/eikonal/coupled1D3DSphere`](manufacturedSolutions/eikonal/coupled1D3DSphere/README.md) | Verify the path from a graph into tissue against an exact solution (needs gmsh) | lightweight or full | `regression` (expected skip without gmsh) |
| [`benchmarks/NiedererEtAl2011verification/eikonal`](benchmarks/NiedererEtAl2011verification/eikonal/README.md) | Run the Niederer et al. (2011) slab with the eikonal solver, with the fibre direction and the wall treatment as options | lightweight or full | `full` |

### Bidomain

| Case | Purpose | Build mode | Regression |
| --- | --- | --- | --- |
| [`benchmarks/NiedererEtAl2011verification/bidomain`](benchmarks/NiedererEtAl2011verification/bidomain/README.md) | Run the Niederer et al. (2011) slab benchmark with the bidomain model, with the published conductivities or an equal-anisotropy set that reproduces the monodomain case | lightweight or full | `full` |
| [`manufacturedSolutions/bidomain/cube`](manufacturedSolutions/bidomain/cube/README.md) | Verify spatial bidomain convergence on the unit cube | lightweight or full | `regression` |
| [`manufacturedSolutions/bidomain/sphericalShell`](manufacturedSolutions/bidomain/sphericalShell/README.md) | Verify the heart-only bidomain on a spherical shell with sealed curved walls | lightweight or full | `regression` (expected skip on v2312) |

### Bidomain with bath

| Case | Purpose | Build mode | Regression |
| --- | --- | --- | --- |
| [`manufacturedSolutions/bathBidomain/slab`](manufacturedSolutions/bathBidomain/slab/README.md) | Verify the heart and bath fields and the heart-bath interface | lightweight or full | `regression` |
| [`manufacturedSolutions/bathBidomain/sphericalShell`](manufacturedSolutions/bathBidomain/sphericalShell/README.md) | Verify the two-way bath bidomain on curved heart-bath interfaces around a blood pool, with rotated unequal heart tensors and a varying bath conductivity | lightweight or full | `regression` (expected skip on v2312) |

### Lead-field ECG

The torso conductor and its lead fields, solved with PETSc; the myocardium is
the source.

| Case | Purpose | Build mode | Regression |
| --- | --- | --- | --- |
| [`manufacturedSolutions/leadFieldECG`](manufacturedSolutions/leadFieldECG/README.md) | Verify the lead-field ECG against a direct forward solve of the same heart-torso conductor and against the exact potential of an insulated slab and of a layered torso with a current across it | full only, with PETSc | `regression` (expected skip in lightweight mode) |
| [`manufacturedSolutions/leadFieldECG/sphericalShell`](manufacturedSolutions/leadFieldECG/sphericalShell/README.md) | Verify the lead-field ECG on a curved heart shell between a conducting ball and an outer torso bounded by a sphere, with body-surface electrodes | full only, with PETSc | `regression` (expected skip in lightweight mode) |

### Ventricles, one case per solver combination

The cases of one heart are siblings under one directory, whose README
describes what they share (mesh, fields, Purkinje trees, electrodes); each
differs from its siblings only in the dictionaries of its models.

| Case | Purpose | Build mode | Regression |
| --- | --- | --- | --- |
| [`idealizedHeart/electroHeart/monodomain`](idealizedHeart/electroHeart/monodomain/README.md) | Run whole-ventricle electrophysiology with a Purkinje network and pseudo-ECG: monodomain tissue, monodomain Purkinje cable | lightweight or full | `full` (human tree) |
| [`idealizedHeart/electroHeart/hybrid`](idealizedHeart/electroHeart/hybrid/README.md) | The same heart with an eikonal restitution Purkinje network | lightweight or full | `full` (human tree) |
| [`idealizedHeart/electroHeart/eikonal`](idealizedHeart/electroHeart/eikonal/README.md) | The same heart with eikonal tissue and network and the eikonal ECG | lightweight or full | `full` (human tree) |
| [`idealizedHeart/squareHeart/eikonal`](idealizedHeart/squareHeart/eikonal/README.md) | Activate a four-chamber 2D heart: atria and ventricles insulated from each other and joined by a conduction network with an AV delay, all eikonal | lightweight or full | `full` |
| [`idealizedHeart/squareHeart/monodomain`](idealizedHeart/squareHeart/monodomain/README.md) | The same heart with monodomain tissue, Courtemanche atria and TNNP ventricles: the atrial wave starts the network, which activates the ventricles | lightweight or full | `full` |
| [`idealizedHeart/idealizedTorso/leadField`](idealizedHeart/idealizedTorso/leadField/README.md) | Run one beat of the bidomain ventricles inside an idealized torso, with the body-surface ECG from lead fields (one-way) | full only, with PETSc | `full` (expected skip in lightweight mode; with the limited Laplacian) |
| [`idealizedHeart/idealizedTorso/bath`](idealizedHeart/idealizedTorso/bath/README.md) | The same, with one `phiE` over the heart and the torso (two-way) | lightweight or full | `none` (the heart-bath interface: `bathBidomain/slab`) |
| [`idealizedHeart/idealizedTorso/torsoDefibrillation`](idealizedHeart/idealizedTorso/torsoDefibrillation/README.md) | The same bath, restarted from a re-entry state, with a biphasic shock from an anterior to a grounded posterior pad | lightweight or full | `full` (pad potential during the pulse, `Vm` polarisation and its return after the pulse) |

### Electromechanics

| Case | Purpose | Build mode | Regression |
| --- | --- | --- | --- |
| [`electromechanicsProtocols/springSupportedSlab`](electromechanicsProtocols/springSupportedSlab/README.md) | Show spring (Robin) supports: slab shortening from isometric to free as the end-spring stiffness drops | full only | `full` (expected skip in lightweight mode) |
| [`electromechanicsProtocols/eikonalIonicSlab`](electromechanicsProtocols/eikonalIonicSlab/README.md) | Drive ionic cells and active tension from an eikonal activation (`myocardiumModel eikonalIonic`), with two cell types in two `ionicModels` blocks | full only | `full` (expected skip in lightweight mode) |
| [`manufacturedSolutions/electromechanics/totalLagrangianEM`](manufacturedSolutions/electromechanics/totalLagrangianEM/README.md) | Verify coupled monodomain and nonlinear solid mechanics | full only | `regression` (expected skip in lightweight mode) |
| [`idealizedHeart/electroMechHeart/monodomain`](idealizedHeart/electroMechHeart/monodomain/README.md) | Couple whole-ventricle electrophysiology to the solid on the same anatomy, with `Cai` from each cell's ionic model | full only | `full` (expected skip in lightweight mode) |
| [`idealizedHeart/electroMechHeart/eikonal`](idealizedHeart/electroMechHeart/eikonal/README.md) | The same with an eikonal tissue and `Cai` from single-cell templates | full only | `none` (the coupling: `electroMechHeart/monodomain`) |

### Configuration

| Case | Purpose | Build mode | Regression |
| --- | --- | --- | --- |
| [`configurationChecks`](configurationChecks/README.md) | Check which case-dictionary configurations are accepted, what they write, and which are rejected | lightweight or full | `regression` |

## Testing the tutorials

Three scripts test the tutorials. Each runs its cases on copies under
`../tutorialsTest-<level>/`, so the tutorial tree is never modified, and each
needs the build mode set explicitly:

| Script | Level | Runs | Checks |
| --- | --- | --- | --- |
| `Alltest` | `smoke` | every tracked tutorial `Allrun` without a `no-smoke` marker, cut to a few time steps | that it finishes cleanly (below); no values |
| `Alltest-regression` | `regression` | the manufactured solutions (`manufacturedSolutions/`), the single-cell and meshless ionic cases `singleCell`, `ionicHeterogeneity` and `restitutionCurves_s1s2Protocol`, and `configurationChecks` | the results against the case's reference data |
| `Alltest-full` | `full` | the published benchmarks, the tissue protocols and the idealized-heart cases | the results against the case's reference data |

CI runs `Alltest` and `Alltest-regression` on every pull request that changes
more than documentation. `Alltest-full` runs locally and does not repeat the
`Alltest-regression` cases: run both for everything.

```bash
./tutorials/Alltest-regression --list
CARDIAC_REGRESSION_BUILD_MODE=lightweight ./tutorials/Alltest
CARDIAC_REGRESSION_BUILD_MODE=lightweight ./tutorials/Alltest-regression
CARDIAC_REGRESSION_BUILD_MODE=with-solids4foam ./tutorials/Alltest-full
CARDIAC_REGRESSION_BUILD_MODE=lightweight ./tutorials/Alltest-regression --only 'bidomain/cube'
./tutorials/regression/checkIndex.sh          # this index against the scripts
bash tutorials/regression/tests/runTests.sh   # the test machinery itself
```

A case has a regression only if it exercises something that no other
regression exercises: a code path, a coupling, a boundary condition, a
protocol. The regression is one small check of it. A case runs more than one
configuration only when each one exercises something different, or when the
runs are cheap. A case whose code paths are all covered elsewhere (a
pathology that only changes inputs, a measurement protocol on a solver
verified elsewhere) has none, and its README names the cases that cover it.

`Alltest-regression` is the gate for every change: the manufactured solutions
check the operators against exact solutions, the single-cell cases the
action potential, its overrides and its S1-S2 restitution, and
`configurationChecks` the configuration contract. `Alltest-full` adds the
physical models on real fronts and anatomy, which the manufactured solutions
do not have.

### Output

On screen, one line per case, and each failing check under its case:

```text
[ 3/17] manufacturedSolutions/monodomain/cube      PASS  12/12 checks          41 s
[ 4/17] manufacturedSolutions/leadFieldECG         SKIP  needs solids4foam (lightweight build)
[ 5/17] configurationChecks                        FAIL  58/60 checks, 2 skipped  612 s
          FAIL bidomainParallel: written files differ from the manifest
```

The run ends with `PASSED|FAILED (<p> passed, <f> failed, <s> skipped of <N>
cases)` and the failing cases. In `../tutorialsTest-<level>/`:

- `logs/<case>.log`: everything the case printed (`/` in the path becomes `__`);
- `summary.txt`: the same table;
- `summary.json`: per case its status, the reason for a skip, the duration, the
  check counts and every check row (label, expected, actual, tolerance, status,
  reason).

Within a case each check prints `PASS <label>`, `FAIL <label>: <reason>` or
`SKIP <label>: <reason>`, and the case ends with `Regression test
PASSED|FAILED (<passed>/<run> checks[, <k> skipped])`. A skipped check never
fails a case; a case in which no check ran fails.

### The smoke checks

`Alltest` puts `regression/smoke/bin/cardiacFoam` first on `PATH`. Every
`cardiacFoam` an `Allrun` starts goes through it: it sets `writeControl
timeStep`, `writeInterval 5`, `stopAt nextWrite` and `writeFormat ascii` in
the copy's `system/controlDict` (`CARDIAC_SMOKE_STEPS` changes the 5), and
sets every `prePacingProperties` of the copy so that pre-pacing ends after two
beats, then runs the real solver. Converged pre-pacing is left to
`Alltest-full`. A case passes when

1. its `Allrun` exits 0;
2. every `log.*` is free of `FOAM FATAL`, and every `log.cardiacFoam*` has its
   `End` line;
3. every `log.cardiacFoam*` shows at least one time step (and at least one
   exists);
4. no `nan` or `inf` appears in a solver log or in the fields of the latest
   time directory;

and `FOAM Warning` lines are counted on the case line without failing it.
`Alltest` checks no values.

In lightweight mode 31 cases run.

### Markers

In a case's `regression/` folder:

| File | Meaning |
| --- | --- |
| `tier` containing `full` | the case is in `Alltest-full`; without it, in `Alltest-regression` |
| `needs-solids4foam` | needs cardiacFoam built with solids4foam: skipped in lightweight mode |
| `needs-tools` | the tools it needs, one per line: skipped when they are missing |
| `skips-on-openfoam` | OpenFOAM versions, one per line, on which it is skipped |
| `no-smoke` | one line: why the case is not in `Alltest` |
| `smoke-args` | one line: the arguments `Alltest` gives the case's `Allrun`, for an `Allrun` with no default variant |

Every skip prints its reason. Any other exit 77 of a regression script fails
the run.

Today the solids4foam cases are `electromechanicsProtocols/springSupportedSlab`,
`electromechanicsProtocols/eikonalIonicSlab`,
`manufacturedSolutions/electromechanics/totalLagrangianEM`,
`idealizedHeart/electroMechHeart/*`, `idealizedHeart/idealizedTorso/leadField` and the two
`manufacturedSolutions/leadFieldECG` cases, whose conductor solve goes through
solids4foam's PETSc layer. `manufacturedSolutions/bidomain/sphericalShell`
and `manufacturedSolutions/bathBidomain/sphericalShell` skip on `v2312`,
where their error rows differ from the reference in the CI image.
`manufacturedSolutions/eikonal/coupled1D3DSphere` and
`manufacturedSolutions/monodomain/coupled1D3DShell` need `gmsh`.
`configurationChecks` is not in `Alltest`: its `Allrun` is its regression,
and some of its runs must stop with a FOAM FATAL error. Neither is
`electrophysiologyProtocols/ionicHeterogeneity`, whose `Allrun` runs
`ionicHeterogeneityProbe` rather than `cardiacFoam`; `Alltest-regression`
runs it. Nor is `idealizedHeart/idealizedTorso/leadField`, whose lead fields
take minutes to build: the `leadFieldECG` cases and `configurationChecks` cover
lead fields, `idealizedHeart/idealizedTorso/bath` the same geometry, and
`Alltest-full` runs the case itself. In
`with-solids4foam` mode no solids4foam skip is expected, so a missing
solids4foam build fails these cases instead of skipping them. In CI only the
`with-solids4foam` job that builds solids4foam from the submodule runs them;
every other job runs in lightweight mode.

### What a regression runs

A regression checks that a case still runs, through every feature it exists
to exercise, and that its results have not changed. It is not the tutorial:
**every `Alltest-regression` case finishes in a few minutes on a 4-vCPU CI
runner**, about five on the slowest, and every `Alltest-full` case in a few
minutes on a workstation. When the tutorial takes longer, the case's
`regression/regressionTest.sh` runs a smaller configuration of it:

- a shorter `endTime`, ending soon after the last event the reference checks;
- a coarser mesh;
- only the electrodes or variants the reference checks.

The script sets it with `regression_set` or `regression_edit` from
`regression/lib.sh`, for its own run only: the case's `Allrun` and
dictionaries keep the tutorial's settings, so `./Allrun` still runs the full
tutorial. The reference is generated from the regression configuration, and
every reference checks values that move when the result changes; a probe
that reads `-1` (not yet activated) is checked only alongside probes that
have activated.

One `Alltest-full` case does not meet the time bound: `idealizedHeart/electroMechHeart/monodomain`.
Its ionic model is integrated over the 123k-cell heart and its solid solved
every step, and its stimulus starts at 2 ms, so even the 10 ms the regression
runs (the tutorial runs 20 ms) take 9 to 15 minutes on a 14-core workstation.
