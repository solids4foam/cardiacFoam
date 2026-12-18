# configurationChecks

## What it does

Short runs that check how cardiacFoam turns the electro dictionaries of
`constant/` into models: which dictionary configurations are accepted, what
each writes, and which are rejected and with which message. These are not a
physical tutorial. Each line of [`checks`](checks) runs one configuration on
a small base case; [`comparisons`](comparisons) then compares the outputs of
pairs of checks.

- **Exercises:** run-time selection and reading of the electro dictionaries
  for the monodomain, bidomain and eikonal myocardium models and the single
  cell, several ionic models in one myocardium (`ionicModels`), ionic cells
  of an eikonal heart in electromechanics (`ionicCells`),
  electroporation, Purkinje networks, the bath and the ECG and lead-field options; the set of
  files each configuration writes; the fatal-error messages for unknown
  selector values, invalid combinations, missing declared files and
  missing required entries; parallel
  against serial runs; restarts from the latest time; and the
  post-processing utilities run on a result; batched ionic models against
  scalar ones. Only this case checks the rejection messages and the
  written-file sets.
- **Use it for:** checking a dictionary change, a new keyword or a new model
  selection before running a real case; after an intended change to what a
  configuration writes, rewriting the manifests with `--update-manifests`.

## Regression

Tier: `regression` (`Alltest-regression`).

`regression/regressionTest.sh` (which `Allrun` calls) has its own driver and
message format; it uses only helpers from the shared library, not its
reference grammar. It runs the 164 checks in `checks`, serial except the 18
`np=2` and 2 `np=3` checks, then the 65 comparisons in `comparisons`:

- 84 `pass` checks: every log must end cleanly with no FOAM FATAL error, and
  the written files must match `regression/manifests/<name>` (84 manifests).
  13 of them also run a script from `post/` (`restartLatestTime` 10 times,
  `recomputePseudoECG`, `eikonalECGGradientCheck`,
  `bathBidomainInterfaceMetrics`).
- 80 `fail:<text>` checks: the run or its preparation must stop with a FOAM
  FATAL error that mentions `<text>`.
- 65 comparisons: 20 `same` (identical file), 20 `differ` (the option has an
  effect) and 25 `close:<rtol>:<atol>` (parallel against serial, the
  recomputed against the solver's pseudo-ECG, and batched ionic models against
  scalar ones, with `applications/scripts/cardiacCompareCases`; 22 at rtol
  1e-6, atol 1e-12, one at rtol 1e-7, atol 1e-15, two at atol 1e-3 V). A
  comparison is skipped unless both of its checks ran.

32 checks carry `needs=solids4foam` and are skipped in the `lightweight`
build mode; 25 carry `skip=v2312` and are skipped on OpenFOAM v2312. The case
has no marker files. Each check and comparison prints `PASS`, `FAIL` or
`SKIP` with its name, and the run ends with
`Regression test PASSED (<p>/<n> checks, <k> skipped)` or
`Regression test FAILED (<p>/<n> checks, <k> skipped)`, where `<n>` counts
the checks and comparisons that ran and `<p>` those that passed. The script
accepts check names, `--update-manifests` and the shared `--report` option;
it does not accept the shared `--check-only` option. Run it on its own from
the case root:

```bash
./regression/regressionTest.sh
```

## What is checked

Each line of [`checks`](checks) is one short run of a configuration on a small
base case:

- `pass` checks must complete cleanly and write exactly the files listed in
  `regression/manifests/<name>`, which catches a field or output file that is
  no longer written, or a new one.
- `fail:<text>` checks must stop with a FOAM FATAL error that mentions
  `<text>`, in `cardiacFoam` or in the case preparation (`Allprepare`). They
  cover unknown selector values, whose error names the valid ones; misspelt
  selector values, whose error must name the closest valid one
  (`did you mean ...`); invalid combinations such as `torsoECG` without a
  torso; a file that the root declares and that does not exist; and missing
  required entries. An unknown keyword is not an error: the solver ignores
  it.
- `np=N` checks run a variant on N processors (simple decomposition in x)
  and reconstruct it.
- `post=<script>` checks also run a post-processing utility on the result,
  from `post/<script>`, e.g. `recomputePseudoECG`, or restart the run from
  its latest time to twice its end time (`restartLatestTime`).

[`comparisons`](comparisons) then checks that an option changes the results
when it should (for example explicit versus implicit monodomain), or leaves
them unchanged when it should (for example adding an ECG, or a field
conductivity equal to the uniform one). It also checks that a batched
ionic model reproduces the scalar one within 1 mV, that every parallel
run matches its serial run up to round-off, and that `recomputePseudoECG`
reproduces the pseudo-ECG written by the solver; these use
`applications/scripts/cardiacCompareCases`.

## Layout

| Path | Contents |
| --- | --- |
| `base/slab` | 10 mm x 10 mm 2-D slab (20 x 20 cells) with a small Purkinje graph; monodomain, bidomain and eikonal |
| `base/bath` | 1-D bath-myocardium-bath column (60 cells); bidomain with the extracellular potential domain |
| `base/leadFieldBox` | 3-D heart+torso box (16 x 5 x 5 cells) sheared in y and z, so that every face is non-orthogonal; the heart touches outer patches and its wall is the processor boundary of a 2-subdomain simple decomposition. Its `Allprepare` builds the lead fields; the variants exercise the discrete adjoint with rotated conductivities |
| `base/electroMechanical` | 20 mm x 3 mm x 7 mm slab (8 x 2 x 2 cells) with the same mesh in the `electro` and the `solid` region; monodomain with active tension in a neo-Hookean solid |
| `base/singleCell` | one cell; `electroModel singleCell` |
| `variants/<name>` | files copied over a base: `constant/electroProperties`, for a tissue variant `constant/myocardiumProperties`, and the other electro dictionaries the variant's root reads, and any other file the variant changes |
| `post/<script>` | post-processing run after the solver by `post=<script>` checks |
| `regression/manifests` | files written by each `pass` check; for the tissue models these include the `constant/<file>.withDefaultValues` of every electro dictionary the run reads |

Invalid configurations are mostly a valid variant plus one or two edits,
given in the `checks` file and applied with `foamDictionary` to the
dictionaries in `constant/`. Every edit names its file:

```text
<file>:<path>=<value>   set an entry of constant/<file>, e.g. myocardiumProperties:solutionAlgorithm=expicit
<file>:<path>!          remove it, e.g. conductionSystemProperties:purkinjeNetwork/coupling!
<file>!                 remove constant/<file>, e.g. ecgProperties!
```

`<path>` separates sub-dictionaries with `/`, and spaces in values are
written as `~`. A feature is switched off by its switch
(`electroProperties:ecg=no`); its file is then not read, present or not.
Removing the file alone (`ecgProperties!`) is a `fail` check of the
declaration. An edit whose file does not exist, or that
`foamDictionary` cannot apply, fails the check. Edits are applied after the
case preparation, so a variant's own `Allprepare` (for example the
`buildLeadFields` step of the lead-field variants) prepares the unedited
configuration. A variant's `Allprepare.parallel`, if present, runs after
`decomposePar` in `np=N` checks.

## Running

```bash
./Allrun                                  # all checks, about 2 minutes
./Allrun bidomain torsoECGWithoutTorso    # selected checks
./regression/regressionTest.sh --update-manifests   # after an intended change
./Allclean
```

Each check runs in `runs/<name>`, where its logs and outputs can be
inspected. Serial runs are deterministic, so `same` and `differ` comparisons
use exact file equality; parallel runs differ from serial ones at round-off
level, so they are compared within a tolerance.

## Notes on dictionary entries

- `0/activationTime` holds `-1` for "not yet activated"; only the eikonal
  myocardium reads it.
- `0/t` is the transmural coordinate for `ionicHeterogeneity` (0 endocardium,
  1 epicardium).
- `0/Conductivity` is read only when `conductivitySource` is `field`. In
  `monodomainPeriodicFieldConductivity` the fibre conductivity rises from 0.02
  to 0.06 across the 20 columns of cells, so it jumps across the periodic
  faces.
- The `eikonalECG` variant builds its transmural waveform templates from the
  `ionicHeterogeneity` region map in its `constant/myocardiumProperties`; the
  eikonal electrophysiology variants have no `ionicProperties`.
- `electroMechanicalEikonalCells` runs an eikonal heart with `ionicCells yes`
  on `base/electroMechanical` (8 x 2 x 2 cells of 2.5 mm along x). Its
  `ionicModels` blocks split the slab at x = 10 mm by the field `0/electro/t`;
  the right block's `cellZoneRegions` heterogeneity uses the cellZones `mid`
  and `outer` that its `Allprepare` adds to the electro region. The seed box
  activates the first column at 0; `0/electro/activationTime` holds cell 5
  at 0.37 ms, inside the step from 0.35 to 0.4 ms; the other cells activate
  after the 1 ms run. The 0.42 ms pulse of `singleCellStimulus` ends inside
  a step for both activated groups. A connected eikonal mesh activates every
  cell, so no cell has a negative activation time.
  `electroMechanicalEikonalCellsPrePacing` adds a
  `constant/electro/prePacingProperties`.
- The single-cell variants (`singleCellBuenoOrovio`,
  `singleCellTWorldActiveTension`) give one beat at 20 ms; `singleCellStimulus`
  times are in ms.
- `base/slab` is a 10 mm x 10 mm x 0.1 mm slab with 20 x 20 x 1 cells
  (0.5 mm); `monodomainPeriodicFieldConductivity` is periodic in x.
  `system/topoSetDict` defines the left half of the slab as a cellZone for the
  cellZone-subset check.
- `monodomainIonicModels` runs the ionic model of `monodomainExplicit` in two
  `ionicModels` blocks, on the cellZones `left` and `right` of its own
  `system/topoSetDict`, and writes the restart states
  `BuenoOrovioState.left` and `BuenoOrovioState.right` with their cell lists
  `ionicModelCells.left` and `ionicModelCells.right`; its results are
  identical to those of `monodomainExplicit`. `monodomainPrePacing` adds a
  `constant/prePacingProperties` to `monodomainExplicit`, and
  `monodomainIonicModelsPrePacing` the same file to `monodomainIonicModels`:
  pre-pacing paces one single cell per block, so both runs are identical.
  `monodomainIonicModelsParallel` and `monodomainIonicModelsRestartParallel`
  run it on 3 processors, the middle one holding cells of both blocks; the
  block states and cell lists that `redistributeRestartState` gathers match
  the serial run's.
- `base/slab/constant/purkinjeGraph`: root 0 at (1, 5) mm branches at node 1
  (3, 5) mm to the junctions 2 (5, 3) mm and 3 (5, 7) mm, subdivided into
  ~0.5 mm segments so `monodomain1DSolver` has a cable to integrate. The
  junctions are close to the root so that the network activates the slab
  within the short run. `conductionEdges` entries are
  `(nodeA nodeB length conductance)`.
