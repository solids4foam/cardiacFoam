# Electrophysiology runtime at matched temporal accuracy

Compare CPU and GPU accuracy-versus-runtime curves against a temporally refined
numerical reference on the same fixed mesh. The reference was generated on 48
ranks with full 24/48-rank field agreement; serial cross-checks are tracked separately. This is
a comparison of numerical solution error and cost for a fixed model and mesh;
it does not measure physiological model fidelity. Existing same-method batched
parity checks remain prerequisites, not substitutes for this comparison.

## Primary convergence question

For each fixed mesh, identify the numerical solution approached as outer deltaT
and ionic integration error are reduced. This temporal limit is mesh-specific;
wall-time convergence is not the objective. Activation time at fixed physical
locations is a primary observable, alongside voltage and ionic-state changes.
Record successive-refinement differences and uncertainty before declaring a
reference sufficiently refined. The current Euler sequence is
0.5 → 0.25 → 0.125 → 0.0625 → 0.03125 microseconds, with one ionic substep.
Further levels depend on the observed trend and declared accuracy target.

Separately refine RKF45 ODE tolerances at fixed outer deltaT. A tight adaptive
ODE solve does not establish convergence of the outer diffusion/coupling step.
Compare methods at common outer timesteps, and perform outer refinement for a
candidate method before treating it as a complete reference. Compare mesh
refinement only after checking that temporal error is small enough for the
observable being assessed. No reference is accepted merely because a run ends.

## Available implementation

Scalar `TWorld::solveODE` already calls `odeSolver().solve` independently for
each cell, retains the suggested per-cell step, and clamps it to the outer
interval. OpenFOAM v2412 supplies RKF45 with adaptive internal steps. Setting
`solver RKF45` on a compact batched model does not select RKF45: its separate
`batchedIntegrator` selects `euler` or `rushLarsen`. The adaptive CPU study must
select the scalar model and verify that the intended path actually executes.
The current batched Rush–Larsen implementation uses exponential updates for
eligible states and Euler fallback for other states. It is not a general
high-order or adaptively stepped method.

Source anchors:
- `src/ionicModels/TWorld/TWorld.C`: `solveODE`, `derivatives`.
- `src/ionicModels/ionicModel/batchedIonicModel.H`: integrator selection,
  `rushLarsenEnabledForState`, predictor and corrector updates.
- `src/ionicModels/TWorldBatched/TWorldBatched.C`: CUDA integrator dispatch.
- OpenFOAM v2412 `src/ODE/ODESolvers/RKF45` and `ODESolver/ODESolver.C`.

The recent Godunov/Euler performance tests use ionic Euler and the tutorial's
`backward` diffusion ddt scheme. Their 0.4 ms duration is insufficient to
characterize an entire action potential or a propagation experiment. New
accuracy cases must explicitly record the ionic method, diffusion ddt scheme,
implicit/explicit diffusion algorithm, coupling scheme and both time scales.

## Reference and convergence gate

The current user direction is to start the reference on 48 or 96 CPU MPI ranks
so reference generation does not wait for a full serial run. Use one thread
per rank, recorded reserved CPU bindings and no OpenMP cell parallelism.
Generate a separate reference on each identical mesh. Check a short serial
setup against the parallel result immediately, then longer decomposition
agreement as part of reference acceptance; the parallel candidate is not
silently certified by a short test. Full one-CPU references remain a later
cross-check where affordable. Start with Euler ionic updates at outer dt = 0.5e-6 s and
one ionic substep, then refine both outer and ionic dt to 0.25e-6 and 0.125e-6 s.
The initial 0.5 microsecond value is a candidate reference, not an accuracy
assertion. Continue refinement if reference differences are significant for
any eventual error budget; reserve a small fraction of that budget for reference
uncertainty. Stability/finite values alone do not certify a reference.

Cross-check with tightly stepped CPU Rush–Larsen, initially on the same parallel
allocation, refining it as well. If
methods do not converge toward the same trajectory on a fixed mesh, investigate
forcing, initial states, model constants, sampling and integration before timing
comparisons. Keep the same conductivity, boundaries, initial/prepaced state,
tissue/sex, model parameters and physical stimulus in every configuration.
The prior benchmark's 0.001500001 m stimulus upper bound prevents decomposition
boundary ambiguity; preserve it consistently here.

For the first study use Euler diffusion ddt with the existing implicit diffusion
solve and Godunov coupling for every method, making the Euler reference explicit
in the configuration. This does not mean fully explicit diffusion. Tighten and
check linear-solver tolerances so algebraic solve error is below the temporal
error budgets. The previous backward-diffusion timing results belong to a
different configuration and must not be used as matched-accuracy speedups.
A second study can keep backward diffusion fixed across all methods; changing
coupling/PDE order is a separately labeled later experiment.

## Two independent timestep controls

Outer dt controls voltage/diffusion updates, stimulus resolution and coupling.
Fixed ionic dt is outer dt divided by `batchedSubsteps`. The user's
integrationSteps is this number of fixed ODE substeps; the current dictionary
key is `batchedSubsteps`, not `integrationSteps`. Report both outer `deltaT`
and this count for Euler and Rush–Larsen, plus the resulting ODE dt in seconds.
RKF45 instead selects
internal steps inside each outer interval from absTol/relTol; it does not decide
the outer PDE/coupling dt. High ODE order alone does not make Godunov coupling
high order or remove its error. Measure the full coupled solution.

Sweep outer dt initially over 0.5, 1, 2, 4, 8, 16, 32 and 64 microseconds,
extending only where accuracy and stability permit. For fixed-step methods,
sweep substeps independently, beginning with 1, 2, 5 and 10. For adaptive CPU,
sweep explicit absTol/relTol pairs and retain actual work counts, rather than
assuming a chosen tolerance equals the full-solver solution error.
OpenFOAM's dictionary constructor currently accepts scalar absTol/relTol and
applies them to every state; state-dependent tolerances require implementation
work and must not be claimed as an existing dictionary feature.

Stimulus transitions must fall exactly on outer-step boundaries, or the runner
must split steps at those events for all methods. All comparisons end at the
same physical time and sample the same physical times, independent of dt.
Do not silently change a pulse duration or round the final time differently.

## Configurations and fair timing

Start on the existing 1,500- and 52,500-cell meshes. Use each model's own numerically checked
reference; compare TNNP, Bueno–Orovio, Gaur and TWorld separately. Stage the sweep
on the smaller mesh and carry passing/candidate boundary settings to the larger
mesh before broadening. State counts do not define an accuracy or cost ranking.

For each model compare:
1. CPU scalar RKF45, MPI ranks 1/24/48/96.
2. CPU batched Euler and Rush–Larsen, MPI ranks 1/24/48/96.
3. GPU batched Euler and Rush–Larsen, MPI ranks 1/24/48/96 sharing one physical GPU.

Let both CPU and GPU increase dt/substeps settings where the same measured error
budget permits. Do not compare coarsened CPU against GPU unnecessarily locked
to the previous 2 microsecond timestep. Report CPU and GPU winners within an
explicit resource budget: allocated CPU slots, physical/sibling topology,
actual binding, one GPU, MPS configuration and node load. Include 96 ranks
in the requested matrix, but verify the available allocation and the actual
active MPS client count before labeling a run as 96 simultaneous GPU clients.
Record any resource/client limit as an unsupported configuration instead of
silently replacing it with 48 ranks or presenting an oversubscribed CPU run as
a comparable reserved-slot run. Preserve serial versus
MPI numerical checks as well as reference accuracy checks.

Record total elapsed for the same physical interval, critical-rank ionic time,
diffusion time and typical-rank ionic time. Report setup/output separately and
use the same sampling/output schedule; do not discard the upstroke's cost when
it is part of the workload. Alternate paired run order, discard an initial pair
and retain at least three pairs for final selections. Preliminary accuracy
sweeps need not repeat timings before selecting viable settings.

Adaptive work instrumentation should count RHS evaluations and, where exposed,
accepted/rejected steps and step-size distributions per rank. The last suggested
per-cell step is not an accepted-step count. Exclude tracing/instrumented runs
from primary timings unless every compared configuration bears identical cost.

## Accuracy outputs and selection

Store common-time voltage traces at fixed physical probes and a small set of
common-time full fields. Compute voltage max/RMS error in mV, activation-time
error and spatial error. Add conduction velocity only once the wave reaches both
measurement sites; missing activation is a failure/missing observable, not zero
error. For a full-action-potential phase add APD and repolarization metrics.
Compare ionic current and calcium/other states using declared per-state scales;
do not collapse differently scaled concentrations, gates and voltage into one
unscaled maximum. Retain both signed timing differences and error distributions.

The identity of a configuration is model, mesh, backend, MPI ranks, outer
`deltaT`, ionic method, fixed substep count/ODE dt or adaptive absTol/relTol,
PDE/coupling scheme and resource allocation. Include these columns in every
winner table. A single fastest configuration applies to a declared interval
and error budget; time-local winners may differ and do not authorize runtime
backend/method switching without a separate validation.

Plot runtime versus measured error; report the fastest passing configuration
for several explicit error budgets. Thresholds are analysis choices that must
be declared, not optimized after seeing favorable timings. Reference refinement
must pass at each reported budget. Same-mesh comparisons measure temporal error;
mesh refinement and spatial accuracy are separate later gates.

First phase: an upstroke/propagation pilot with a common end time long enough
for the chosen probes to activate, confirmed from a scout run. A full-action-
potential study follows and may change the crossover because adaptive CPU work
varies between fast and slow portions of the trajectory. Do not launch a large
serial reference without estimating its runtime and storage from the scout.
Use probe sampling and sparse common-time snapshots instead of saving all fields
at every reference step. Prune generated fields only after exporting accuracy
metrics, reference uncertainty, hashes and profiles.

## Evolution over physical time

Use common physical-time bins independent of solver step count. Plot voltage
trajectories against the reference, voltage/state errors over time, cumulative
solver elapsed versus simulated time, and ionic/diffusion cost per bin. Include
upstroke, propagation and recovery when the selected horizon covers them.
Show paired timing variation, not only one favorable trace. Fixed Euler/RL
configurations display outer dt and ODE dt as constant values; RKF45 displays
measured accepted internal-step distributions (for example min/median/max or
quantiles) and accepted/rejected steps/RHS evaluations per physical-time bin.
Adaptive step statistics must distinguish cells and ranks; there is no single
RKF45 timestep shared by all cells. Record the ODE time unit and convert plotted
steps to seconds or explicitly labeled microseconds.

RKF45's returned suggested next step is insufficient to reconstruct its actual
accepted steps. Accepted/rejected-step tracing therefore requires an explicit
instrumentation path; until implemented, label those observables unavailable
and report only directly measured quantities. Use separate diagnostic runs for
detailed tracing and uninstrumented paired runs for primary timings. Define
sampling/event treatment and reference uncertainty identically for every curve.
Store compact counters, probes and sparse snapshots rather than all cell states
at every adaptive step.

## Status and next implementation

Reference candidates are now running; no matched-accuracy winner is established.
`setup/run_accuracy_reference.py` runs fixed-step CPU Euler/Rush–Larsen with
recorded MPI bindings, explicit Euler diffusion/Godunov settings, common-time
probes and compact snapshot/final-state exports. `setup/compare_accuracy_references.py`
characterizes refinement and cross-method differences without declaring an
accuracy budget satisfied. Both are under the GPU backend parity tutorial.
The existing performance pipeline hardcodes batched Euler and same-method
parity; it must not be relabeled as an accuracy/RKF45 pipeline. Build a separate
runner supporting scalar versus batched model mappings, integrator/tolerance
controls, common physical sampling and reference convergence. Establish the
pilot horizon and measured accuracy envelopes before final timing sweeps.
Only then increase mesh size or evaluate higher-order coupling schemes.

References:
- OpenFOAM RKF45: https://api.openfoam.com/2406/classFoam_1_1RKF45.html
- Numerical quadrature and operator splitting in cardiac electrophysiology:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC4519349/

## Running reference campaign — 2026-10-05

Evidence root:
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-accuracy-reference-20261005`.
48 ranks are used because 60 CPU slots were free; 96 would wait for resources.
Frozen library: previous TWorld fixed-power campaign's `lib-integer-powers`.
Job 10108 passes a 10 microsecond small-mesh setup check. Job 10110 passes the
matching one-rank check: maximum voltage difference 6.38e-16 V, final-state
maximum difference 6.11e-13 model units. This is setup/decomposition evidence
for a short interval, not full-reference temporal convergence.

Job 10109 runs TWorld for 10 ms on the existing 52,500- and 1,500-cell meshes:
Euler at outer/ionic dt 0.5, 0.25 and 0.125 microseconds (one substep), followed
by Rush–Larsen at 0.125 microseconds (one substep). CPU backend, implicit diffusion
with Euler ddt, Godunov coupling, unchanged forcing and tight linear tolerances.
Five fixed physical probes sample every 20 microseconds; sparse full fields
are written every 2 ms. Fields and final ionic states are exported to compressed
arrays before generated meshes/fields are pruned. Job 10111 depends on successful
completion and exports reference-refinement comparisons and compresses solver
logs. The 10 ms pilot may not reach every probe; missing activation is recorded.
No new mesh sizes, adaptive-method timings or full-action-potential claim are
introduced in this campaign. Other models/tests follow reference assessment.

## Spatial activation-time convergence extension

The user also requests a mesh-convergence floor for the same observable.
Keep the 20 × 3 × 1 mm domain, grading, equations, initial conditions, stimulus
and boundaries fixed. Use 175×75×1 → 350×150×1 → 700×300×1 (13,125 → 52,500 →
210,000 cells), halving both in-plane cell sizes uniformly. The existing
100×15×1 mesh remains a separate temporal study; it is not part of that
aspect-ratio-preserving spatial sequence.

The initial spatial pilot uses CPU TWorld Euler/Godunov at outer/ionic
0.125 microseconds, one substep, on 24 reserved ranks. This is a working dt,
not a certified temporal limit. Later halve dt on the relevant grids to separate
temporal error from spatial error before declaring a floor. Check decomposition
agreement for the repeated medium grid as well; MPI count is not the mesh
refinement variable. The pilot retains the same 10 ms physical interval.

Use `cellPoint`-interpolated Vm at identical physical probes, sampled every
5 microseconds. Determine activation from the first zero-volt crossing using
linear interpolation in physical time. Record activation times per probe,
successive-mesh changes, and missing crossings. Retain nearest-cell probes as
diagnostics, but do not interpret their different cell centres as the same
spatial location across meshes. Resampling the traces at 10/20 microseconds
quantifies sampling sensitivity; it is not a rigorous discretization-error bound.
Far-probe activation may require extending the horizon for every grid.

A practical floor is observable- and tolerance-specific: further time and mesh
refinement should change the chosen activation measure negligibly relative to
the declared target, with sampling/decomposition/algebraic errors also checked.
A plateau alone can reflect another error source. Record temporal and spatial
changes separately; do not claim a universal mesh or timestep floor from a
single pilot. Convergence thresholds are awaiting the user's selection.

## Durable live result ledgers and current jobs

Temporal/RKF45 evidence:
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-accuracy-reference-20261005`.
`STUDY_RESULTS.md`, `study-results.json`, `study-runs.csv`,
`study-convergence.csv`, `temporal-convergence.png` and
`activation-convergence.png` are refreshed when subsequent cases start/finish
and after analysis. They preserve run settings, status, physical-time errors,
activation changes, missing events and descriptive observed orders. Source/input
hashes, compact fields/states and profiles remain in each case. Atomic ledger
writes and a ledger lock prevent partial concurrent updates. Log compression
checks completed exports and uses a separate lock, leaving active logs intact.

As of the 2026-10-05 results review, all 16 temporal cases and all three
spatial grids completed, and the original comparison jobs finished. See
[checked results](GPU_EP_ACCURACY_STUDY_STATUS.md) for measured differences.
The finest Euler halving changes activation by 0.634/0.590 µs on large/small
meshes; a reference threshold remains unset. Tight/tighter RKF45 exported
voltage/current/activation results agree at outer 0.125 µs, which does not
certify outer-dt convergence.

Spatial evidence:
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005`.
`SPATIAL_RESULTS.md`, `spatial-results.json` and
`spatial-activation-convergence.png` retain the three-grid pilot. At x=3.05 mm,
mesh changes are 72.625 then 58.325 µs: no observed spatial floor. The full
medium-grid 24/48-rank field comparison passes existing parity tolerances.
Cell-centre stimulus selection changes effective forced volume with refinement;
see stimulus-discretization.json. Keep this discretization confound explicit.
A future source-aligned 280×120 → 560×240 → 1120×480 sequence preserves the
current in-plane cell aspect ratio and nominal box; it is not launched.

- 10120: 48-rank finest-grid Euler 0.0625 µs verification, completed.
- 10121: fixed-grid timestep/activation comparison, completed.

The finest-grid halving changes propagated-probe activation by 0.404062 µs,
versus a 58.3255 µs last mesh change. Full-field maximum Vm change is 0.472076 mV;
maximum activation change among commonly activated cells is 1.268183 µs, with six
activation-mask mismatches at 10 ms. This distinguishes local-probe sensitivity
from full-field accuracy. No universal floor or reference acceptance follows.
No study jobs remain queued. These checks used CPU execution and unchanged
equations. Return to accuracy-matched
CPU/single-GPU efficiency sweeps on a selected fixed mesh, including 96 ranks.
Full action potentials, far-probe arrivals and source-aligned spatial studies
remain separate follow-ups. Live ledgers, logs and Slurm remain authoritative.

## User-directed work/precision campaign (2026-10-05)

The user accepts the observed microsecond-scale activation sensitivity for
progressing with the accuracy/runtime/stability study. Additional mesh refinement
and a numerical threshold selection are not gates to measuring these curves.
Keep the core study on **350×150×1 = 52,500 cells**, a 20×3×1 mm slab, TWorld
93 states, 10 ms pilot, Godunov and implicit Euler diffusion. The 210k-cell
experiment is a separate spatial check, not the new default timing mesh.

Follow the old backup's
`/home/simao/cardiacFoAM_GPU_backup/tutorials/benchmarkGPU/BENCHMARK_ANALYSIS_2026-06-28.md`
structure: total, ionic, diffusion runtime plus activation error; vary outer dt
and ionic substeps independently. Its mesh was 200×30×70 = 420,000 cells on a
20×3×7 mm domain. Its old runtimes and inherited case outputs are not current
measurements. Use fresh cases and hashes.

Use the completed CPU Euler 0.03125 µs output as the practical fixed-mesh
reference and report its last-halving sensitivity (0.243232 mV field maximum,
0.633929 µs activation). Raw difference curves do not require another acceptance
question. All errors remain relative to this finite-step reference.

`benchmark_work_precision.py` provides:
- Existing-reference accuracy-versus-walltime report, immediately available.
- One-rank GPU/MPS scout verifying dispatch and finite exported states.
- 48-rank screening: outer dt 0.5/2/10/20 µs, CPU and one-GPU batched Euler/RL,
  1/5/10 substeps (48 combinations), plus four scalar CPU RKF45 cases with
  explicit absTol/relTol 1e-8/1e-6 (52 cases total).
- One-CPU Euler/RL 0.5 µs baselines started independently, permitting full serial
  decomposition comparison at a previously characterized fixed step.

Each completed case exports a table and plots of runtime versus activation/Vm
change, cumulative ionic/diffusion cost versus physical time, per-state errors,
activation-mask differences, source/input/library hashes and CPU affinity. CPU
and CUDA comparison explicitly permits backend differences, retaining physics,
mesh, PDE and library guards. Backend selection is checked on every GPU rank.
A private MPS service lets the MPI processes share one GPU; a benchmark lock and
GPU-process preflight guard concurrent use. It does not allocate multiple GPUs.

Record exact failures and continue independent configurations. Completed finite
saved outputs characterize stability over this 10 ms pilot; they are not proof
of full-action-potential stability. Larger timestep Euler/substep combinations
may fail and must remain in the table. Failed runs do not count as speedups.
Completed cases prune generated mesh/fields only after compact exports; solver
logs are compressed after the child has exited.

After screening, shortlist configurations across the measured accuracy/time
tradeoff, repeat timings and scale the relevant configurations to 1/24/48/96
MPI ranks. This second stage is required; do not relabel the screening as the
completed rank-scaling campaign. Extend the horizon for far-probe activation
and full-AP stability as separate phases. Other models follow with their own
references and configurations.

Launch checkpoint: the real GPU/private-MPS scout 10160 completed with verified
CUDA dispatch and finite exported fields/states. CPU serial baseline 10161 is
running. The 48-rank screen 10162 awaits node capacity. To use the available
single CPU/GPU capacity meanwhile, a separate `gpu-serial` phase runs Euler/RL
0.5 µs with one substep and 2/10/20 µs with 1/5/10 substeps (20 cases).
The 48-rank sweep depends on completion of that phase to serialize GPU use.
This adds actual one-rank GPU accuracy/time curves before the MPI sweep.

## Joint convergence and SBDF2 follow-up

The user requests a bounded temporal/spatial check and SBDF2, including scalar
adaptive RKF45. [Stopping rule and exact additional cases](GPU_EP_CONVERGENCE_STOPPING.md)
record the practical effort heuristic and the existing spatial/temporal evidence.
Stop further Euler reference refinement for activated pilot probes. Add 17 CPU
fixed-mesh cases, two selected SBDF2/RKF45 spatial grids, and six GPU SBDF2 cases,
with setup scouts and 12-hour job limits. Keep the original work/precision runs.
SBDF2 uses backward diffusion; actual combined order is measured, not assumed.
CPU/GPU ionic cost includes the extra current refresh. Source/equation code is
unchanged; only the study configuration and analysis runners are extended.

## User acceptance criterion and paper study design

The user defines convergence as ≤2% successive spatial change at small dt,
followed by ≤2% change on halving timestep. This supersedes the earlier
heuristic/budget discussion. [Measured pilot acceptance](/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005/ACTIVATION_2PCT_CONVERGENCE.md)
passes all three activated probes. Use 52,500 cells for the current activation
study; far probes/CV/APD remain outside that 10 ms acceptance scope.

[Paper study design](GPU_EP_PAPER_STUDY_DESIGN.md) separates fixed-substep,
fixed-ionic-dt and ODE-tolerance sweeps, specifies physical observables and
accuracy/stability/cost comparisons, and describes the required rank/model/
mesh extensions. The pending SBDF2 spatial job now includes one additional
finest-grid timestep-halving run, applying the same 2% rule. Existing CPU/GPU
accuracy reports also record relative activation changes and normalized Vm RMS.

## Activation and CV execution

The user now authorizes the propagation/CV study and asks for interpretation of
runtime results. [Exact protocol and current reasoning](GPU_EP_ACTIVATION_CV_STUDY.md)
set55ms, eight probes outside the stimulus, fitted and central-segment CV, and
the joint2% spatial/temporal gate. Low-step CPU RL reference uses0.5µs with
finest-grid0.25µs verification. New CPU24/GPU24 screens follow with22/16cases, including low-cost RL2µs/n1.
Keep the current pilot studies; label their conclusions as10ms activation-only.
No APD cases are launched. Normal source/install remain untouched.
