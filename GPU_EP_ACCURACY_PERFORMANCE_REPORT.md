# Electrophysiology accuracy, runtime and GPU execution report

Date: 2026-10-06. Checkout: `cardiacFoam-gpu-characterization`, branch
`GPU-electrophysiology-characterization`.

## Main finding and current choice

For the measured TWorld case, the fastest accepted configuration is **one GPU,
24 MPI ranks, Godunov coupling, Rush–Larsen, outer timestep 25 µs and four ionic
substeps of 6.25 µs**. It takes **41.75 s** to simulate 55 ms. Against the finest
completed spatial/time reference, maximum downstream activation error is
**0.0209 ms / 0.324%**, fitted CV error is **0.211%**, and the largest central
segment CV error is **0.283%**.

This is the best measured numerical operating point, not a demonstrated optimum
across all rank counts or backends. Matching CPU timings for the new winners,
repeated measurements and their 48/96-rank tests remain outstanding. Earlier
fixed-work tests found CPU/48 faster than GPU/48 on a different workload.

All authorized accuracy sweeps have completed. Nothing was running or queued
at the last checkpoint. There are **95 distinct execution configurations** in
this report: **39 pass**, **31 complete but exceed 2%**, and **25 fail with NaNs**.
These counts exclude convergence-reference cases and earlier calibration runs.
Repeated appearances of reused case paths are counted once.

## Keep the two studies separate

1. **Numerical accuracy/runtime:** freeze the implementation and equations;
   vary outer timestep, ionic substeps and coupling/integration methods. Find
   acceptable settings and their measured cost.
2. **Core implementation performance:** freeze the numerical workload; change
   kernels, transfers, submission, synchronization or host preparation. Verify
   parity and compare old/new implementations with matched resources.

Fewer timesteps or substeps can save substantial time, but that gain is not an
isolated GPU code speedup. Comparisons between CPU RKF45 and GPU Rush–Larsen
also change the numerical method. CPU/GPU same-settings comparisons and MPI
scaling experiments must be identified separately.

Electromechanics and active tension are outside this report. Physiological
model fidelity is also a different question: all new accuracy cases use the
TWorld model, not a comparison of TWorld against TNNP or Bueno–Orovio.

## Case, machine and numerical settings

| Item | Setting |
|---|---|
| Model | TWorld, 93 states; scalar CPU `TWorld` for RKF45, `TWorldcompactBatched` for fixed-step methods |
| Candidate mesh | 350 × 150 × 1 = 52,500 cells |
| Domain | 20 × 3 × 1 mm |
| Physical duration | 55 ms |
| GPU | One RTX 4000 Ada; private NVIDIA MPS for concurrent MPI clients |
| CPU | AMD EPYC 9684X; allocation-aware, recorded MPI affinity |
| New accuracy-study ranks | 24 for both CPU and GPU |
| Precision | Float64 |
| GPU library | `lib-integer-powers/libionicModels.so`, SHA256 `82085bc824061ef46e464d26bfb7397f9d7b59495c95925e0fab8c5ba14092f9` |
| CPU RKF45 controls | Adaptive internal ODE steps, absTol 1e-8 / relTol 1e-6 |
| Saved field times | 11, 22, 33, 44 and 55 ms |
| Primary activation probes | x = 5.05, 8.05, 10.05, 13.05, 16.05 and 18.05 mm |
| Diagnostic probes | x = 2.05 and 3.05 mm; excluded from acceptance at the user's request |
| CV fit | Linear fit of activation time versus x, over 5.05–16.05 mm |
| Segment CV checks | Four adjacent intervals within 5.05–16.05 mm |

The 55 ms horizon captures slab activation; it does not establish APD accuracy
or complete repolarization. A finite completed run is a stability observation
for this case and duration, not a universal stability guarantee.

## What is the converged reference?

The finest completed convergence case is **Godunov/Rush–Larsen, 210,000 cells,
outer and ionic timestep 0.25 µs**, on 24 MPI ranks and one GPU, over 55 ms.
Its case directory is `h2-halfdt`.

| Check | Maximum primary activation change | Fitted CV change | Maximum central segment change | Result |
|---|---:|---:|---:|---|
| 13,125 → 52,500 cells, 0.5 µs | 3.184% | 3.180% | 3.781% | Fail |
| 52,500 → 210,000 cells, 0.5 µs | 1.269% | 0.850% | 0.916% | Pass |
| 210,000 cells, 0.5 → 0.25 µs | 0.011% | 0.011% | 0.014% | Pass |

This satisfies the declared successive-refinement stopping rule for activation
and CV. It is not proof of the exact continuum solution or of convergence of
every model variable. Near-source discrepancies remain visible as diagnostics;
no additional near-source spatial refinement is part of the authorized scope.

Two comparison references must remain distinguishable:

- **Same-mesh comparator `h1`:** 52,500 cells, Godunov/Rush–Larsen, 0.5 µs.
  Historical live reports and frozen runners use this comparator. It helps
  isolate changes in temporal controls on the candidate mesh.
- **Finest reference `h2-halfdt`:** 210,000 cells, Godunov/Rush–Larsen, 0.25 µs.
  Final acceptance in this report compares physical probe quantities against
  this case, including spatial and temporal differences.

A candidate passing against `h1` can fail against `h2-halfdt`, or vice versa.
The full table below uses the finest reference. Original same-mesh errors are
retained; the simulations did not need to be repeated. Cross-mesh comparisons
use common physical probes, not direct comparison of unequal field arrays.

No fine CPU SBDF2/RKF45 replacement reference was launched. The finest existing
CPU SBDF2/RKF45 candidate has outer timestep 2 µs and the declared adaptive
tolerances; it was not independently certified as a reference by halving its dt.

## Why outer timestep and ionic timestep must be varied separately

For a fixed-step integrator, `ionic_dt = outer_dt / nSubsteps`. A larger outer
interval reduces diffusion solves and coupling/data-exchange frequency.
Increasing the ionic step reduces RHS evaluations and state updates.

The first outer-step study kept the ionic timestep at approximately 2 µs.
For outer 2/10/20 µs, that means 1/5/10 substeps. Over the same duration, ionic
substep count remains approximately constant while the outer update count falls.
That study measures the benefit and error of grouping ionic work into fewer
outer intervals. It does not demonstrate that the larger interval is accurate
simply because the ODE remains finely integrated.

The subsequent ionic sweeps reduce substeps at fixed outer intervals. Requested
ionic-step ceilings are rounded by `n = ceil(outer_dt / ceiling)`, so the actual
step must be reported. For example, outer 25 µs with an 8 µs ceiling uses four
steps of 6.25 µs; a 10 µs ceiling uses three steps of 8.333 µs.

RKF45 is different: internal ODE steps adapt within each outer interval. We vary
the outer timestep while keeping its explicit tolerances fixed. A placeholder
`n1` in old case names does not mean one fixed RKF45 step. GPU RKF45 was not run.

## Measured choices and error/runtime trends

The fastest accepted measured configurations in each family are:

| Backend / coupling / ionic method | Outer µs | Ionic substeps / step | Runtime s | Max AT ms | Max AT % | CV % | Max segment CV % |
|---|---:|---|---:|---:|---:|---:|---:|
| GPU / Godunov / Rush–Larsen | 25 | 4 / 6.25 µs | **41.75** | **0.0209** | **0.324** | **0.211** | **0.283** |
| GPU / Godunov / Euler | 50 | 13 / 3.846 µs | 45.25 | 0.3593 | 1.443 | 1.665 | 1.705 |
| GPU / SBDF2 / Euler | 10 | 5 / 2 µs | 156.88 | 0.3130 | 1.539 | 1.133 | 1.213 |
| GPU / SBDF2 / Rush–Larsen | 10 | 5 / 2 µs | 162.67 | 0.3934 | 1.843 | 1.454 | 1.535 |
| CPU / Godunov / RKF45 | 100 | Adaptive | 207.23 | 0.3380 | 1.358 | 1.689 | 1.814 |
| CPU / SBDF2 / RKF45 | 10 | Adaptive | 405.24 | 0.3146 | 1.541 | 1.141 | 1.219 |

For Godunov/Rush–Larsen at outer 25 µs, seven → four ionic substeps reduces
runtime **58.29 → 41.75 s**, a 28.4% reduction, while the reported quantities
remain accepted. At outer 40 µs, reducing 20 → 10 substeps reduces runtime
**84.88 → 49.84 s**, also retaining acceptance. Coarser ionic steps are therefore
a meaningful optimization variable, not only larger outer timesteps.

The resulting curves have four separate interpretations:

1. With an approximately fixed ionic step, runtime falls with increasing outer
   dt and then levels off as the remaining ionic work dominates the savings.
2. Refining ionic steps increases cost and can improve Euler accuracy, but does
   not remove outer-coupling error. At Godunov/Rush–Larsen outer 40 µs, changing
   ionic step 4 → 1 µs barely changes the measured error while greatly raising cost.
3. Finest-reference errors can be nonmonotone through spatial/temporal error
   cancellation. A smaller error at larger dt is not proof of better order.
4. Very large outer or ionic steps exceed the error threshold or cause NaNs.
   At outer 200 µs, Godunov's fitted CV error is small but activation error fails;
   accepting on CV alone would miss this failure.

[Trend figure PNG](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/ACCURACY_RUNTIME_TRENDS.png)
· [PDF](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/ACCURACY_RUNTIME_TRENDS.pdf).
The first three panels hold the fixed ionic step ceiling at 2 µs, or use adaptive
RKF45. The fourth includes all finite ionic-control settings. NaN configurations
are omitted from numeric plots and retained in the full table.

## Why SBDF2 is not currently the best accepted operating point

The implementation uses backward voltage differentiation with implicit diffusion,
explicit extrapolation of previous ionic currents, a linear voltage predictor
for ionic integration, and a current refresh after the voltage solve. At fixed
dt, current extrapolation is `2 I_n - I_(n-1)` after startup history is available.

Code evidence:
[voltage solve](src/electroModels/myocardiumModels/monodomainSolver/monodomainSolver.C),
[voltage predictor and advance](src/electroModels/electroDomains/myocardiumDomain/myocardiumDomain.C),
and [startup-history gates](src/electroModels/electroDomains/myocardiumDomain/myocardiumDomain.H).

Higher nominal order does not guarantee lower error at every larger timestep,
and second-order accuracy has not been established for this complete coupled
implementation with each ionic integrator. The explicit part can constrain
semi-implicit methods; this is a plausible contributor, not an established
root cause of these particular results. See the primary research on
[IMEX stability and SBDF limitations](https://arxiv.org/abs/1804.06900).

The measured evidence narrows the question:

- Against the same-mesh comparator, SBDF2/Euler at outer 2 µs has activation
  error 0.048%, compared with Godunov/Euler's 0.396%. Thus it does show lower
  small-step temporal discrepancy in that comparison.
- At SBDF2 outer 40 µs, refining the ionic timestep 2 → 1 µs leaves substantial
  error. CPU adaptive RKF45 also has large error at that outer interval. The
  result cannot be explained solely by GPU execution or a coarse Euler ODE step.
- Against the finest reference, medium-grid activation is already late:
  approximately +0.0814 ms at x=5.05 mm and +0.2393 ms at x=18.05 mm for `h1`.
  Increasing Godunov/Euler dt partly cancels this delay. In the checked SBDF2
  cases, increasing dt adds delay. This makes the finest-reference Godunov
  curve look better without establishing superior temporal order.
- CPU SBDF2/RKF45 is supported and tested. At the same outer 10 µs it is faster
  than CPU Godunov/RKF45: **405.24 versus 554.60 s**. Godunov's best measured
  accepted CPU operating point benefits from a larger outer interval.

A manufactured/same-mesh temporal-order check and an audit of predictor,
source-history, startup and stimulus treatment are still needed before making
claims about the general accuracy or stability of the SBDF2 implementation.
CPU workload or MPI rank count does not itself define a coupling's stability.

There is also a distinct performance question: the current-refresh hook calls
host state access and reevaluates current. The TWorld CUDA IO hook can download
states from device. This path should be profiled when returning to core GPU
work; its exact share of the runtime has not been isolated here. Numerical
error and this execution overhead must not be conflated.

## Fusion and earlier optimizations are already included

Subsequent core-work update: an opt-in Rush–Larsen fusion path has now been
implemented and tested separately. The accuracy tables here still describe
the original frozen build. See [the Rush–Larsen fusion report](TWORLD_GPU_RUSH_LARSEN_FUSION.md)
for matched before/after timings and diagnostic phases.


| Integrator | Current TWorld GPU path |
|---|---|
| Euler | Fused RHS/state advance; final fused RHS/current evaluation |
| Rush–Larsen | Separate RHS, state-update and final-current kernels |

For Godunov/Euler, five ionic substeps require six launches instead of twelve.
SBDF2 adds voltage-prediction and current-refresh work, so the six-launch count
must not be presented as the entire SBDF2 outer-step cost.

Both integrators use the same frozen optimized library. Constant residency,
previous RHS/support work and other validated changes were not discarded.
The approximately 9.5–10% TWorld integer-power/RHS optimization has its own
measured scope; it must not be confused with a Rush–Larsen fusion claim.
Rush–Larsen fusion was not implemented in the frozen accuracy-study path;
the subsequent opt-in implementation is documented separately.

Evidence: [Euler fusion](TWORLD_GPU_EULER_FUSION.md),
[integer powers](TWORLD_GPU_INTEGER_POWERS.md),
[RHS scheduling](TWORLD_GPU_RHS_SCHEDULING.md), and
[four-model calibration](GPU_IONIC_FOUR_MODEL_STUDY.md).

## Fastest versus slowest accepted timings

These are the fastest and slowest tested accepted points on the candidate mesh.
They exclude finer-mesh reference cases, which perform a different workload.
The ratio measures the combined benefit of numerical settings within a family;
it is not an isolated implementation speedup.

| Family | Slowest accepted setting | Time s | Fastest accepted setting | Time s | Ratio |
|---|---|---:|---|---:|---:|
| GPU Godunov/Euler | 2 µs / n1 | 231.73 | 50 µs / n13 | 45.25 | 5.12× |
| GPU Godunov/Rush–Larsen | 2 µs / n1 | 239.38 | 25 µs / n4 | 41.75 | 5.73× |
| GPU SBDF2/Euler | 2 µs / n1 | 501.24 | 10 µs / n5 | 156.88 | 3.20× |
| GPU SBDF2/Rush–Larsen | 2 µs / n1 | 511.24 | 10 µs / n5 | 162.67 | 3.14× |
| CPU Godunov/RKF45 | 2 µs / adaptive | 1228.39 | 100 µs / adaptive | 207.23 | 5.93× |
| CPU SBDF2/RKF45 | 2 µs / adaptive | 1277.48 | 10 µs / adaptive | 405.24 | 3.15× |

Across families, **1277.48 → 41.75 s = 30.60×**. This changes backend, method
and timestep. It is an accuracy-constrained operating-point comparison, not a
30.60× GPU kernel speedup. All timings are single measurements in this campaign.

## MPI and one-GPU scaling: what was actually measured

The current 55 ms accuracy campaign uses **24 MPI ranks**. New winners have
not yet been measured at 48 or 96 ranks.

An earlier repeated fixed-work study measured TWorld on the same 52,500-cell
mesh at 1/24/48 ranks, with Godunov/Euler, outer dt 2 µs, five substeps of
0.4 µs, and one GPU/private MPS. The reported metric is median maximum-rank
elapsed time over the final 100 updates of 200, excluding initialization and
the first half. It is not the 55 ms whole-run timing metric above.

| Ranks | CPU elapsed s | GPU elapsed s | CPU/GPU ratio | CPU ionic s | GPU ionic s |
|---:|---:|---:|---:|---:|---:|
| 1 | 60.9182 | 5.3360 | 11.42× | 57.3534 | 1.7605 |
| 24 | 2.9197 | 1.7541 | 1.66× | 2.6295 | 1.4508 |
| 48 | **1.6085** | 1.7980 | 0.895× | 1.3012 | 1.5060 |

At the highest tested rank count in this experiment, **CPU/48 is fastest**:
10.5% less elapsed time than GPU/48. GPU elapsed time changes little from
24 to 48 clients, while CPU execution continues to improve. This evidence is
specific to that workload/build/allocation; it does not determine the winner
for the new Godunov/Rush–Larsen settings.

Other completed measurements reinforce the need to distinguish resource effects:

- Corrected GPU block-size tests at 24/48 ranks showed small, overlapping elapsed
  differences; the 256-thread default was retained.
- A 16-rank control found private MPS faster than ordinary CUDA sharing:
  15.492 versus 4.917 s in its timing window, about 3.15×. This is a GPU-sharing
  comparison, not a CPU/GPU speedup.
- Integer-power optimization improved critical ionic time; the original 48-rank
  elapsed result was mixed. A separate 48-rank repeat found positive elapsed
  gains. Both are retained rather than selecting only favorable measurements.

Sources: [rank/model study](GPU_IONIC_FOUR_MODEL_STUDY.md),
[block and MPS studies](TWORLD_GPU_BLOCK_SIZE_STUDY.md),
[CPU-affinity correction](GPU_CPU_PLACEMENT_FIX.md),
[integer-power repeats](TWORLD_GPU_INTEGER_POWERS.md).
There is no 96-rank result for the new accuracy operating points.

## Completed run accounting and artifacts

| Stage | Job | New executions | Status |
|---|---:|---:|---|
| Initial GPU screen | 10259 | 12 | Complete |
| Initial CPU RKF45 screen | 10260 | 6 | Complete |
| GPU reduced-substep supplement | 10261 | 2 | Complete |
| First GPU outer-step boundary | 10263 | 10 | Complete |
| Selected matching CPU timing/parity | 10264 | 4 | Complete; all long parity checks passed |
| CPU RKF45 outer-step boundary | 10280 | 5 | Complete |
| Fine/coarse ionic controls near limits | 10282 | 12 | Complete |
| GPU outer steps through 1 ms | 10283 | 14 | Complete; 2 existing settings reused |
| Coarser ionic controls | 10284 | 30 | Complete; 6 existing settings reused |
| **Total** | | **95** | **39 accepted / 31 above criterion / 25 NaN** |

The selected CPU timings were chosen under the historical `h1` gate. Their
SBDF2 25 µs configurations do not pass the finest-reference gate. New matched
CPU timings must use the final accepted winners. Existing parity remains valid
for the tested settings even when those settings fail the accuracy criterion.

Study root:
`/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005`.

- [Full CSV](../cardiacFoam-runs/electrophysiology-activation-cv-20261005/FULL_ACCURACY_TABLE.csv).
- [Finest-reference comparison JSON](../cardiacFoam-runs/electrophysiology-activation-cv-20261005/finest-reference-comparison.json).
- [Convergence ledger](../cardiacFoam-runs/electrophysiology-activation-cv-20261005/propagation-convergence.json).
- [Original per-probe errors against h1](../cardiacFoam-runs/electrophysiology-activation-cv-20261005/activation-errors.csv).
- [Finest-reference per-probe error snapshot](../cardiacFoam-runs/electrophysiology-activation-cv-20261005/finest-reference-activation-errors.csv).
- [Job registry](../cardiacFoam-runs/electrophysiology-activation-cv-20261005/lean-jobs.json).

The per-probe CSV files were checkpoint exports and should be refreshed if a
complete final per-probe dataset is required. The complete 95-row numeric
summary below and its CSV were generated after all sweeps completed.
Frozen source manifests, metadata, result files and compressed logs retain
source/library hashes, rank bindings and backend evidence. Failed runs have no
fabricated zero error or successful walltime. No normal-install changes or
new production kernel changes were made by this accuracy campaign.

## Work still required

1. The selected 24-rank Godunov/Rush–Larsen winner now has a matched host run
   and full saved-output parity. It measured 78.559 s on host versus 41.622 s
   for unfused CUDA and 41.277 s for fused CUDA; see
   [the detailed matched report](TWORLD_GPU_RUSH_LARSEN_FUSION.md). Repeat the
   host timing in balanced order before treating the ratio as stable. A matched
   host timing for the accepted Godunov/Euler winner remains a separate question.
2. Higher-rank results exist but do not form one transferable scaling curve:
   the 52.5k/48-rank TWorld RL attempt had an anomalous diffusion/LDU slowdown,
   while a counterbalanced 210k 24/48-rank GPU-only run gave a 5.2% gain at 48.
   There is still no 96-rank result for the new accuracy operating points. Keep
   mesh size fixed when comparing rank counts and record affinity/MPS evidence.
3. Audit SBDF2's observed temporal order and coupling predictions before a
   paper claims superiority or inferiority of a numerical method.
4. Existing 24-rank TWorld/RL profiling and CUDA timeline work already split
   host preparation, submission, wait and current copy. Repeat profiling only
   for a changed path or a question the retained traces cannot answer. Any code
   change must preserve parity; numerical changes require an explicit accuracy
   check. Rush–Larsen fusion remains opt-in because its measured end-to-end gain
   over unfused CUDA was small and mixed.

The practical accepted point remains GPU/24 Godunov/Rush–Larsen 25 µs/n4. The
matched case establishes a workload-specific GPU speedup; it does not establish
a universal backend/rank-count winner or a multi-GPU scaling result.

## Full measured configuration table

All rows below use the finest-reference definition above. `n` denotes ionic
substeps; actual ionic dt is outer dt/n. RKF45 internal steps are adaptive.
`AT ms` and `AT %` are maxima taken separately over primary probes, so they
need not occur at the same location. `SegCV %` is the largest of four required
central segment errors. A row can fail through one quantity even when the
other quantities are below 2%. `NaN` denotes an observed nonfinite failure,
not an error percentage.

### GPU / godunov / euler

| Outer µs | n | Ionic µs | Wall s | AT ms | AT % | CV % | SegCV % | Result |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 1 | 2.000 | 231.73 | 0.140 | 0.882 | 0.437 | 0.515 | Pass |
| 10 | 5 | 2.000 | 100.85 | 0.051 | 0.549 | 0.072 | 0.144 | Pass |
| 20 | 2 | 10.000 | — | — | — | — | — | NaN |
| 20 | 3 | 6.667 | 41.31 | 0.444 | 1.983 | 2.160 | 2.727 | >2% |
| 20 | 5 | 4.000 | 54.56 | 0.134 | 0.539 | 0.693 | 0.771 | Pass |
| 20 | 10 | 2.000 | 85.22 | 0.051 | 0.204 | 0.348 | 0.429 | Pass |
| 25 | 3 | 8.333 | — | — | — | — | — | NaN |
| 25 | 4 | 6.250 | 38.73 | 0.393 | 1.598 | 1.978 | 2.143 | >2% |
| 25 | 7 | 3.571 | 53.49 | 0.162 | 0.651 | 0.813 | 0.891 | Pass |
| 40 | 4 | 10.000 | — | — | — | — | — | NaN |
| 40 | 5 | 8.000 | — | — | — | — | — | NaN |
| 40 | 10 | 4.000 | 45.60 | 0.300 | 1.206 | 1.408 | 1.473 | Pass |
| 40 | 20 | 2.000 | 76.09 | 0.219 | 0.878 | 1.060 | 1.130 | Pass |
| 40 | 40 | 1.000 | 135.16 | 0.178 | 0.714 | 0.891 | 0.934 | Pass |
| 50 | 13 | 3.846 | 45.25 | 0.359 | 1.443 | 1.665 | 1.705 | Pass |
| 50 | 25 | 2.000 | 74.34 | 0.284 | 1.140 | 1.351 | 1.400 | Pass |
| 50 | 50 | 1.000 | 133.13 | 0.245 | 0.984 | 1.188 | 1.255 | Pass |
| 100 | 50 | 2.000 | 70.27 | 0.413 | 1.658 | 2.008 | 2.126 | >2% |
| 200 | 100 | 2.000 | 67.72 | 0.225 | 2.345 | 0.478 | 0.828 | >2% |
| 500 | 250 | 2.000 | — | — | — | — | — | NaN |
| 1000 | 500 | 2.000 | — | — | — | — | — | NaN |

### GPU / sbdf2 / euler

| Outer µs | n | Ionic µs | Wall s | AT ms | AT % | CV % | SegCV % | Result |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 1 | 2.000 | 501.24 | 0.250 | 1.305 | 0.881 | 0.959 | Pass |
| 10 | 5 | 2.000 | 156.88 | 0.313 | 1.539 | 1.133 | 1.213 | Pass |
| 20 | 2 | 10.000 | — | — | — | — | — | NaN |
| 20 | 3 | 6.667 | — | — | — | — | — | NaN |
| 20 | 5 | 4.000 | 79.77 | 0.489 | 2.200 | 1.834 | 1.938 | >2% |
| 20 | 10 | 2.000 | 112.13 | 0.495 | 2.220 | 1.859 | 1.962 | >2% |
| 25 | 3 | 8.333 | — | — | — | — | — | NaN |
| 25 | 4 | 6.250 | — | — | — | — | — | NaN |
| 25 | 7 | 3.571 | 75.17 | 0.613 | 2.667 | 2.322 | 2.429 | >2% |
| 25 | 13 | 1.923 | 105.11 | 0.620 | 2.689 | 2.349 | 2.456 | >2% |
| 40 | 4 | 10.000 | — | — | — | — | — | NaN |
| 40 | 5 | 8.000 | — | — | — | — | — | NaN |
| 40 | 10 | 4.000 | 59.61 | 1.070 | 4.397 | 4.077 | 4.192 | >2% |
| 40 | 20 | 2.000 | 89.59 | 1.082 | 4.435 | 4.126 | 4.244 | >2% |
| 40 | 40 | 1.000 | 149.12 | 1.089 | 4.457 | 4.149 | 4.270 | >2% |
| 100 | 50 | 2.000 | 74.67 | 3.432 | 13.786 | 12.190 | 12.361 | >2% |
| 200 | 100 | 2.000 | — | — | — | — | — | NaN |
| 500 | 250 | 2.000 | — | — | — | — | — | NaN |
| 1000 | 500 | 2.000 | — | — | — | — | — | NaN |

### GPU / godunov / rushLarsen

| Outer µs | n | Ionic µs | Wall s | AT ms | AT % | CV % | SegCV % | Result |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 1 | 2.000 | 239.38 | 0.222 | 1.191 | 0.768 | 0.842 | Pass |
| 10 | 5 | 2.000 | 111.96 | 0.132 | 0.858 | 0.406 | 0.474 | Pass |
| 20 | 2 | 10.000 | — | — | — | — | — | NaN |
| 20 | 3 | 6.667 | 43.37 | 0.033 | 0.484 | 0.016 | 0.098 | Pass |
| 20 | 5 | 4.000 | 58.99 | 0.033 | 0.485 | 0.015 | 0.096 | Pass |
| 20 | 10 | 2.000 | 93.93 | 0.034 | 0.486 | 0.014 | 0.095 | Pass |
| 25 | 3 | 8.333 | — | — | — | — | — | NaN |
| 25 | 4 | 6.250 | 41.75 | 0.021 | 0.324 | 0.211 | 0.283 | Pass |
| 25 | 7 | 3.571 | 58.29 | 0.021 | 0.325 | 0.209 | 0.281 | Pass |
| 40 | 4 | 10.000 | — | — | — | — | — | NaN |
| 40 | 5 | 8.000 | — | — | — | — | — | NaN |
| 40 | 10 | 4.000 | 49.84 | 0.139 | 0.557 | 0.732 | 0.806 | Pass |
| 40 | 20 | 2.000 | 84.88 | 0.139 | 0.556 | 0.731 | 0.805 | Pass |
| 40 | 40 | 1.000 | 153.33 | 0.138 | 0.556 | 0.730 | 0.804 | Pass |
| 50 | 13 | 3.846 | 49.57 | 0.205 | 0.825 | 1.014 | 1.072 | Pass |
| 50 | 25 | 2.000 | 83.26 | 0.205 | 0.824 | 1.013 | 1.071 | Pass |
| 50 | 50 | 1.000 | 151.25 | 0.205 | 0.823 | 1.013 | 1.071 | Pass |
| 100 | 50 | 2.000 | 79.34 | 0.338 | 1.359 | 1.690 | 1.815 | Pass |
| 200 | 100 | 2.000 | 76.62 | 0.270 | 2.543 | 0.609 | 0.979 | >2% |
| 500 | 250 | 2.000 | 75.43 | 4.536 | 19.931 | 15.147 | 16.025 | >2% |
| 1000 | 500 | 2.000 | 75.02 | 12.401 | 53.774 | 32.865 | 33.607 | >2% |

### GPU / sbdf2 / rushLarsen

| Outer µs | n | Ionic µs | Wall s | AT ms | AT % | CV % | SegCV % | Result |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 1 | 2.000 | 511.24 | 0.332 | 1.612 | 1.208 | 1.276 | Pass |
| 10 | 5 | 2.000 | 162.67 | 0.393 | 1.843 | 1.454 | 1.535 | Pass |
| 20 | 2 | 10.000 | — | — | — | — | — | NaN |
| 20 | 3 | 6.667 | 70.71 | 0.745 | 3.173 | 2.835 | 2.943 | >2% |
| 20 | 5 | 4.000 | 84.09 | 0.647 | 2.797 | 2.452 | 2.559 | >2% |
| 20 | 10 | 2.000 | 120.66 | 0.574 | 2.517 | 2.168 | 2.268 | >2% |
| 25 | 3 | 8.333 | — | — | — | — | — | NaN |
| 25 | 4 | 6.250 | 62.86 | 0.847 | 3.548 | 3.226 | 3.346 | >2% |
| 25 | 7 | 3.571 | 78.92 | 0.752 | 3.183 | 2.864 | 2.988 | >2% |
| 25 | 13 | 1.923 | 113.08 | 0.694 | 2.970 | 2.639 | 2.751 | >2% |
| 40 | 4 | 10.000 | — | — | — | — | — | NaN |
| 40 | 5 | 8.000 | — | — | — | — | — | NaN |
| 40 | 10 | 4.000 | 61.95 | 1.218 | 4.968 | 4.628 | 4.741 | >2% |
| 40 | 20 | 2.000 | 97.15 | 1.156 | 4.731 | 4.394 | 4.503 | >2% |
| 40 | 40 | 1.000 | 163.65 | 1.125 | 4.604 | 4.288 | 4.411 | >2% |
| 100 | 50 | 2.000 | 82.48 | 3.484 | 13.995 | 12.366 | 12.475 | >2% |
| 200 | 100 | 2.000 | 77.74 | 7.079 | 28.434 | 22.304 | 22.479 | >2% |
| 500 | 250 | 2.000 | — | — | — | — | — | NaN |
| 1000 | 500 | 2.000 | — | — | — | — | — | NaN |

### CPU / godunov / RKF45

| Outer µs | n | Ionic µs | Wall s | AT ms | AT % | CV % | SegCV % | Result |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | adaptive | adaptive | 1228.39 | 0.222 | 1.192 | 0.769 | 0.843 | Pass |
| 10 | adaptive | adaptive | 554.60 | 0.133 | 0.859 | 0.407 | 0.475 | Pass |
| 20 | adaptive | adaptive | 407.14 | 0.034 | 0.487 | 0.013 | 0.094 | Pass |
| 40 | adaptive | adaptive | 289.99 | 0.138 | 0.555 | 0.730 | 0.803 | Pass |
| 50 | adaptive | adaptive | 273.71 | 0.205 | 0.823 | 1.012 | 1.070 | Pass |
| 100 | adaptive | adaptive | 207.23 | 0.338 | 1.358 | 1.689 | 1.814 | Pass |

### CPU / sbdf2 / RKF45

| Outer µs | n | Ionic µs | Wall s | AT ms | AT % | CV % | SegCV % | Result |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | adaptive | adaptive | 1277.48 | 0.248 | 1.292 | 0.875 | 0.949 | Pass |
| 10 | adaptive | adaptive | 405.24 | 0.315 | 1.541 | 1.141 | 1.219 | Pass |
| 20 | adaptive | adaptive | 329.03 | 0.501 | 2.239 | 1.883 | 1.984 | >2% |
| 25 | adaptive | adaptive | 282.56 | 0.627 | 2.713 | 2.378 | 2.489 | >2% |
| 40 | adaptive | adaptive | 257.42 | 1.095 | 4.479 | 4.172 | 4.295 | >2% |

### CPU / godunov / euler

| Outer µs | n | Ionic µs | Wall s | AT ms | AT % | CV % | SegCV % | Result |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 20 | 5 | 4.000 | 103.04 | 0.134 | 0.539 | 0.693 | 0.771 | Pass |

### CPU / sbdf2 / euler

| Outer µs | n | Ionic µs | Wall s | AT ms | AT % | CV % | SegCV % | Result |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 25 | 13 | 1.923 | 186.81 | 0.620 | 2.689 | 2.349 | 2.456 | >2% |

### CPU / godunov / rushLarsen

| Outer µs | n | Ionic µs | Wall s | AT ms | AT % | CV % | SegCV % | Result |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 20 | 5 | 4.000 | 123.84 | 0.033 | 0.485 | 0.015 | 0.096 | Pass |

### CPU / sbdf2 / rushLarsen

| Outer µs | n | Ionic µs | Wall s | AT ms | AT % | CV % | SegCV % | Result |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 25 | 13 | 1.923 | 233.34 | 0.694 | 2.970 | 2.639 | 2.751 | >2% |

