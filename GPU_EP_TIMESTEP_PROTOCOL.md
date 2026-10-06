> Scope update requested by the user: near-stimulus spatial convergence is
> diagnostic only. The 2% acceptance gate applies to downstream activation at
> 5.05–18.05 mm and fitted/central-segment CV. Keep both near-source probes and
> their measured discrepancies in the data, but do not block this study on them.
> Finish the existing half-step record, collect accuracy/runtime results, then
> return to GPU implementation development; no further near-source refinement.

# The timestep protocol — what we are actually trying to find

The completed kernel/fusion/MPI work provides the optimized implementation.
The new experiment finds **how far outer dt can increase while activation
and CV remain within 2%**, and the measured runtime at those accepted settings.
The earlier 2/10/20 µs sweep is a starting screen, not the completed boundary.

## 1. Establish a reference once

At small dt, refine the mesh and require ≤2% change in activation and CV.
Then halve dt on the fine grid and require ≤2% again. Use CPU/GPU parity to
perform this once on the quicker backend. The running 55 ms reference sequence
covers 13k/52k/210k cells at RL 0.5 µs, then fine 0.25 µs. Do not repeat old GPU
optimization tests. Required events must occur at all eight downstream probes.


## Keep RKF45 ODE adaptation separate from the outer timestep

The RKF45 ODE step is already adaptive per cell over physical time. Do not
prescribe or sweep a fixed internal ODE dt/substep count for scalar RKF45.
Its per-cell suggested step is reused and clipped to the current outer interval
before `odeSolver().solve(tStart,tEnd,states,step)`; adaptation remains active.

The CPU tests vary **outer PDE/coupling deltaT** for both **Godunov+RKF45** and
**SBDF2+RKF45**, holding absTol=1e-8 andrelTol=1e-6 explicit. A larger outer
interval allows the adaptive solver to choose its own internal steps while
reducing PDE/coupling updates. Measure whether activation/CV remain≤2%.
SBDF2 is the outer coupling/discretization,not an ODE integrator or a switch
that disables RKF45 adaptation.

GPU Euler/RL are separate fixed-substep methods. Theirsubstepcount can change
between outer-dt test runs to bound ionicdt;it does not adapt within a run.
The result-dependent outer-dt search is not GPU RKF45 or adaptive GPU ODEs.
For scalar RKF45,the runner removes batchedIntegrator/Substeps and exports
substeps=null,ode_dt_seconds=null,ode_step_control=adaptive. A placeholder n1
in older configuration tuple/case labels does not impose one RKF45 step.

## 2. Increase the outer timestep

For every Godunov/SBDF2 and Euler/RL combination, start from accepted results
at 2, 10 and 20 µs. If 20 µs passes, test **40 → 100 → 200 → 500 → 1000 µs**,
stopping at the first rejected step. The sequence keeps the 2 ms stimulus
transition, 11 ms snapshots and 55 ms end time aligned; it is chosen for this
case, not a universal dt ladder.

Keep fixed-step ionic dt at most 2 µs: substeps = ceil(outer dt / 2 µs).
Main ladder points use exactly 2 µs. Intermediate points can be slightly finer;
record the actual ionic dt. RKF45 instead uses fixed explicit tolerances and
selects internal steps; it needs an independent CPU outer-step search.

Pass requires completed finite propagation, all required activation events,
and ≤2% reference differences in activation latencies, fitted central CV and
central segment CVs. A larger outer dt is not accepted merely because it runs.
Infrastructure/export failures are not classified as numerical instability.

## 3. Refine the pass/fail bracket

After the first rejected timestep, test one compatible intermediate step:
12.5, 25, 50, 125 or 250 µs as appropriate. Reuse already measured points;
do not rerun the starting screen. Report the largest tested accepted dt and
the first tested rejected dt. If the configured 1 ms ceiling passes, state
that no failure was found through that ceiling. Do not claim a mathematical
maximum or assume errors must be monotone beyond the tested interval.

If no initial point passes, investigate a smaller dt before searching upward.
Tighten ionic controls only when they limit acceptance, keeping outer/coupling
and ODE error distinguishable. The extra 20 µs / five-substep candidates are
an economic ionic-control refinement, not a replacement for the outer search.

## 4. Compare times at accepted accuracy

Among all tested accepted settings, identify the lowest measured walltime.
The largest accepted dt and the fastest configuration need not be identical.
Inherit fixed-method accuracy across verified CPU/GPU parity, then time only
competitive matching CPU settings; RKF45 retains its independent accuracy.
Repeat shortlisted timings and later scale selected settings to 1/24/48/96.
Same-settings GPU speedup and time saved by changing numerical settings remain
separate results.

Larger dt requires coarser available Vm sampling. Use native macro-step-aligned
samples for activation/CV and include this measurement effect in the reported
error. Vm/current trace diagnostics compare only shared physical times with
reference traces, without interpolating missing solver updates. Keep sampling
sensitivity and missing events explicit. Full fields share the same snapshots.

## Automatic execution

`find_timestep_boundary.py` consumes accepted existing results, tests only new
outer steps, stops/refines at a rejection, and appends its records to the
backend accuracy report. GPU search follows the main GPU and two-candidate
supplement; CPU RKF45 search follows its six-case screen. Selected CPU timings
must wait for the GPU search, so they include faster larger-dt candidates.

Current reference convergence is still running. No complete 55 ms timestep
boundary or fastest accepted configuration is known yet. The 10 ms timings
are provisional screening, not the final answer to this protocol.

## Higher outer steps and ionic controls — 2026-10-06

The initial GPU (12), GPU supplement (2), GPU boundary (10), initial CPU RKF45
(6), and selected matched CPU timing (4) cases have completed. GPU numerical
rejections are finite completed runs outside the 2% activation/CV gate.

| Coupling / GPU ionic method | Largest tested accepted outer dt | Next tested rejection |
|---|---:|---:|
| Godunov / Euler | 40 µs | 50 µs |
| Godunov / Rush–Larsen | 50 µs | 100 µs |
| SBDF2 / Euler | 25 µs | 40 µs |
| SBDF2 / Rush–Larsen | 25 µs | 40 µs |

These bounds use approximately 2 µs ionic steps, on TWorld / 52,500 cells / 55 ms.
The SBDF2 results do not support assuming that a nominal higher-order outer
scheme always permits a larger dt with these ionic integrations. Finer ionic
controls are the next diagnostic; retain all rejected points and sampling checks.

Fastest accepted measured GPU configurations remain Godunov 20 µs / 5 substeps
(ionic 4 µs): Euler 54.56 s, Rush–Larsen 58.99 s. Larger outer dt with many more
ionic substeps is not automatically faster. Matching CPU timings: Euler 103.04 s,
Rush–Larsen 123.84 s; verify long parity evidence before final reporting.

CPU RKF45 boundary job 10280 is running at 24 ranks; it increases outer dt
with adaptive internal ODE steps and fixed absTol=1e-8 / relTol=1e-6.
New GPU accuracy job 10282 has been submitted at 24 ranks / one GPU / private MPS,
using immutable snapshot f14f927b and unchanged production binaries.
It contains 12 new cases: Godunov outer 40/50 µs and SBDF2 outer 40 µs,
each with Euler/Rush–Larsen and ionic-step ceilings 1/4 µs. Reuse the completed
2 µs controls. Actual ionic dt is outer dt / ceil(outer dt / requested ceiling).
Separate output directory: ionic-controls. No concurrent writer to old GPU reports.

This is accuracy study work. Compare error and cost at fixed outer dt to isolate
ionic-control effects. Core implementation development remains a separate study
with frozen numerical settings and old/new code parity.

## User-requested continuation beyond rejection — 2026-10-06

Continue outer dt even after crossing 2% to characterize error/stability curves.
GPU job 10283 queued after ionic-control job 10282, at 24 MPI / one GPU, immutable
snapshot 2d7b74b9. Godunov/SBDF2 × Euler/Rush–Larsen at outer 100/200/500/1000 µs,
with ionic dt fixed at 2 µs (50/100/250/500 substeps). Reuse the two completed
Godunov 100 µs cases: 14 new cases. Separate high-outer output. Accuracy rejections
and nonfinite numerical failures are recorded without stopping later configurations;
unclassified infrastructure failures stop the job for investigation.
CPU RKF45 job 10280 retains its existing boundary protocol; GPU high-outer
extension is independent. The core implementation/binaries remain frozen.

Activation errors now exported per probe to activation-errors.csv in the study
root: reference/candidate times in ms, signed error in ms and absolute relative
error. x≥5.05 mm is primary; near-source points remain diagnostic. This export
covers completed main/supplement/boundary GPU records at this check.

At outer40 µs, approximately2 µs ionic step: Godunov Euler max downstream AT
error0.4578 ms (1.821%), RL0.3778 ms (1.503%); SBDF2 Euler0.8432 ms (3.355%),
RL0.9167 ms (3.647%). At100 µs Godunov Euler0.6521 ms (2.595%), RL0.5776 ms
(2.298%). Relative and absolute maxima are computed separately over primary
probes. Report CV/segment gates independently; AT alone does not define acceptance.
