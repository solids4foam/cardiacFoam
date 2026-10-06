> Current scope, explicitly requested by the user: exclude near-stimulus
> spatial convergence from acceptance. Retain the 2.05/3.05 mm values as
> diagnostics; require 2% for activation at 5.05–18.05 mm and central CV.
> Take the accuracy/runtime results, then return to GPU implementation work.
> Earlier strict-all-probe statements below are historical and superseded.

# Current accuracy-study status

Checked **2026-10-06 13:39:50 IST (12:39:50 UTC)**. Latest progress section supersedes earlier snapshots.

The GPU implementation is already optimized and characterized. Reuse
[the completed-work index](GPU_EP_HANDOFF.md); the current study measures
numerical accuracy and useful timestep, not another fusion/MPS benchmark.

Two separate outputs are required: (1) CPU/GPU speedup at identical numerical
settings/resources, and (2) accuracy versus runtime and physical-time evolution
as dt/integration settings change, retaining 2% activation/CV acceptance.
Do not combine algorithmic timestep savings with an isolated GPU speedup claim.

## Completed and retained

- Fusion, constant residency, allocation-aware MPI/MPS, block-size/model/batch
  calibration, load scheduling and RHS arithmetic optimizations.
- Sixteen CPU temporal-reference cases and the three-grid local spatial pilot.
  Three activated 10 ms probes meet the user's 2% mesh/time rule; far arrival
  and CV remain unmeasured in that window.
- GPU serial screen 10163: all 20 attempts processed; 16 finite completions,
  four 10/20 µs one-substep cases produced nonfinite Vm and aborted. Evidence
  is retained. A shared launcher edit caused a shell error after measurements;
  MPS shutdown was verified. New jobs use frozen code/templates/launchers.
- Serial CPU Euler 0.5 µs finished: **6210.939 s**. Matching GPU case: **722.487 s**.
  Full saved field/state parity passes; single-run total-runtime ratio **8.5966×**.
  This is the same 52,500-cell/one-rank/Godunov/Euler/one-substep/10 ms setup,
  not an accuracy-constrained or 55 ms CV comparison.
  [Matched evidence](/home/simao/cardiacFoam-runs/electrophysiology-work-precision-20261005/serial-euler-matched-backend-result.json).
- CPU serial job **10161 completed both cases**. RL CPU **6678.802 s** versus
  GPU **789.734 s**, full saved field/state parity passes: **8.4570×** single-run
  same-settings total-runtime ratio. Both controls are 10 ms, not 55 ms CV results.

## Removed redundant pending work

10162/10166/10167/10168: overlapping 10 ms screens/spatial extension.
10171–10176: replaced pending CPU-reference/full-CPU-and-GPU product.
All were cancelled while pending; no active calculation was interrupted.
Historical submitted wrappers remain in evidence; do not relaunch them.

## Current lean workflow

1. Five paired 4 ms CPU/GPU checks, 24 ranks, upstroke/stimulus switching.
   Verify the reference RL method and Godunov/SBDF2 Euler/RL at the largest
   planned outer step. Same-method parity permits shared accuracy results.
2. Choose the quicker equal-allocation reference prefix backend; generate
   55 ms spatial/time references on it, 24 ranks. Use RL 0.5 µs on 13k/52k/210k,
   then finest 0.25 µs. Require 2% activation and central CV convergence.
3. Twelve GPU fixed-method accuracy cases, not a duplicate CPU/GPU matrix:
   both couplings/methods, outer 2/10/20 µs, substeps 1/5/10 (ionic dt 2 µs).
4. Six CPU RKF45 cases. It is a different integrator and needs independent
   accuracy against the accepted reference.
5. Time only the fastest accepted fixed setting per coupling/integrator on CPU
   (at most four), and verify long CPU/GPU parity for those selected cases.

Reference/candidate acceptance fails on missing events or unmet 2% criteria.
Repeat or scale only competitive accepted settings afterward, including 96 MPI.
The one physical GPU/private MPS setup is reused, with sequential GPU stages.
No APD or new kernel work is launched.

[Protocol](GPU_EP_ACTIVATION_CV_STUDY.md), [plan](GPU_EP_MATCHED_ACCURACY_PLAN.md),
[live convergence ledger](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/PROPAGATION_RESULTS.md).
## Failure diagnosed and repaired

Parity10177's GPU solver reached End, but export was blocked by my incorrect
requirement for a CUDA announcement from every MPI rank. OpenFOAM Info is
master-only. This was a verification failure, not solver divergence or a failed
CPU/GPU parity comparison. All24rank PIDs were observed together in the saved
MPS client log. GPU export recovered from complete fields without rerunning;
firstCPU/GPU pair passes established field/state tolerances.

The recoveredGPU upstroke timing is rounded solverClockTime(69s), clearly
labeled because the original subprocess timer was lost on the verification
exception. Do not treat that recovered prefix as an exact speedup measurement.
Future cases persist the timer before verification and snapshot backend proof.

Newparity10240 resumes the existing pair; only four remaining pairs run. The
launcher now explicitly accepts parityresume. It uses frozen4169eac2; downstream
jobs use frozenaeddf61f with corrected MPS PID verification. Oldsnapshot14985b65
remains untouched. Cancelled olddependent jobs were replaced; the first new
reference dependency points to10240, eliminating DependencyNeverSatisfied.

| Job | Role | State at this check |
|---|---|---|
|10240|Resume focused parity|**running in dev; two of five pairs passed**|
|10233|13,125-cell reference|pending10240|
|10234|52,500-cell reference|pending10233|
|10235|210,000-cell reference|pending10234|
|10236|Finest-grid timestep halving|pending10235|
|10237|GPU fixed-method accuracy,12cases|pending10236/referenceacceptance|
|10238|CPU RKF45 accuracy,6cases|pending10236/referenceacceptance|
|10239|Selected CPU timings/longparity,≤4cases|pending10237|

**Parity job 10240 is running.** Slurm/export evidence is authoritative. The reference/convergence sequence has not yet started; no55ms
CV result is available.

## Explicit run list for the two objectives

| Objective | Submitted jobs | Required result |
|---|---|---|
| 1. CPU/GPU acceleration at identical settings | 10240 validates parity; 10237 measures GPU configurations; 10239 times selected matching CPU configurations | Total and ionic-phase CPU/GPU time ratios, with matching settings and resources |
| 2. Accuracy versus runtime, maintaining accuracy over the common duration | 10233–10236 establish the activation/CV reference; 10237 measures fixed-method GPU accuracy; 10238 measures independent CPU RKF45 accuracy | Activation/CV errors and cost versus timestep, plus errors/cumulative cost over physical time; retain ≤2% accepted configurations |

Both objectives remain submitted under the repaired job graph. The parity
resume is running in dev. The serialCPU control completed. Paired
repetitions/rank extensions remain later selections, not already-running jobs.

## What the new data mean

At 2 µs, GPU RL with one substep costs 223 s versus Euler's 221 s, with 4.49×
less activation difference. Five RL substeps cost 27% more for only 0.81% less
activation difference. This guides cheaper numerical controls; CV/55 ms
acceptance is still needed. Serial diffusion dominance and the ionic bottleneck
at higher MPI decomposition were already established, not rediscovered here.

## Exact resume procedure

1. Read this status and GPU_EP_HANDOFF.md first. Confirm live Slurm states;
   do not infer completion merely because a job leaves the queue. Current IDs
   are10240 and10233–10239; oldIDs10177–10184 and10232 are superseded.
2. Inspect `parity-retry-4169eac2.log` and `parity/backend-parity.json`. The first
   pair is recovered and passed; the resume reuses it and runs four remaining
   Godunov/SBDF2 Euler/RL pairs. Require `all_passed` and record the
   selected reference backend. Each pair covers 4 ms including stimulus off.
3. Check `h0-retry-aeddf61f.log`, `h1-retry-aeddf61f.log`,
   `h2-retry-aeddf61f.log`, `h2-halfdt-retry-aeddf61f.log` and
   `propagation-convergence.json`. Reference dt is 0.5 µs, then 0.25 µs;
   55 ms and eight fixed physical probes. Acceptance requires ≤2% spatial
   and time change in all required activation and central CV measures.
4. After acceptance, inspect `gpu/WORK_PRECISION_RESULTS.md` and
   `gpu/ACTIVATION_CV_RESULTS.md`, then `cpu-rkf/` and `cpu-selected/` reports.
   Keep same-settings speedup separate from changing-method/time-step gains.
5. If parity/reference fails, inspect the exact log first. Dependent jobs
   may remain `DependencyNeverSatisfied`; fix the cause and deliberately
   update/resubmit dependencies. Do not blindly requeue the entire product.
6. New jobs execute immutable `frozen-4169eac2` (parity) and
   `frozen-aeddf61f` (downstream) code/templates/launchers,
   with source-manifest hashes. Editing the live checkout does not alter them;
   never modify a frozen snapshot or a launcher being executed. Archive a
   new committed snapshot only if a fix is necessary.
7. Reuse completed fusion/RHS/MPS/MPI work. Do not restart cancelled jobs
   10162/10166/10167/10168/10171–10176. No APD/active tension/mechanics work.

[Timestamped evidence snapshot](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/RUNNING_NOW.md).

## 10 ms coverage check — 2026-10-06 10:32 UTC

The fine Euler 52,500-cell reference has **18,545 activated cells (35.324%)**
at 10 ms. Original probes at 0.65/1.25/3.05 mm activate; the first two are
inside the source box. Downstream probes 10.05/18.05 mm have no activation yet.
Thus 10 ms is sufficient for the initial upstroke/parity/local activation
checks, but not a full-slab activation/CV analysis. Current serial speed ratios
are explicitly early-propagation 10 ms results; do not extrapolate them to the
full propagation horizon or treat them as CV accuracy validation.

The 55 ms protocol keeps all eight probes outside the source and requires
complete events, fitted central CV and segment CV acceptance. Verify duration
sufficiency from actual events; extend the common horizon if any is missing.
At this queue check, parity resume 10240 remains pending priority and all
later stages remain pending dependency; no study simulation is running.

[Coverage evidence](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/ten-ms-activation-coverage.json).

## Scheduler correction — 2026-10-06 10:37 UTC

Parity10240 was held withReason=Priority in the low-priority long partition.
At investigation the node had116/192CPUs allocated (76unallocated),so simply
calling this a lack of physical CPU capacity was incomplete. Partition limits:
dev30min/24CPUs/tier100;main2days/192CPUs/tier50;long7days/96CPUs/tier10.
No reservations were configured.

Moved only our pending jobs:10240 todev (30min request fits),10233–10239 to
main (12h requests fit). Parity started immediately;first recoveredRL0.5µs
pair andGodunovEuler20µs/n10pair pass. Other pairs still running;references
wait until all pass. No other user's jobs were modified or interrupted.

Future submission commands must selectdev for this short check andmain for
these12h jobs. Existing archivedSBATCHfiles still showlong;actual pending
job partitions were updated withscontrol. Use explicitsbatch --partition=dev
or --partition=main if replacing these jobs,then repair dependencies.

## Progress — 2026-10-06 10:49 UTC

All five focused CPU/GPU upstroke pairs passed, including Godunov and SBDF2
Euler/RL. Reference selector chose CUDA. Parity10240 finished; coarse13,125-cell
reference10233 completed55ms in402.474s. **All13,125cells activated**, latest
cell29.380ms; all eight required probes activated, last18.05mm probe25.935ms.
Apparent fitted central CV **0.676995m/s**, fit-time RMS7.953µs. This is a
coarse-grid value,not yet a converged CV result.

**Running10234:**52,500-cell reference,CUDA/privateMPS24ranks,Godunov/RL,
outer/ionic0.5µs,55ms. Pending10235finegrid,10236halveddt,then GPU10237,
CPU RKF10238 and selectedCPUtiming10239. The55ms horizon is adequate for
coarse-grid activation;verify required events on later grids/configurations.
Do not declare joint2% convergence before spatial and time comparisons finish.

## Fastest measured pilot candidates — 2026-10-06

Same52,500-cell10msGodunov problem, oneCPUrank plusoneGPU, relative saved-field
activation differences among cells activated in both runs:

| Method | Outer dt | Substeps | Wall(s) | Max activation difference(%) |
|---|---|---:|---:|---:|
| Euler |20µs|5|35.114|1.496|
| Rush–Larsen |20µs|5|36.524|0.867|
| Euler |20µs|10|41.696|1.176|
| Rush–Larsen |20µs|10|43.216|0.866|

Euler20µs/n5 is the fastest completed activation-only pilot candidate. RL/n5
costs~4%more with substantially more activation margin. None is yet accepted
for55msCV/all-probe accuracy. Missing activation-mask differences remain
separate;35%of the fine-reference cells activated within10ms.

Added only two targeted55msGodunov candidates(Euler/RL20µs,n5) asGPU supplement
job10241 inmain after10237, using frozen de98b768. This avoids overlooking the
fastest pilot settings while the main12-case matrix fixes ionicdt2µs.
CPU-selected10239 now depends on10241. The supplement merges its records into
finished mainGPUresults before CPUselection,so a winning n5 configuration
receives matchedCPU timing/longparity. No other simulation is repeated.

## Required dt escalation now queued

User clarified that ≤20µs is only the starting screen. The goal is to increase
dt until the2% activation/CV or stability constraint fails, then refine the
pass/fail interval. [Exact protocol](GPU_EP_TIMESTEP_PROTOCOL.md).

-10242:GPU boundary search after mainGPU10237 and fastsupplement10241.
-10243:CPU RKF45 boundary search after its initialsixcases10238.
-10244:updated selectedCPU timing/longparity afterGPU boundary10242;replaces
 cancelledpending10239 so larger-dt candidates participate in CPU selection.

Both boundary jobs use frozen730b1b89,mainpartition,24ranks,12h limit. Each
reuses existing accepted/rejected points, increases40/100/200/500/1000µs only
while passing, and tests one compatible intermediate point after rejection.
Fixed-step ionicdt≤2µs;RKF tolerancesexplicit. Numerical nonfinite failures
are separate from infrastructure failures,which stop for review rather than
being called a dt limit. Macro-alignedprobe sampling and shared-time trace
comparison allowdt>20µs without inventing unresolved solver samples.

Referenceprogress at submission:medium10234finished;fine10235running;
halfstep10236pending. No full55ms boundary/winner is known yet. Earlier35s
pilot is not the protocol's final answer. Report both largesttestedaccepted dt
and lowestmeasuredruntime among allaccepted settings.

## Progress — 2026-10-06 11:35 UTC

Medium10234 completed55ms in861.146s;centralCV0.699229m/s. Coarse→medium
maximumactivationchange3.1840% andCVchange3.1799% fail2%.
Fine10235 is RUNNING on210,000cells;its log reached~37.7ms physicaltime after
~34min wall. All eight required liveprobeevents are available; provisional
centralCV0.705225m/s. Medium→fine CVchange~0.8502% passes, while earliest
outside-source2.05mm activationchange~2.223% provisionally exceeds2%.
Do not ignore thatprobe or declarejointreferenceacceptance fromCV alone.
The existing cell-centre source-box discretization is a possible contributor,
not a proven complete explanation. Preservecriteria and reviewfinalexports
before choosing further spatial/source-consistency work.

Pending10236halfstep,10237GPUinitialscreen,10238CPU-RKFscreen,10241fastpilot
supplement,10242GPUdtboundary,10243RKFboundary,10244selectedCPUtimings.
No55ms fastestacceptedconfiguration or maximumdt is known. Ifjointreference
fails,thecandidate runners correctlyrefuse to start;do not blindlyrequeue.
[Livefine snapshot](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/live-fine-progress-20261006-1135UTC.json).

## Progress — 2026-10-06 12:39 UTC

Fine10235 completed55ms in3060.866s. CV0.705225m/s;all requiredprobes
activated. Medium→fineCVchange0.85019% andcentral segmentchanges<1%, but
near-source2.05mmactivationchange2.22306% fails the strictall-probe2% rule.
This spatialfailure is now fromcompletedexports,not just a liveestimate.

**Running10236:**finegrid dt0.25µs,~28ms/55ms at this check,~50minwall.
All eightlivefirstactivationevents available. LivehalfstepCV0.705146m/s;
CVchange0.01123%,maximumactivationchange0.01102%. This supports smalltime
sensitivity;finalexport stillrequired. Additionaltemporalrefinement is not
justified by theseeventchanges. Remainingreference issue is spatial/source
consistency at the first near-stimulusprobe,not CVor temporalresolution.

Do not drop a failingprobe,relax2%,orstartaccuracy sweeps againstanunaccepted
reference silently. Afterhalfstep finalexport,review this narrowly:original
cell-centre sourcebox changes effectiveextent withresolution andmaycontribute.
Pending10237/10238screens,10241supplement,10242/10243dtboundary,10244CPUtiming
remainbehindreferenceacceptance. If the strictreferencegate staysfalse,the
runners correctlyrefuse candidate simulations. No maximumdt/winner existsyet.
[Livehalfstep evidence](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/live-halfstep-20261006-1239UTC.json).

## User scope applied to the queued workflow

No additional near-stimulus/source-control mesh study is planned. Medium→fine
primary downstreamactivationmax1.26894%,fittedCV0.85019% andcentralsegments
<1% pass2%. The near-source2.22306% remains visible inJSON as diagnostic.
Livehalfstep changes~0.011% also pass;finish the alreadyrunning10236 once for
its common55ms validatedexports. Newcandidate snapshots recalculate acceptance
using the explicitdownstreamscope after that export.

Replaced only pendingold-policy jobs10237/10238/10241/10242/10243/10244.
New immutable snapshot8f610825, unchangedphysics/kernel binaries:
-10259 GPU initialaccuracy after10236.
-10260 CPU RKF45 initialaccuracy after10236.
-10261 twofastpilot supplements after10259.
-10263 GPU dtboundary after10261.
-10262 RKF45 dtboundary after10260.
-10264 selectedCPU timing/longparity after10263.

Results then feed the GPU-development operatingpoint. Reuse completed fusion,
constant-residency,RHS arithmetic andMPS/MPI studies. The remaining development
question is transfer/submission/synchronization andhost preparation cost at
highdecomposition; use the selectedaccepted numericalworkload rather than
another broad calibration. Preserve parity for any newimplementation change.

## Queued run count after downstream scope update

At this check,one referencecase runs(10236),and **six scheduler jobs wait**.
They contain **20 fixed simulationcases**:GPU12,CPU RKF456,andfastsupplement2.
AdaptiveGPU/RKF timestep searches addat most20/10cases respectively under the
currentladder. SelectedCPU timings addat most4. Therefore **up to54queued
simulations**,not54mandatory runs;the searchesstop as soon as theirtested
limit is bracketed. No newstudies were added for this counting update.

[Exact run-count table](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/RUN_COUNTS.md).
Actual phase manifests/results recordeveryattempt,deltaT,substeps/tolerances,
activation/CV error,cost andfailure. lean-jobs.json keeps IDs/dependencies.
Reference10236completion triggersGPU10259/CPU10260subject toacceptance,then
supplement/search/selection stages. Do not confuse schedulerjobs with cases.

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

## Live running case — 2026-10-06 13:21 UTC

Onlystudyjob10236 is running:CUDA TWorldcompactBatched,210,000cells,24MPI
ranks/oneGPU/privateMPS,Godunov+Rush–Larsen,outerdeltaT0.25µs,oneionic
substep,fixedODEdt0.25µs. Physicalprogress~49.35/55ms,wall~1h30min.
This is the finalexistingtimestep-halving reference,not RKF45 or a newspatial
study. It willfinishonce,then GPU10259 andCPU-RKF10260 canstart inparallel
subject todownstreamreferenceacceptance. Otherqueuedstages10261/10262/10263/
10264 follow. No CPU RKF45 simulation is currentlyrunning.

The oldreferenceledger still showsall-eight-probeacceptance(scopeNone). Its
runningfrozen referencewriter usesoldpolicy. Updatedcandidate snapshot8f610825
recomputes explicitdownstreamacceptance after finalexport;near-sourcepoints
remainrawdiagnostics anddo notblock underuserinstruction. Do not mistake
that historicalledgerpolicy for an uncorrectedqueue dependency.

## Concurrent CPU/GPU screens — 2026-10-06T13:37:26+00:00

Reference job 10236 completed; downstream activation/CV convergence passed.
GPU screen 10259 and CPU RKF45 screen 10260 are RUNNING concurrently, each
on 24 MPI ranks. CPU RKF45 uses scalar TWorld with adaptive internal ODE steps,
Godunov/SBDF2 outer deltaT 2/10/20 microseconds on the 52,500-cell mesh.
The GPU screen uses one physical GPU with private MPS and 24 MPI ranks.

Pending: GPU supplement 10261 after 10259; GPU boundary 10263 after 10261;
CPU RKF45 boundary 10280 after 10260; selected CPU timings 10264 after 10263.
All stages use 24 ranks and immutable snapshot 8f610825.
Redundant pending 16-rank launch 10279 was cancelled before it ran.
Boundary 10280 replaces cancelled 10262. Do not submit duplicate screens.

Selected acceptable configurations will later be timed at 48 and 96 ranks;
these rank checks are not currently queued. Preserve MPI counts in results.
No further near-stimulus spatial convergence study. Then resume GPU development.

## Accuracy study check — 2026-10-06T14:10:38+00:00

Jobs 10259 (GPU) and 10260 (CPU RKF45) are running concurrently at 24 MPI ranks each. Four continuation jobs remain pending: 10261, 10263, 10280, 10264.

TWorld, 52,500 cells, 55 ms physical duration. Frozen implementation; these are numerical accuracy/runtime results, not core optimization speedups.

| Backend/method | Outer dt (µs) | Substeps | Runtime (s) | Downstream AT error (%) | Fitted CV error (%) | 2% gate |
|---|---:|---:|---:|---:|---:|---|
| gpu/godunov/euler | 2 | 1 | 231.73 | 0.396 | 0.405 | pass |
| gpu/godunov/rushLarsen | 2 | 1 | 239.38 | 0.071 | 0.072 | pass |
| gpu/godunov/euler | 10 | 5 | 100.85 | 0.751 | 0.773 | pass |
| gpu/godunov/rushLarsen | 10 | 5 | 111.96 | 0.425 | 0.437 | pass |
| gpu/godunov/euler | 20 | 10 | 85.22 | 1.154 | 1.197 | pass |
| gpu/godunov/rushLarsen | 20 | 10 | 93.93 | 0.830 | 0.860 | pass |
| gpu/sbdf2/euler | 2 | 1 | 501.24 | 0.048 | 0.043 | pass |
| gpu/sbdf2/rushLarsen | 2 | 1 | 511.24 | 0.367 | 0.372 | pass |
| gpu/sbdf2/euler | 10 | 5 | 156.88 | 0.293 | 0.297 | pass |
| cpu-rkf/godunov/RKF45 | 2 | adaptive | 1228.39 | 0.070 | 0.071 | pass |
| cpu-rkf/godunov/RKF45 | 10 | adaptive | 554.60 | 0.424 | 0.436 | pass |
| cpu-rkf/godunov/RKF45 | 20 | adaptive | 407.14 | 0.829 | 0.859 | pass |

All 12 completed simulations passed activation/CV acceptance and activated all 52,500 cells by the final snapshot. GPU: 9/12 initial cases complete; CPU RKF45: 3/6 complete. Currently GPU SBDF2/Rush–Larsen 10 µs and CPU SBDF2/RKF45 2 µs. No failed completed case recorded.

Fastest accepted measured point so far: GPU Godunov/Euler, outer dt 20 µs, 10 substeps (ionic dt 2 µs), 85.22 s. CPU Godunov/RKF45 at 20 µs: 407.14 s. These use different integrators and represent accuracy/runtime comparisons, not isolated backend speedup. Larger outer timesteps remain scheduled in the boundary searches; no final optimal timestep claim.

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

## Reference clarification and coarser ionic queue — 2026-10-06

User asked to check the reference, not replace it. Current comparison reference
remains h1: TWorldcompactBatched CUDA, Godunov/Rush–Larsen, 52,500 cells,
outer/ionic dt0.5 µs, one substep, 24MPI/oneGPU,55ms. Spatial check h2 at
210,000 cells and temporal halfstep h2-halfdt at0.25µs passed downstream gates.
CPU SBDF2/RKF45 finest existing candidate is2µs,24MPI,absTol1e-8/relTol1e-6.
No new CPU fine-reference job was submitted. Unrequested reference runner reverted.

Previously authorized coarser ionic tests submitted as job10284 after10283:
Godunov/SBDF2 × Euler/RL, outer20/25/40µs, ionic ceilings4/8/10µs.
36 settings, expected30new cases after reusing6completed controls; actual reuse
recorded in manifest. Actual ionicdt=outerdt/ceil(outerdt/ceiling), important at
25µs. 24MPI/oneGPU, immutable2d1425ef; separate coarse-ionic output.
Reference remains unchanged and this is numerical accuracy/runtime work.

## Converged case versus same-mesh comparator — 2026-10-06

User asks for the best completed converged reference and cases within2%.
Finest completed convergence case: h2-halfdt,210,000cells,Godunov/Rush–Larsen,
outer/ionic0.25µs,24MPI/oneGPU,55ms. h0→h1 failed (AT3.184%,CV3.180%);
h1→h2 passed (primaryAT1.269%,CV0.850%,central segments≤0.917%); h2→halfdt
passed (AT0.011%,CV0.011%,central segments≤0.014%). This satisfies the declared
successive-refinement stopping rule; not proof of the exact continuum solution.

Original candidate reports used h1 as a same-mesh comparator. Passing against
h1 is not the same as passing against the finest spatial/temporal reference.
Recomputed probe-based errors against h2-halfdt are saved separately in
finest-reference-comparison.json and finest-reference-activation-errors.csv.
Preserve original h1 reports for isolating timestep effects. Frozen queued jobs
still evaluate h1 gates; recompute their exported metrics against h2-halfdt for
the finest-reference acceptance table. No rerun or physics change required.

With approximately2µs fixed ionic steps, currently tested accepted outersteps:
Godunov/Euler2,10,20,40,50µs (100µs failsCV/segments); Godunov/RL2,10,20,40,50,
100µs; SBDF2/Euler andSBDF2/RL2,10µs (20/25/40µs rejected). CPU adaptiveRKF45:
Godunov2,10,20,40,50,100µs;SBDF22,10µs (20µs rejected).
Accuracy versus finest includes spatial error. Error cancellation can make a
larger dt closer than a smaller dt; closeness is not proof of higher order.

## Remaining work checkpoint — 2026-10-06T15:01:40+00:00

Running24MPI jobs:10282 ionic controls,7/12completed (5unfinished,one active);
10280 CPU RKF45 boundary,3Godunov trials completed andSBDF2 at40µs near55ms.
Queued GPU jobs:10283 highouter after10282 (14newcases);10284 coarseionic
after10283 (expected30newcases,36settingsincluding6reused controls).
No infrastructure/numerical execution failure recorded in current partial reports.

Reference convergence complete. Four selected55ms matchedCPU/GPU checks all
passed strictlongparity. Initial candidate screens and firstGPU boundary complete.

Missing tocloseaccuracy:finish active/queued sweeps;refresh allcandidate probe
errors against finest h2-halfdt (210k,0.25µs),keeping historicalh1 same-mesh
errors separate;consolidate activationerrors(ms/%),CV/segments,stability,cost,
outerdt andactualionicdt/substeps intoone acceptedconfiguration comparison.
Frozen sweeps stillwriteh1 gates;those flags are notfinalfinest-reference gates.
SelectedCPU/GPU timing cases chosen underoldh1 gates includeSBDF225µs,which
is notaccepted againstfinest. Select finaltimings fromfinest-accepted candidates.

Missing afterward:repeatshortlistedtimings and selected48/96MPI scaling
(currentlynotqueued);then resumecoreGPU profiling/development withnumerical
settingsfixed,old/newimplementationtimingsandparity. No furthernear-source
spatialstudy or replacementreference run is required forcurrent scope.

# Completed accuracy sweeps — 2026-10-06

All current jobs completed; no running or pending jobs. Ionic-controls12/12, high-outer14new+2reused, coarse-ionic30new+6reused, CPU RKF45 boundary5/5.

Numerical failures: 25 unique configurations, 25 with nonfinite log evidence. Preserve failed cases; no zero-error or successful-runtime claim.

Fastest measured accepted settings against h2-halfdt (210,000 cells,0.25µs). Candidate mesh52,500 cells,TWorld,55ms,24MPI; GPU one physical device. These are single measurements; code unchanged.

| Backend/coupling/method | Outer dt µs | Substeps | Ionic dt µs | Wall s | Max AT ms | Max AT % | CV % |
|---|---:|---:|---:|---:|---:|---:|---:|
| cuda/godunov/euler | 50 | 13 | 3.846153846153846 | 45.25 | 0.3593 | 1.443 | 1.665 |
| cuda/godunov/rushLarsen | 25 | 4 | 6.249999999999999 | 41.75 | 0.0209 | 0.324 | 0.211 |
| cuda/sbdf2/euler | 10 | 5 | 2.0000000000000004 | 156.88 | 0.3130 | 1.539 | 1.133 |
| cuda/sbdf2/rushLarsen | 10 | 5 | 2.0000000000000004 | 162.67 | 0.3934 | 1.843 | 1.454 |
| host/godunov/RKF45 | 100 | adaptive | adaptive | 207.23 | 0.3380 | 1.358 | 1.689 |
| host/sbdf2/RKF45 | 10 | adaptive | adaptive | 405.24 | 0.3146 | 1.541 | 1.141 |

Godunov200µs appeared accepted under the historical same-mesh h1 gate but fails the finest-reference activation gate (Euler2.345%,RL2.543%). Retain separate error definitions. At500/1000µs,RL finishes with large errors whileEuler fails; SBDF2 deteriorates or fails.

Coarserionic steps can cut cost substantially: Godunov/RL25µs with7→4substeps reduces58.29→41.75s, retaining finest-reference activation0.324% andCV0.211%. 8–10µs ionic steps cause many NaN failures; do not infer a universal safe limit.

Still required for final speedup claims: matching CPU timings/long parity for the new winners, repeated timings, selected48/96MPI tests. Then core GPU profiling with fixed numerical settings. No new run launched in this check.


# Fastest versus slowest accepted timings

Accepted means≤2% in allrequired finest-reference probe/CV quantities, not independent convergence of eachcandidate. All use52,500cells/55ms/24ranks. These are measured numerical-setting gains, not isolated GPU kernel gains.

| Configuration family | Slowest accepted setting | Slowest s | Fastest accepted setting | Fastest s | Ratio |
|---|---|---:|---|---:|---:|
| cuda/godunov/euler | outer 2 µs / n=1 | 231.73 | outer 50 µs / n=13 | 45.25 | 5.12× |
| cuda/godunov/rushLarsen | outer 2 µs / n=1 | 239.38 | outer 25 µs / n=4 | 41.75 | 5.73× |
| cuda/sbdf2/euler | outer 2 µs / n=1 | 501.24 | outer 10 µs / n=5 | 156.88 | 3.20× |
| cuda/sbdf2/rushLarsen | outer 2 µs / n=1 | 511.24 | outer 10 µs / n=5 | 162.67 | 3.14× |
| host/godunov/RKF45 | outer 2 µs / n=adaptive | 1228.39 | outer 100 µs / n=adaptive | 207.23 | 5.93× |
| host/sbdf2/RKF45 | outer 2 µs / n=adaptive | 1277.48 | outer 10 µs / n=adaptive | 405.24 | 3.15× |

Across methods/backends, slowestaccepted CPU SBDF2/RKF45 at2µs:1277.48s;fastestaccepted GPU Godunov/RL25µs,n4:41.75s;ratio30.60×. Differentmethods/dt,notisolated GPU speedup. Fine spatial/time reference cases are not included in thissame-mesh timing range.

# Prior rank/GPU evidence (separate workload)

Four-model study,52,500cells,Godunov/Euler,outer2µs,5substeps(ionic0.4µs),oneGPU/privateMPS. Mediancritical elapsed time for final100updates of200;not55msfullrun walltime andnotcurrentwinner settings.

| TWorld ranks | CPU elapsed s | GPU elapsed s | CPU/GPU ratio |
|---:|---:|---:|---:|
| 1 | 60.9182 | 5.3360 | 11.42× |
| 24 | 2.9197 | 1.7541 | 1.66× |
| 48 | 1.6085 | 1.7980 | 0.895× |

Source: GPU_IONIC_FOUR_MODEL_STUDY.md. Historicaloptimized-buildrepeat andblock/MPS studies retained separately. 96ranks andnewwinningnumericalsettings have not been measured in theaccuracycampaign. Currentaccuracy results all24ranks.

# SBDF2 interpretation

The code combines backward voltage discretization, explicit ionic-current extrapolation, linear voltageprediction forionicintegration, andpostsolve currentrefresh. Semi-implicit coupling is apossiblelimitation, notestablishedrootcause. AtSBDF2outer40µs,refiningionicdt2→1µs doesnotmateriallyreduceerror;CPU RKF45 alsohaslargeerror. ThusfixedEuler ionicaccuracy/GPUexecution alonecannotexplainthisresult.

Finest-reference errorincludes spatialerror. Mediumgridreference activateslater thanfine (x5.05:+0.0814ms,x18.05:+0.2393ms). Godunov/Euler increasingdt canpartlycancelthisdelay;SBDF2 shiftsactivationintheoppositedirectioninthecheckedcases. Proximitytothefinestreference doesnotestablishhigherorder. Keep h1same-meshtemporalcurves andfinest-reference totalerrorcurvesseparate. Establish observedtemporalorder/auditcouplingbeforeclaimingGodunov isgenerallymoreaccurate.

IMEX stability limitations primarysource: https://arxiv.org/abs/1804.06900 .

## Current configuration choice and curve interpretation — 2026-10-06

Fastest measured accepted point: GPU TWorld Godunov/Rush–Larsen,outer25µs,
fourionicsteps(6.25µs),24MPI/privateMPS/oneGPU,41.75s/55ms. DownstreamAT
max0.0209ms/0.324%,fittedCV0.211%,maxcentralCVsegment0.283%.
Choose this for currentmeasured configuration; do notclaim allrankCPU/GPU
optimum. MatchingCPU timingsfornewwinners and48/96rank tests remainmissing.
Allruns reuseoptimizedlibrary82085bc8…;Eulerfusion activeforEuler,
Rush–Larsen separate RHS/step/current. Prioroptimizations notdiscarded.

CPU-only fastestaccepted amongRKF45points:Godunovouter100µs,207.23s,
maxAT1.358%,CV1.689%,centralCVmax1.814%. SBDF2/RKF45 is supported andtested:
outer10µs405.24s,maxAT1.541%,CV1.141%;2µs1277.48s,maxAT1.292%,CV0.875%.
Atmatchedouter10µs,CPU SBDF2/RKF45 is faster thanCPU Godunov/RKF45(554.60s),
butlargeracceptedouterinterval currentlyfavorsGodunovoverall. CPUrank count
doesnotdefinecouplingstability. No universalGodunov stability claim.

Trendplots: ACCURACY_RUNTIME_TRENDS.png/.pdf. Upper/leftcurvesfixionicstep
ceiling2µs oradaptiveRKF45. Lower-rightplotsallfiniteioniccontrolsettings.
Same-mesherrorisolation andfinest-reference totalerrorseparate. Godunov
minimuminfinest-reference curvepartlyreflects spatial/temporalcancellation.
SBDF2small-dt temporalerrorisverylowagainstsame-mesh reference; atlargedt
errorrisesforCPU/GPU andtightioniccontrols. Outerprediction/extrapolation
isaplausiblecause; secondorderhasnotbeenprovedforcombinedimplementation.
Stillneedtemporalorder/couplingaudit; donotblameGPUorassumeBDF2mustwin.

These arefixedTWorldmodel comparisons,notphysiologicalmodel-fidelity comparisons.

## Standalone report — 2026-10-06

[Full accuracy/performance report](GPU_EP_ACCURACY_PERFORMANCE_REPORT.md) consolidates the reference, all95 execution configurations, timing ranges, trend plots, SBDF2 caveats, fusion status and MPI/GPU evidence. No new runs submitted.

## Core implementation experiment complete — 2026-10-06

[Rush–Larsen fusion report](TWORLD_GPU_RUSH_LARSEN_FUSION.md): opt-in fusedRL
implemented; four-substep Godunov10→5launches. Kernel/fullsolver/CPU/SBDF2/
original-build/diagnostic parity passed. Medianunprofiled41.622→41.277s,
0.83%reduction withonepairregression;keepdefaultoff. MatchedCPU78.559s,
~1.90× ratioat24MPI. Correctedphaseinstrumentationshows11–55mscriticalionic
time96–99%inblockingwait/currentdownload,submission<0.4%;notcopy-only
orisolatedGPUkernelmeasurement. Startupaccountsforallocation/constantstotal.
Noexperimentjobsremain. Normalinstall/frozenaccuracybuildunchanged.

## GPU timeline completed — 2026-10-06

[All-client timeline report](GPU_EP_GPU_TIMELINE.md): jobs10356/10357 complete.
Fourcases (separate/fused × control/trace), fullstate/fieldparity passed.
Traces validated24clients,528000/264000kernels and52800currentdownloads.
11–55mscriticalwait21.837/20.903s; actualcopy0.005395/0.004974s(~0.025%).
Devicework dominatespre-copywait. Queueing includesrequiredotherclientwork,
notallavoidableoverhead. SomeGPUactivity64%intraces isnot saturation and
isnotnativeutilization: CPUdiffusion totalsincreaseundertracing. No inferred
full-GPU speedup. Normalinstall/numericalreference unchanged. No jobsremain.
Hybridoptimization candidatesandGPUdiffusion asaseparatestudy documented.

## Bueno rank check completed — 2026-10-06

[Report](BUENO_GPU_MPI_SCALING_CHECK.md): job10359,36cases,one discarded/three
retainedpairs,one52.5kmesh,Godunov/Euler2µs,5substeps0.4µs,backwarddiffusion
fixture,400updates,last200timed. CPU24/48elapsed0.879/0.727s;fusedGPU24/48
0.764/0.830s;separateGPU0.811/0.786s. Typicalfusedionic0.163/0.166s nearlyflat;
CPUdiffusion0.533/0.544s flat evenCPU-only. FusedGPU48 tailsincrease.
CPU48fastestmedianbutglobalchoiceunresolved(onepaired reversal vsGPU24);
CPU48beatsbothGPU48variantsineverypair. AllCPU/GPU/MPIparity andbindingspass;
16/16parallelGPUclientgroupsverified. 24ranksallGPU-localNUMA0,48halfremote
NUMA1;all3fused48ionicstragglersremote. Associationnotrootcauseproof.
CPUrankcount/GPUclientcountcoupled;independentlocality/communicationcontrols
next. No newphysics/CUDA code ornormalinstall change; no jobsremain.

## TNNP rank follow-up complete — 2026-10-06

[Report](TNNP_GPU_MPI_SCALING_CHECK.md):job10364,24cases,one discarded/three
retainedpairs. CPU24/48elapsed2.318/1.440s;fusedGPU24/48 1.823/1.777s per
200updates. CPU48fastestineverypair (~19%lesselapsedthanGPU48). GPU24/48
choiceunresolved:2.5%medianadvantagefor48withmixedpairordering. GPUtypicalionic
1.159/1.168s nearlyflat;CPUtypicalionic1.672/0.832s halves;diffusion~0.6s flat.
AllCPU/GPU/MPIparity passed(maxserialstateerror1.990e-13),allbindingsverified,
8/8parallelGPUgroups provenbyMPSPIDs. GPU48tails:oneGPU-localsocket,two remote;
NUMAcausality remainsunproven. All24/48cases retain1200solves/2400iterations
inthe200updatewindow. No newaccuracy/CUDA/normalinstallchanges. Nojobsremain.
[Furthercontrolledtests](GPU_EP_NEXT_CORE_EXPERIMENTS.md) documented.
