# Current accuracy-study status

Checked **2026-10-06 00:06:10 IST (2026-10-05 23:06:10 UTC)**. Snapshot only; Slurm/exports are authoritative.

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
- CPU serial job **10161 is running Rush–Larsen**, 0.5 µs, one substep, 10 ms.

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
Submitted from frozen source 14985b65:

| Job | Role | State at this check |
|---|---|---|
| 10161 | One-CPU serial control | **running Rush–Larsen; Euler completed** |
| 10177 | Focused paired upstroke parity | **running first CPU Godunov/RL 0.5 µs, 4 ms case** |
| 10178–10181 | Sequential spatial/time references | pending parity/reference predecessors |
| 10182 | GPU fixed-method accuracy (12 cases) | pending accepted reference |
| 10183 | CPU RKF45 accuracy (6 cases) | pending accepted reference |
| 10184 | Selected CPU timings and long parity (≤4 cases) | pending GPU accuracy results |

The earlier 48-rank reference jobs are cancelled, not running. Slurm and exported results are authoritative.

## Explicit run list for the two objectives

| Objective | Submitted jobs | Required result |
|---|---|---|
| 1. CPU/GPU acceleration at identical settings | 10177 validates parity; 10182 measures GPU configurations; 10184 times selected matching CPU configurations | Total and ionic-phase CPU/GPU time ratios, with matching settings and resources |
| 2. Accuracy versus runtime, maintaining accuracy over the common duration | 10178–10181 establish the activation/CV reference; 10182 measures fixed-method GPU accuracy; 10183 measures independent CPU RKF45 accuracy | Activation/CV errors and cost versus timestep, plus errors/cumulative cost over physical time; retain ≤2% accepted configurations |

Both objectives are already submitted. Job 10177 is running; all subsequent
stages wait on successful predecessor jobs and the reference acceptance gate. Job 10161 remains the running serial
CPU control. No additional duplicate simulation is needed to add these goals
to the run list. Paired repetitions/rank extensions are later selections, not
already-running jobs.

## What the new data mean

At 2 µs, GPU RL with one substep costs 223 s versus Euler's 221 s, with 4.49×
less activation difference. Five RL substeps cost 27% more for only 0.81% less
activation difference. This guides cheaper numerical controls; CV/55 ms
acceptance is still needed. Serial diffusion dominance and the ionic bottleneck
at higher MPI decomposition were already established, not rediscovered here.

## Exact resume procedure

1. Read this status and GPU_EP_HANDOFF.md first. Confirm live Slurm states;
   do not infer completion merely because a job leaves the queue.
2. Inspect `parity-lean.log` and `parity/backend-parity.json`. The currently
   active subcase is CPU/RL 0.5 µs; the first GPU subcase and four remaining
   Godunov/SBDF2 Euler/RL pairs follow. Require `all_passed` and record the
   selected reference backend. Each pair covers 4 ms including stimulus off.
3. Check `h0-lean.log`, `h1-lean.log`, `h2-lean.log`, `h2-halfdt-lean.log` and
   `propagation-convergence.json`. Reference dt is 0.5 µs, then 0.25 µs;
   55 ms and eight fixed physical probes. Acceptance requires ≤2% spatial
   and time change in all required activation and central CV measures.
4. After acceptance, inspect `gpu/WORK_PRECISION_RESULTS.md` and
   `gpu/ACTIVATION_CV_RESULTS.md`, then `cpu-rkf/` and `cpu-selected/` reports.
   Keep same-settings speedup separate from changing-method/time-step gains.
5. If parity/reference fails, inspect the exact log first. Dependent jobs
   may remain `DependencyNeverSatisfied`; fix the cause and deliberately
   update/resubmit dependencies. Do not blindly requeue the entire product.
6. New jobs execute immutable `frozen-14985b65` code/templates/launchers,
   with source-manifest hashes. Editing the live checkout does not alter them;
   never modify a frozen snapshot or a launcher being executed. Archive a
   new committed snapshot only if a fix is necessary.
7. Reuse completed fusion/RHS/MPS/MPI work. Do not restart cancelled jobs
   10162/10166/10167/10168/10171–10176. No APD/active tension/mechanics work.

[Timestamped evidence snapshot](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/RUNNING_NOW.md).
