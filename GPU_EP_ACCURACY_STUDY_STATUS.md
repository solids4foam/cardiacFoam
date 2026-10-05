# Electrophysiology matched-accuracy study — working status

Status checked **2026-10-05T14:13:40.466554+00:00**. This is a status snapshot;
Slurm and case logs are authoritative for later progress.

The objective is the fastest CPU or single-GPU configuration at a declared
numerical error budget, including outer deltaT, integration substeps or adaptive
ODE tolerances, and MPI rank count. First establish temporally characterized
references on the two existing meshes. Larger meshes and accuracy-matched timing
sweeps follow; no matched-accuracy CPU/GPU winner exists yet.

## Running, waiting and completed

| Job | State at this check | Resources | Work |
|---|---|---|---|
| 10109 `ep-reference48` | Running | 48 reserved CPU slots, one thread/rank, 20 GB request | Eight CPU TWorld reference candidates in sequence |
| 10111 `ep-refinement` | Pending `afterok:10109` | One CPU, 4 GB request | Export all six refinement/cross-method comparisons; compress solver logs |
| 10108 | Finished successfully | 48 CPU ranks | 10 µs small-mesh setup/export/probe check |
| 10110 | Finished successfully | One CPU rank | Matching short serial run and 48-versus-1-rank decomposition comparison |

10109 has a four-hour limit. It runs the cases below sequentially, with no GPU
or MPS service. Remaining cases are inside that job's script, not separate
pending Slurm jobs. If 10109 fails, 10111's success dependency will not release;
inspect the failed case rather than treating the analysis as completed.

| Order | Mesh | Ionic method | Outer deltaT | Ionic substeps | State at this check |
|---:|---|---|---:|---:|---|
| 1 | 52,500 cells | Euler | 0.5 µs | 1 | Complete |
| 2 | 1,500 cells | Euler | 0.5 µs | 1 | Complete |
| 3 | 52,500 cells | Euler | 0.25 µs | 1 | Complete |
| 4 | 1,500 cells | Euler | 0.25 µs | 1 | Complete |
| 5 | 52,500 cells | Euler | 0.125 µs | 1 | Running; last observed physical time 1.382875 ms / 10 ms |
| 6 | 1,500 cells | Euler | 0.125 µs | 1 | Waiting within 10109 |
| 7 | 52,500 cells | Rush–Larsen | 0.125 µs | 1 | Waiting within 10109 |
| 8 | 1,500 cells | Rush–Larsen | 0.125 µs | 1 | Waiting within 10109 |

Other user studies on the same node at this check: 10094 `LVorder_I2_5e-4`
(40 CPUs), 9946 `ht_4x` (32 CPUs), and 10065 `fig8-res800` (20 CPUs), all running;
10009 `ht_4x_cont` (32 CPUs) waits on its own dependency. They are separate from
this electrophysiology study and have not been changed. Job 10090 is no longer
in the active queue. Shared-node load can change during the reference sequence.
96-rank runs are in the later test matrix, not running or queued here; 48 was
chosen to start immediately with the available reserved slots.

## Exact current configuration

- Model: `TWorldcompactBatched`, 93 ionic states, CPU batched backend, float64.
  Euler/Rush–Larsen selection is `batchedIntegrator`; fixed integrationSteps
  is the existing `batchedSubsteps` key, set to one. The ODE timestep therefore
  equals outer deltaT. `solver RKF45` in the tutorial dictionary does not select
  RKF45 for this batched path. Adaptive RKF45 is not being run in this campaign.
- Physical duration: 0.01 s (10 ms), an upstroke/propagation pilot. It is not a
  full-action-potential accuracy study.
- Godunov coupling; implicit diffusion with explicitly selected Euler ddt,
  rather than the backward ddt used in the earlier performance benchmarks.
- Vm linear solve: PCG/DIC, tolerance 1e-15 and relTol zero, from the tutorial.
  Record/check algebraic solve error before final reference certification.
- Meshes: 350 × 150 × 1 = 52,500 cells and 100 × 15 × 1 = 1,500 cells, both over
  the existing 20 × 3 × 1 mm domain. No new mesh sizes and no spatial-convergence
  conclusion are introduced. Every mesh gets its own temporal reference.
- Tissue: `epicardialCells`; tutorial/model default initial conditions, uniform
  case parameters, no newly added prepacing. Constants, conductivity and
  boundaries are copied from the existing parity tutorial and hashed per case.
- Stimulus: the tutorial's 2 ms pulse starting at zero, intensity 50000 in its
  declared units; x/y upper bound 0.001500001 m and z upper bound 0.001 m, applied
  identically in every reference. Pulse transitions align with all three dt values.
- One reserved OS CPU per rank, actual affinity recorded and verified, OpenMP
  disabled and `CUDA_VISIBLE_DEVICES=-1`. No oversubscribed 96-rank substitute.
- Frozen library: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-tworld-powers-20261005/lib-integer-powers/libionicModels.so`.
  SHA-256: `82085bc824061ef46e464d26bfb7397f9d7b59495c95925e0fab8c5ba14092f9`. This contains the preceding validated
  TWorld fixed-power optimization; source/library identity is not inferred
  solely from the current Git HEAD while jobs continue.

Five probes use x = 0.00065, 0.00125, 0.00305, 0.01005 and 0.01805 m at
(y,z) = (0.00125,0.0005) m. Vm, ionic current and activation time are sampled
every 20 µs. Full fields are sampled every 2 ms; final ionic states are also
exported. Common-time compressed arrays, probes, profiles, input hashes and
binding evidence survive pruning of generated meshes/fields. Missing activation
is recorded explicitly, not interpreted as zero activation-time error.

## Completed evidence and preliminary findings

The short serial-versus-48-rank check passes: maximum voltage difference
6.38e-16 V and final ionic-state maximum difference 6.11e-13 model units.
This checks setup/decomposition over 10 µs; it does not certify the full 10 ms
reference or establish temporal accuracy.

All four completed 10 ms candidates pass finite field/state export and CPU
binding checks. Diagnostic solver wall times:

| Mesh cells | Euler deltaT | Wall time (s) |
|---:|---:|---:|
| 52,500 | 0.5 µs | 420.053 |
| 1,500 | 0.5 µs | 126.683 |
| 52,500 | 0.25 µs | 368.820 |
| 1,500 | 0.25 µs | 76.461 |

These are single diagnostic reference runs under changing shared-node load,
not paired performance selections. Do not infer that a finer dt is inherently
faster from these timings.

First completed refinement comparison, Euler 0.5 versus 0.25 µs:

| Mesh cells | Max Vm difference over saved fields (mV) | Max Vm difference over probe traces (mV) | Final activation-mask mismatches (cells) | Max activation-time difference among activated cells (µs) |
|---:|---:|---:|---:|---:|
| 52,500 | 1.941132 | 0.485180 | 8 | 5.080512 |
| 1,500 | 1.893745 | 0.641993 | 1 | 4.719956 |

The approximately 1.9 mV field differences mean 0.5 µs cannot yet be certified
as a reference for a tight voltage error budget. Probe-only error is smaller
and must not replace full-field error. At 10 ms the wave has not activated all
cells/probes, so full-domain propagation/velocity and APD claims are pending.
The 0.125 µs comparisons and Rush–Larsen cross-check are still needed. Acceptance
requires declared error targets and a sufficiently small reference uncertainty;
finite values and successful completion alone do not satisfy that gate.

## Next work, in order

1. Finish the remaining cases in 10109 and confirm their finite exports,
   bindings, forcing and identical physical-time sampling.
2. Let 10111 export 0.5→0.25→0.125 µs Euler differences and Euler/Rush–Larsen
   comparisons independently on both meshes. Review error over time and the
   refinement trend, including activation-mask disagreements and scaled states.
3. Declare accuracy envelopes. If 0.125 µs reference uncertainty is too large,
   refine further or use a separately converged reference method. Add longer
   decomposition agreement checks; the short serial check is insufficient alone.
4. Confirm/extend the pilot horizon for the required propagation probes and later
   a full action potential. Keep the physical end time equal across candidates.
5. Prepare adaptive scalar RKF45 versus batched CPU/GPU Euler/Rush–Larsen sweeps
   at 1/24/48/96 MPI ranks on these same meshes. Winner tables must include
   deltaT, substeps/ODE dt or absTol/relTol, resources and measured error.
   RKF45 accepted-step tracing needs explicit instrumentation.
6. Plot accuracy and cumulative/phase cost against physical time and runtime
   versus error, with paired timing variation. Add other model references and
   larger-mesh studies after the reference gates, without extrapolating a
   TWorld result to TNNP, Bueno–Orovio or Gaur.

## Files and reproducibility

Evidence root:
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-accuracy-reference-20261005`.
Each case retains `metadata.json`, `result.json`, compact `snapshot-*.npz`, probe
traces, profiling evidence and `cleanup.json`. Root files include Slurm wrappers,
`decomposition-check.json`, `comparison-runner-scout-check.json` and
`study-status-snapshot.json` with the current partial comparison. After 10111,
`reference-refinement.json` will contain all six full comparisons and solver
logs will be compressed. About 0.519 GB has already been pruned after exports
at this check; active-case output is retained until its exports pass.

Source runners:
- [CPU reference runner](tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/setup/run_accuracy_reference.py).
- [Reference comparator](tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/setup/compare_accuracy_references.py).
- [Full study specification](GPU_EP_MATCHED_ACCURACY_PLAN.md).
- [GPU handoff](GPU_EP_HANDOFF.md).

Reference launch/source checkpoint: `a0d486a1`. Normal install and the other
checkout remain untouched. The running job stays active; this status write
neither cancels it nor launches the later accuracy/timing matrix prematurely.

## Follow-up: temporal convergence, RKF45 and spatial pilot

This section supersedes the earlier progress snapshot. The objective is the
mesh-specific temporal limit and, separately, spatial convergence of activation
time. Six Euler runs now complete. At 0.25 → 0.125 microseconds, large/small
maximum saved-field voltage changes are 0.973343/0.931145 mV, with final
activation changes 2.537249/2.358779 microseconds. Observed voltage-change orders
are 0.996/1.024. The trend is clear; a sufficiently refined reference is not yet
certified. Further 0.0625/0.03125 microsecond Euler runs are queued as 10118,
with analysis 10119.

Scalar TWorld RKF45 is running as 10113 at outer 0.125 microseconds with two
tolerance pairs (1e-10/1e-8 and 1e-12/1e-10); 10114 waits for cross-method and
tolerance comparisons. Adaptive accepted-step traces remain unavailable. The
actual model selection and RKF45 dispatch passed scout 10112.

The aspect-ratio-preserving spatial pilot 175×75 → 350×150 → 700×300 is running
as 10116 on 24 CPU ranks, at working outer/ionic 0.125 microseconds. Its 5 µs
interpolated voltage traces define activation at fixed physical locations.
10117 waits for analysis. Spatial/temporal floors remain observable-specific
and require a selected threshold and temporal/sampling/decomposition checks.

Authoritative live files:
- [Temporal/RKF45 ledger](/home/simao/cardiacFoam-runs/electrophysiology-gpu-accuracy-reference-20261005/STUDY_RESULTS.md).
- [Activation-time temporal plot](/home/simao/cardiacFoam-runs/electrophysiology-gpu-accuracy-reference-20261005/activation-convergence.png).
- [Spatial ledger](/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005/SPATIAL_RESULTS.md).

The source updater records settings, completed outputs and successive
comparisons automatically. Started-but-not-exported means completion is not
verified; check Slurm/logs rather than treating that ledger state as success.
