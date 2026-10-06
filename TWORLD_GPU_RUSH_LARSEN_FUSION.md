# TWorld Rush–Larsen fusion and execution timing

Date: 2026-10-06. This is a core implementation experiment, separate from
[the accuracy study](GPU_EP_ACCURACY_PERFORMANCE_REPORT.md).

## Workload and implementation

Use the fastest accepted numerical point from the accuracy study: TWorld,
52,500 cells, Godunov/Rush–Larsen, outer dt 25 µs, four ionic steps of 6.25 µs,
55 ms physical duration, 24 MPI ranks, one GPU/private MPS, float64.
The equations, gate map, integration steps, stimulus and diffusion scheme are
unchanged. Fusion is selected explicitly with `batchedRushLarsenFusion true`.
It defaults to false pending measured workload benefit.

Euler was fused first because its state advance only requires the completed
RHS. Rush–Larsen additionally requires steady-state/tau support, exponential
updates and Euler fallback for the remaining states. This is an implementation
sequence, not a mathematical restriction that prevents Rush–Larsen fusion.

The new kernel evaluates every RHS/support value for a cell before advancing
any state. Separate and fused execution share the established gate-update
helper. All existing finite-parameter checks, fallback updates and prescribed
voltage handling remain. The final full-support RHS/current evaluation uses
the existing fused final kernel. Gate support remains available for output.

For Godunov with n substeps: separate RL requires 2n+2 launches, fused RL requires
n+1. At the selected n4 setting this is **10 → 5 launches**. SBDF2 retains its
additional voltage-extrapolation and current-refresh work.

## Validation and performance protocol

- Extended CUDA test covers257 cells (partial block), uniform/heterogeneous
  tissue/sex constants, resting/activated states, prescribed/integrated Vm,
  stimulus transition, host/device continuity, 100 steps at 0.4 µs and 6.25 µs,
  all states/rates/support and final current. Euler regression and RL fusion tests
  passed in the isolated build.
- Full 55 ms repeated matched runs alternate off/on ordering over three pairs.
  Compare saved Vm, current, activation and all 93 final states with strict parity.
- Compare the new unfused path with the original accuracy build, then compare
  a matching CPU 55 ms run with the fused GPU result.
- Check SBDF2 voltage-prediction parity separately over 4 ms.
- Detailed profile runs are separate from unprofiled performance timings;
  compare their output with the unprofiled cases.

Isolatedrunroot:
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-rl-fusion-20261006`.
The normal install and frozen accuracy library remain unchanged.
First fusion-library SHA256:
`d5bd6aab599627004a503b8a0dc94018ab4f61dca7f94baf1b0698e484fb952d`.
Source-code checkpoint 72d8cea0; later commits correct the comparison harness
and OpenCFD phase-profiling detection. Exact frozen source manifests accompany jobs.

## Opt-in timing labels

Add `batchedCudaDetailedProfiling true` to the TWorld batched ionic dictionary
and enable ordinary OpenFOAM profiling. New `cardiac::ionic.cuda.*` sections:

| Label | Host work measured |
|---|---|
| hostPrepare | Vm/predictor arrays and host state preparation |
| allocateAndConstants | Device allocation/constant handling, predictor upload and heterogeneous preparation |
| stateUpload | Full initial state upload or Vm-only update |
| submit | All kernel submissions for ionic advance/final current |
| fusedEulerSubmit | FusedEuler launch submission |
| fusedRushLarsenSubmit | FusedRL launch submission |
| rhsSubmit | SeparateRL RHS launch submission |
| rushLarsenStepSubmit | SeparateRL state-update launch submission |
| voltagePredictSubmit | SBDF2 voltage-predictor launch submission |
| finalCurrentSubmit | Final RHS/current launch submission |
| waitAndCurrentDownload | Blocking current copy, including outstanding GPU/MPS work |
| stateAndSupportReadback | Device-to-host state/support access for IO/current refresh |

These are host elapsed scopes. Asynchronous launch timings are not kernel execution
times. Blocking copies include waiting. `submit` contains nested launch sections:
do not sum parents and children. Per-phase maxima can belong to different ranks;
inspect critical-rank and median distributions rather than adding independent maxima.
No extra GPU synchronizations were introduced for these measurements.

The standalone comparison runner is
`setup/benchmark_rush_larsen_fusion.py` under ionicModelGPUBackendParity; use
`run_single_gpu_mpi_mps.sh --rush-larsen-fusion` inside an allocated job.
It writes strict parity, paired walltime and per-rank phase summaries.
Execution flags are excluded from physical-property comparisons; library differences
are permitted only for explicit cross-build checks. Resume validates case settings,
input hashes and library hash before reusing completed exports.

## Results checkpoint

The CUDA tests passed. All three 55 ms pair comparisons passed strict full-field
and final-state parity. The unfused candidate matches the original accuracy build.
The matching CPU run and 4 ms SBDF2 separate/fused comparison also passed.

| Pair | Separate s | Fused s | Reduction |
|---:|---:|---:|---:|
| 0 | 41.7598 | 41.2516 | +1.217% |
| 1 | 41.6219 | 41.2774 | +0.828% |
| 2 | 41.4753 | 41.5583 | −0.200% |

Median separate time is 41.6219 s; fused median is 41.2774 s, about **0.828%**
less time. This is a small, mixed measured benefit, not a demonstrated 10% gain.
Keep fusion opt-in until repeated workload/resource evidence justifies a default.
The matched CPU run took 78.5589 s; compared with the fused GPU median, the
measured same-settings ratio is about 1.90× at 24 ranks. CPU timing is one sample.

The initial harness classified execution switches as physical differences and
then required explicit permission for cross-build hash differences. Both checks
were corrected without relaxing physical inputs or field/state tolerances.
Completed case exports were validated and reused. Three paired measurements
span two Slurm allocations; each pair shares its allocation and recorded affinity.

The first isolated library compiled out detailed scopes because OPENFOAM_COM
was absent. Release detection now recognizes direct OpenCFD wmake builds.
A separate diagnostic library leaves the performance library unchanged.
Diagnostic build 10351 and phase runs 10352 completed after benchmark 10350.

## Completed phase diagnosis

Both corrected diagnostic cases passed parity against the unprofiled full solver outputs. The phase library SHA256 is recorded in `profile-library.sha256`. These runs are diagnostic, not the three-pair unprofiled performance sample.

The following table uses the rank with the largest **ionic time from 11–55 ms**, selected separately for each mode. All entries in a column use that same rank. Startup is excluded by subtracting the first saved profile from the final profile. Nested submission child scopes are not added to their parent.

| Host phase, 11–55 ms | Separate seconds | Fused seconds |
|---|---:|---:|
| hostPrepare | 0.001915 | 0.001781 |
| allocateAndConstants | 0.000877 | 0.000886 |
| stateUpload | 0.027954 | 0.024312 |
| submit | 0.067284 | 0.040398 |
| waitAndCurrentDownload | 21.121323 | 20.360928 |
| stateAndSupportReadback | 0.012367 | 0.012853 |

Critical ranks: separate 5, fused 2. Ionic interval totals: 21.440 / 21.304 s. Blocking wait/current download accounts for 98.51% / 95.58% of those totals; submission is 0.314% / 0.190%.

Full-run allocate/constant scope was approximately1.48/1.35s, but its 11–55ms contribution is below0.001s. Its full total is dominated by startup; do not infer recurring per-step allocation cost from that total.

The dominant host scope waits for outstanding device work. It includes kernel execution and MPS/device scheduling, as well as the copy; it is not an isolated bandwidth measurement. Submission is already cheap at this workload, so halving launches does not imply a large end-to-end gain. A CUDA timeline is needed to separate kernel execution, queueing and transfer duration. See [NVIDIA’s explanation of overhead and latency](https://developer.nvidia.com/blog/understanding-the-visualization-of-overhead-and-latency-in-nvidia-nsight-systems/).

All required tests completed: kernel parity, three full55ms pairs, original-build parity, matchedCPU/GPU parity, SBDF2 prediction-path parity, and corrected diagnostic-output parity. No jobs remain running or pending for this experiment. Normal install and accuracy-study library remain unchanged.

Keep `batchedRushLarsenFusion` defaultfalse: the measured median gain is0.83%, with one pairregression. Opt-in fusion is valid numerically, but this experiment does not establish a robust10%gain. Next performance investigation should separate device execution/MPS scheduling in the dominant wait interval, retaining fixednumerical settings and the established workload. Higher-rank winner timings remain separate outstanding work.

## Follow-up: waiting decomposed with an all-client CUDA trace

[Timeline report](GPU_EP_GPU_TIMELINE.md) captures all24MPIclients at the same
numericalsettings and verifies traced/untraced output parity. Actualcurrent
copy is about0.005seconds versus21seconds ofcritical-rank blockingwait after
startup. Mostpre-copytime accompanies otherdevicework; it isnot isolated
transfer cost orproven avoidableMPSoverhead. Bothfused/separatecaptures show
this. Tracing perturbsCPUdiffusion/queueing, so useunprofiled fusion timings
forperformance claims. The nexthybridopportunities are multi-substepfusion,
GPUbatch aggregation, and overlap ofindependentCPU preparation.
