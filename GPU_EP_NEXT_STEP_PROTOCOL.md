# Next electrophysiology core experiment: correction-loop control

Prepared 2026-10-07. This is an execution/solver-control experiment. The
accuracy reference and production defaults remain the recorded baseline.

## Order of work

1. Test potentially redundant nonorthogonal correction loops.
2. Isolate CPU/GPU NUMA locality at fixed rank count and decomposition.
3. Test more ionic substeps within one kernel, then GPU batch/client aggregation.
4. Evaluate GPU diffusion as a separate architectural experiment after these costs
   are understood. A measured scaling plateau is not an implementation ceiling.

This order prioritizes a small, directly testable change: the orthogonal slab
currently performs six voltage solves per timestep, and CPU diffusion barely
improves beyond 24 ranks. Removing repeated work may matter more than adding ranks.

## Experiment 1: change one solver control

| Control | Baseline | Candidate |
|---|---|---|
| nNonOrthogonalCorrectors | 2 | 0 |
| Linear tolerance | 1e-15 | 1e-15 |
| Linear relative tolerance | 0 | 0 |
| PIMPLE residual control | 1e-6 | 1e-6 |
| Outer timestep, ODE method/substeps | Fixed | Identical |
| Mesh, conductivity, stimulus, initial conditions | Fixed | Identical |
| GPU fusion and CPU allocation | Fixed | Identical |

Do not change the outer-corrector limit or linear tolerance in this experiment.
A reduction from six to two voltage solves is a hypothesis to verify from logs,
not an assumed speedup. Applicability is limited to this tested geometry/operator.

## First workload: selected TWorld GPU operating point

- 52,500 cells, same physical slab and stimulus.
- Godunov/Rush–Larsen; outer timestep 25 µs; four ionic substeps of 6.25 µs.
- One GPU/private MPS, 24 MPI ranks with recorded affinity.
- Fix validated Rush–Larsen fusion on for both baseline and candidate; detailed
  CUDA profiling off for the performance repetitions.
- Keep the existing isolated library. This first test requires no new CUDA kernel.

### Gate A: short validation

Run both controls over 4 ms. Compare full saved voltage/current/activation fields
and all final ionic states with the established strict parity tolerances. Record
voltage solve and linear-iteration counts. Stop this candidate if the validation
fails; inspect nonorthogonal/anisotropic terms and solver dependencies.

### Gate B: full-duration validation and timing

After the short check passes, run both controls over the same 55 ms window:
three matched baseline/candidate pairs, alternating execution order. Reuse the
same allocation/core mapping within each pair. Compare full field/final-state
outputs for every pair, plus downstream activation/CV against the existing
finest reference h2-halfdt. Missing activation events or nonfinite outputs fail.

Record walltime, ionic/diffusion phase time, solve/iteration count, per-rank
spread and IO. Use costs on the elapsed-critical rank when decomposing total
runtime; independent phase maxima are not additive. Keep all paired timings.

A successful candidate needs numerical agreement, preserved acceptance and a
repeatable reduction in diffusion/whole-solver cost. Do not change production
or tutorial defaults until the result and applicability are reviewed.

## Follow-up workload: selected TNNP CPU configuration

Repeat the solver-control comparison for TNNP/48 CPU workers, Euler outer 2 µs,
five ionic substeps of 0.4 µs, same mesh. Start with the matched 400-update
calibration and three retained pairs, then extend validation to a suitable
activation-duration run before applying the setting broadly. This is parity
against its baseline, not a new claim of TNNP spatial/time convergence.

The TWorld and TNNP controls have different methods and diffusion discretizations;
report them independently. Compare old/new settings within each workload.

## Follow-up 2: independent NUMA control

Keep 48 MPI workers, the mesh decomposition, numerical settings and GPU client
count fixed. Swap which ranks use GPU-local versus remote-socket allocated cores.
Rotate order and repeat. Record service affinity and per-rank delays. This tests
whether stragglers follow locality rather than their spatial partition.

Use only the allocation's CPUs. Changing rank count at the same time would
confound locality with batch size, communication and GPU submission count.

## Follow-up 3: GPU execution structure

First prototype a cell kernel that processes all ionic substeps plus final
current in the same numerical order. Preserve heterogeneous constants, voltage
handling, final support/rates, IO and state export. Validate kernel and full-solver
parity, then benchmark untraced pairs. Launch reduction alone is not proof of gain.

After that, prototype a fixed GPU client count serving more CPU MPI ranks.
Account for gather/scatter, residency, restart and state access. Followers must
receive GPU-computed results rather than silently using CPU integration.

## Reviewable implementation preparation

Before launching experiment 1, add an explicit nonorthogonal-corrector option to
the isolated case runner and record it in metadata. The parity checker must allow
only that named fvSolution entry to differ; all other solver/physical inputs and
field/state tolerances remain checked. Retain both input dictionaries and hashes.
The benchmark runner must persist each completed pair and reuse validated
exports after an analysis interruption. Place results in a new study directory.

Suggested result columns: workload, ranks, correction count, timestep/substeps,
voltage solves, linear iterations, walltime, ionic/diffusion costs, activation/CV
errors and strict parity result. No numerical-timestep gain is called a GPU gain.

## Current state

The protocol is prepared. No correction-loop, locality or batching jobs were
submitted while writing it. Completed accuracy/rank/fusion/timeline datasets
remain available. No 96-rank optimality or full-GPU speedup has been established.

Related: [controlled hypotheses](GPU_EP_NEXT_CORE_EXPERIMENTS.md),
[TNNP results](TNNP_GPU_MPI_SCALING_CHECK.md),
[GPU timeline](GPU_EP_GPU_TIMELINE.md),
[accuracy/performance report](GPU_EP_ACCURACY_PERFORMANCE_REPORT.md).
