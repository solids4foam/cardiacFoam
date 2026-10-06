# Next controlled electrophysiology core experiments

Keep accuracy and implementation performance separate. Use the accepted TWorld
Godunov/Rush–Larsen 25 µs/four-substep point for full-run implementation
validation. Use the matched 52,500-cell Euler calibration for short rank/model
controls. Do not mix their timings or claim candidate gains before testing.

## Evidence already available

- TWorld current transfer is about 0.005 s versus 21 s of critical-rank wait after
  startup. The GPU is doing required work for shared clients during most of that wait.
- Halving Rush–Larsen kernel launches gave only 0.83% median full-run reduction,
  with one paired regression. Host submission is not the major cost at that point.
- Bueno and TNNP typical GPU ionic time is nearly flat from 24→48 clients.
  CPU diffusion also changes little, while CPU ionic work scales well.
- Some GPU clients become late. NUMA placement is associated with several tails,
  but has not been isolated as their cause.
- The orthogonal calibration fixture performs six voltage solves per outer step,
  with two nonorthogonal correctors. Redundant work is a testable hypothesis.
- More MPI ranks also means more GPU clients in the current architecture.
  Fixed-GPU-client CPU scaling is not tested. No 96-rank ceiling was established.

## 1. Independent CPU locality control

Preserve model, rank count, mesh decomposition, numerical controls, one GPU/MPS
and the allocated CPU set. Swap rank-to-socket placement inside that allocation
and rotate order over repeats. Check whether late ionic rank indices follow the
remote socket rather than spatial partition. Record GPU-service affinity too.
Use only allocated cores. No new physics or CUDA algorithm is required.

If locality changes critical ionic/elapsed time consistently, improve placement
or route GPU submissions through local workers before interpreting rank plateaus
as device-capacity limits. Correlation alone is not enough.

## 2. CPU diffusion communication versus local work

Add supported OpenFOAM/Pstream communication profiling to short matched controls.
Record local matrix/solver work, global reductions, halo exchanges/waits and IO.
Keep instrumented timings separate from unprofiled benchmark repetitions.

Communication dominance favors decomposition, solver-control and collective/
overlap work. Local arithmetic dominance favors matrix reuse or solver kernels.
A CPU-only diffusion plateau cannot be assigned entirely to ionic GPU scheduling.

## 3. Orthogonal-case correction-loop control

Compare `nNonOrthogonalCorrectors 2` with 0 at the same timestep, ODE method/
substeps, linear tolerance and PIMPLE residual control. Retain the baseline.
The candidate must pass strict field/final-state parity and activation/CV checks
over the full 55 ms accepted workload. Measure actual solve/iteration counts.

Do not relax linear tolerances in the same experiment or assume this change is
valid for nonorthogonal/anisotropic cases, bidomain coupling or other domains.
This is solver-control work, not a GPU kernel speedup. A general linear-monodomain
shortcut would need a separate applicability and dependency audit.

## 4. More ionic work per kernel

At Godunov's prescribed voltage, each cell's ODE substeps are independent of
other cells until the voltage solve. Test a cell kernel processing all substeps
and final current in the same order. Audit voltage-only factors that can be
reused without changing rates. Retain final support/rates and heterogeneous
constant semantics.

Check partial blocks, activated states, stimulus boundaries, host/device
continuity, final state/current parity and full-solver outputs. Measure unprofiled
repeats. Reducing launches does not guarantee improvement: register pressure,
spills and execution overlap can change. Start with Godunov; SBDF2 predictor
behavior is a separate extension with its own checks.

## 5. CPU ranks separate from GPU clients

Prototype GPU batch aggregation/service groups while keeping CPU decomposition
fixed. Compare 24/48 CPU workers with a fixed GPU client count and identical
cell workload. Leaders may serve followers' ionic data; followers must not
silently switch to CPU integration. Account for gather/scatter cost and state export.

Initial states/constants, voltage updates, current returns, dirty flags,
restart/IO and all state access must remain correct. This requires class/protocol
work; it is not a CUDA_VISIBLE_DEVICES toggle. Larger batches may improve device
use, but other clients' useful work does not disappear.

## GPU diffusion remains a separate architectural experiment

A GPU voltage/linear-solver path can address CPU communication/gaps, but adds
device work and does not remove ionic calculations. Compare matched accuracy/
settings, including assembly, preconditioning, transfers/residency and total time.
Do not convert Nsight idle fractions into a predicted full-GPU speedup: tracing
changed CPU diffusion time substantially. Use unprofiled measurements for claims.

Related: [accuracy/performance](GPU_EP_ACCURACY_PERFORMANCE_REPORT.md),
[RL fusion](TWORLD_GPU_RUSH_LARSEN_FUSION.md), [timeline](GPU_EP_GPU_TIMELINE.md),
[Bueno](BUENO_GPU_MPI_SCALING_CHECK.md), [TNNP](TNNP_GPU_MPI_SCALING_CHECK.md).
These tests are proposed; no additional jobs were launched to write this plan.
