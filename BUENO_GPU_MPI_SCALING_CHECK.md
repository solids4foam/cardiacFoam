# Bueno–Orovio: CPU and one-GPU scaling at 24/48 MPI ranks

Date: 2026-10-06. Focused repeat of the earlier reduced-model execution study.
This is a fixed-work core-performance check, not a new accuracy/reference study.

## Main findings

The user's ideal hybrid expectation is correct: if the GPU contribution remains
constant and CPU diffusion becomes faster, whole-solver time should decrease.
The repeat shows why that expectation does not fully materialize here:

- Typical GPU ionic time remains nearly constant at 24/48 clients.
- CPU diffusion stops improving beyond 24 ranks, including in the CPU-only case.
- Some GPU clients become slower at 48 ranks, increasing critical ionic time.
- The 48-rank case also changes CPU topology: half its workers are on the socket
  remote from the GPU. All three fused-48 ionic stragglers are on that socket.
  This association warrants a locality control; it is not proof of root cause.

CPU/48 has the lowest measured median overall. FusedGPU/48 is slower than
fused GPU/24 in all three retained pairs. Separate GPU results are closer/variable.
CPU/48 versus GPU/24 is not consistently ordered across all pairs, so the pipeline
leaves the overall and GPU-only recommendations unresolved despite median winners.
No production backend/fusion setting was changed.

## Protocol and scope

| Item | Setting |
|---|---|
| Model | Bueno–Orovio, four states, compact batched implementation |
| Mesh | 52,500 cells, 350×150×1, same 20×3×1 mm slab |
| Integrator / coupling | Euler ionic integration / Godunov coupling |
| Outer dt | 2µs |
| Ionic integration | Five substeps, each 0.4 µs |
| Diffusion discretization | Implicit `backward`, as in the prior calibration fixture |
| Duration | 400 updates = 0.8 ms; not a full activation/CV study |
| Timing interval | Final 200 updates = 0.4 ms, excluding startup/first half |
| Variants | BatchedCPU, fused GPU Euler, separateGPU Euler |
| MPI ranks | 1 for serial controls; 24 and 48 for scaling |
| Repetitions | One discarded outer pair, three retained pairs; variant order rotates |
| Allocation | One 48-core Slurm allocation, recorded rank affinity, shared node |
| GPU | One RTX 4000 Ada with private MPS; no tracing |
| Library | Existing isolated `lib-profile/libionicModels.so`, SHA256 `56d7814ee8867a1f3ef759afb45e5c4680cb2959a8e1dc942d9b5253770355cb` |

Backward diffusion here is not SBDF2 ionic-current extrapolation. Current/source
coupling remains Godunov. The TWorld accuracy study used Euler diffusion for
Godunov; therefore compare ranks/backends within this Bueno study, not absolute
model-fidelity or matched-accuracy speedups against TWorld.

All 36 executions completed:3variants×3rankcounts×4outer pairs. All MPI
state/fieldchecks and 8 CPU/GPU serial comparisons passed. Maximum serial state
error was 9.104e-15. Every GPU 24/48 case was independently verified against its
actual process IDs in the MPS monitor:16/16 complete concurrent-client groups.
Generated mesh/results fields were pruned only after parity and phase exports.

## Full timing/phase table

These are medians across three retained repetitions, in seconds for 200 updates.
Elapsed time is the maximum-rank solver interval. Typical ionic means the
median across ranks for a repetition, then median across repetitions. Ionic/diffusion
maxima can belong to different ranks and must not be added as elapsed time.

| Variant | Ranks | Elapsed median | Retained range | Max ionic | Typical ionic | Max CPU diffusion |
|---|---:|---:|---|---:|---:|---:|
| CPU | 1 | 15.102660 | 14.956692–15.369247 | 6.942939 | 6.942939 | 7.806875 |
| CPU | 24 | 0.878607 | 0.864498–0.937916 | 0.315914 | 0.300789 | 0.532592 |
| CPU | 48 | 0.727426 | 0.710643–0.774288 | 0.183205 | 0.152287 | 0.544233 |
| GPU fused | 1 | 8.428593 | 8.309148–8.536777 | 0.224889 | 0.224889 | 7.779467 |
| GPU fused | 24 | 0.764142 | 0.751030–0.768495 | 0.165964 | 0.162781 | 0.536756 |
| GPU fused | 48 | 0.829772 | 0.829764–0.843341 | 0.206364 | 0.165523 | 0.605724 |
| GPU separate | 1 | 8.383525 | 8.123801–8.570746 | 0.227376 | 0.227376 | 7.810102 |
| GPU separate | 24 | 0.810861 | 0.735735–0.833729 | 0.166603 | 0.163064 | 0.598595 |
| GPU separate | 48 | 0.785852 | 0.747966–0.794508 | 0.183711 | 0.176884 | 0.541008 |

## How this answers the scaling expectation

For CPU-only execution, 24 → 48 ranks reduces elapsed median by 17.2%.
Typical CPU ionic time almost halves, 0.300789 → 0.152287 s. But diffusion remains
approximately flat, 0.532592 → 0.544233 s, so the CPU portion does not uniformly halve.

For fused GPU execution, typical ionic time changes only 0.162781 → 0.165523 s
(+1.7%). That agrees with the expectation of similar global GPU work. However,
critical ionic time increases 0.165964 → 0.206364 s (+24.3%), diffusion-phase maximum
increases 0.536756 → 0.605724 s, and elapsed increases 0.764142 → 0.829772 s (+8.6%).
All three paired fused-48 elapsed samples are slower than their fused-24 counterparts.

For separate GPU execution, elapsed medians are 0.810861 → 0.785852 s (3.1% lower),
with overlapping ranges and mixed pair ordering. We do not claim that 48 GPU clients
always reduce performance. Kernel organization, rank tails and CPU-phase variation
matter; GPU scaling is not simply inverse to CPU rank count.

At matched 48 ranks, CPU is faster than both GPU variants in all three pairs. Across
available configurations, CPU/48 versus fused GPU/24 has only a 4.8% median advantage
and one paired reversal. More samples/locality controls are needed before choosing
a global default for this model and mesh.

[Scaling figure PNG](/home/simao/cardiacFoam-runs/electrophysiology-bueno-ranks-20261006/BUENO_RANK_SCALING.png)
· [PDF](/home/simao/cardiacFoam-runs/electrophysiology-bueno-ranks-20261006/BUENO_RANK_SCALING.pdf).

## CPU and GPU parallelism are coupled in the current code

Every MPI rank creates its own GPU client. At fixed global 52,500 cells, 24 → 48
ranks approximately halves local batch size, 2188 → 1094 cells on average, but
also doubles GPU submission/copy operation counts. Fused Bueno with five
substeps requires six launches per rank per outer step: 144 global launches at
24 ranks, 288 at 48. Separate execution requires 288/576. Actual cell work and
total current payload remain constant. MPS enables concurrent clients but does
not guarantee constant stage cost as clients and batch shape change.
[NVIDIA MPS overview](https://docs.nvidia.com/deploy/mps/latest/index.html).

The ideal experiment—more CPU ranks with a fixed GPU client count—requires a
separate batching/service mechanism. It has not been implemented or tested here.
Disabling GPU on half the ranks would not be an equivalent all-GPU ionic experiment.

## CPU diffusion does not scale indefinitely either

This fixed mesh has about 1094 cells per rank at 48 ranks. The case uses PCG/DIC,
linear tolerance 1e-15, nonorthogonal correctors 2 and PIMPLE residual control
1e-6. The maximum outer-corrector cap 1000 is not 1000 iterations in these runs;
observed convergence requires two outer iterations, yielding six voltage solves
per outer step with the nonorthogonal loop.

Across all three retained pairs, all variants and 24/48 ranks, the final 200
updates have **1200 Vm linear solves and 2400 linear iterations**. A changed
iteration count therefore does not explain the CPU plateau. Local work shrinks,
but reductions, halo exchanges and solver-control/assembly work remain. PCG
uses parallel reductions: [OpenFOAM PCG documentation](https://doc.openfoam.com/2312/tools/processing/numerics/solvers/cg/rtm/PCG/).

The diffusion profile includes MPI waiting, not just CPU arithmetic. Extra GPU
rank lateness can appear inside another rank's diffusion phase when it reaches
an MPI exchange before other ranks. The current profiles do not separate MPI
communication from local matrix work, so this mechanism remains a hypothesis.
Profile Pstream/linear-solver communication before assigning the plateau entirely
to GPU hardware. Testing unnecessary correction loops on this orthogonal case
is another possible follow-up, with parity/accuracy checks before changing defaults.

## NUMA locality is an additional confound

The actual allocated CPU set gave all 24 workers socket 0/NUMA 0 in 24-rank runs.
At 48 ranks, 24 workers are on socket 0/NUMA 0 and 24 on socket 1/NUMA 1.
`nvidia-smi topo -m` identifies GPU0 as local to CPUs 0–95/NUMA 0.

| Retained pair, fused 48 | Worst ionic rank | Bound CPU | Socket/NUMA |
|---:|---:|---:|---|
| 1 | 40 | 170 | 1/1, remote |
| 2 | 38 | 168 | 1/1, remote |
| 3 | 31 | 161 | 1/1, remote |

All three worst ionic clients are GPU-remote, but batch geometry/spatial state
and context ordering also differ. Do not claim causality from this association.
A useful next control swaps rank-to-socket placement inside an authorized
allocation while preserving rank count, mesh decomposition, numerical settings
and GPU client count. Never repin onto cores reserved by other users. Separately
test CPU-rank/GPU-client decoupling if larger batches promise benefit.

## TWorld comparison: GPU is faster for the same ionic work

For the TWorld 55 ms matched 25 µs/four-substep case at 24 ranks, the CPU ionic
phase maximum is 65.893 s versus 28.124 s for the GPU separate path. Whole CPU
time is 78.559 s versus fused GPU median 41.277 s. GPU ionic work is the larger
remaining stage of the GPU run, but it is not slower than CPU doing the same
ionic calculations. Comparing GPU ionic time with CPU diffusion compares different work.

The cheap-model result does not invalidate TWorld GPU gains. Backend choice
depends on model, mesh, numerical controls, CPU allocation/topology and one-GPU
client layout. No accuracy or general optimal-rank claim is made from this short
Bueno calibration.

## Artifacts and next checks

Root: `/home/simao/cardiacFoam-runs/electrophysiology-bueno-ranks-20261006`.
`pipeline/results.json` and `progress.json` retain raw records/parity/decisions;
`summary.json/.csv` retain medians/ranges. Per-case `result.json` retains all
rank phases. `pipeline/backend-confirmation.json` and MPS snapshots prove the
parallel GPU clients. Input files, library/source hashes, CPU bindings and
cleanup manifests remain.

Job 10359 completed with all checks passed; nothing is running or pending.
Immutable snapshot c5389008. Reused the existing core benchmark, adding
critical-rank/typical-rank phase diagnostics. No production CUDA or numerical
changes and no normal-install rebuild.

Next: independent NUMA/communication controls, then fixed GPU client count
batching or CPU/GPU overlap experiments. These are separate from the outstanding
48/96-rank TWorld winner timings. GPU diffusion remains a separate architectural benchmark.
