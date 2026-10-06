# TNNP CPU and one-GPU rank-scaling repeat

Date: 2026-10-06. Completed core-performance study, separate from accuracy.

## Main finding

For this TNNP workload, **CPU/48 is the fastest measured configuration in every
retained pair**, approximately 19% less time than GPU/48 and 21% less than GPU/24.
GPU/48 has only a 2.5% median elapsed advantage over GPU/24, with mixed pair
ordering and overlapping ranges. The GPU-only choice remains unresolved under
the existing 3%/paired-consistency selection rule.

This is a plateau for the current one-GPU execution layout on this mesh/settings,
not proof that implementation improvements or untested higher CPU ranks cannot
help. CPU-only still benefits substantially from increasing 24→48 ranks.

## Protocol

| Item | Setting |
|---|---|
| Ionic model | TNNP, 17 states; `TNNPcompactBatched` |
| Mesh | 52,500 cells, 350×150×1, 20×3×1 mm slab |
| Integration | Euler ODE with Godunov coupling |
| Outer dt / ionic controls | 2 µs / five substeps of 0.4 µs |
| Diffusion | Implicit `backward`, matching the preceding Bueno calibration |
| Duration / measurement | 400 updates = 0.8 ms; final 200 updates = 0.4 ms timed |
| Variants | Batched CPU and fused Euler GPU |
| Resources | One 48-core Slurm allocation; 1/24/48 MPI workers; one GPU/private MPS |
| Repetition | One discarded pair and three retained pairs, backend order rotates |
| Precision | Float64 |
| Library | Existing isolated `lib-profile/libionicModels.so`, SHA256 `56d7814ee8867a1f3ef759afb45e5c4680cb2959a8e1dc942d9b5253770355cb` |
| Immutable benchmark | `frozen-4c8c95d7` |

Backward diffusion here does not mean SBDF2 ionic-current coupling. The test
reuses the earlier fixed-work fixture; it is not a new activation/CV convergence
study or a matched-accuracy comparison against the optimized TWorld RL point.
TNNP Euler fusion is already implemented and was enabled for GPU cases.

## Full timing and phase table

Values are medians across three retained repetitions, in seconds per final
200 updates. Typical ionic time is the rank median, then the repetition median.
Phase maxima can belong to different ranks and must not be summed as elapsed time.
All per-rank phase records and costs on the elapsed-critical rank are retained.

| Backend | MPI ranks | Solver elapsed | Retained range | Max ionic | Typical ionic | Max CPU diffusion |
|---|---:|---:|---|---:|---:|---:|
| CPU | 1 | 47.304172 | 46.913388–48.262010 | 39.256374 | 39.256374 | 7.553351 |
| CPU | 24 | 2.318396 | 2.316669–2.349850 | 1.704117 | 1.671831 | 0.598061 |
| CPU | 48 | 1.439553 | 1.405685–1.506554 | 0.866590 | 0.832437 | 0.579307 |
| GPU fused | 1 | 9.718179 | 9.594956–9.881337 | 1.456904 | 1.456904 | 7.885589 |
| GPU fused | 24 | 1.822943 | 1.798318–1.830571 | 1.198219 | 1.158706 | 0.597676 |
| GPU fused | 48 | 1.776629 | 1.776626–1.813211 | 1.224491 | 1.168084 | 0.587048 |

## What changes from 24 to 48 ranks?

- CPU elapsed: **2.318→1.440 s**, about **38% lower**.
- Typical CPU ionic work: **1.672→0.832 s**, almost exactly halved.
- CPU diffusion maximum: **0.598→0.579 s**, only about **3% lower**.
- GPU elapsed: **1.823→1.777 s**, only **2.5% lower**, not consistently ordered.
- Typical GPU ionic stage: **1.159→1.168 s**, essentially flat (+0.8%).
- Maximum GPU ionic stage: **1.198→1.224 s**, about 2.2% higher.
- CPU diffusion in GPU runs: **0.598→0.587 s**, about 1.8% lower.

This largely matches the user's fixed-GPU expectation for ionic time. The missing
large hybrid speedup comes from CPU diffusion not scaling materially further,
while the CPU-only configuration still gains by parallelizing its ionic work.
Having one GPU fixes accelerator capacity, but changing MPI count also changes
GPU client count, local batch size and submission count. These are coupled knobs.

The CPU-only speedup is not evidence that the CPU part of the hybrid solver
must improve by the same amount: CPU ionic work is absent from that hybrid part.
The GPU still accelerates ionic work relative to one CPU core, but aggregate
48-core CPU execution outperforms the one-GPU hybrid configuration here.

## Comparison with the preceding Bueno repeat

Both repeats use the same mesh, steps, outer dt, ionic substeps and solver fixture.
Their allocations/timing dates differ; numerical models and cell trajectories
also differ. This is an execution comparison, not a model-accuracy comparison.

| Model | CPU/24 elapsed | CPU/48 elapsed | Fused GPU/24 | Fused GPU/48 |
|---|---:|---:|---:|---:|
| Bueno–Orovio, 4 states | 0.879 | 0.727 | 0.764 | 0.830 |
| TNNP, 17 states | 2.318 | 1.440 | 1.823 | 1.777 |

TNNP makes ionic work much more visible than Bueno, but GPU ionic time remains
nearly flat across rank counts. State count alone does not determine execution
cost; RHS operations, support storage and kernel organization matter.
The old four-model study includes Gaur (29 states) and TWorld (93 states).

[Rank/phase plot PNG](/home/simao/cardiacFoam-runs/electrophysiology-tnnp-ranks-20261006/MODEL_RANK_SCALING.png)
· [PDF](/home/simao/cardiacFoam-runs/electrophysiology-tnnp-ranks-20261006/MODEL_RANK_SCALING.pdf).

## CPU solves and topology diagnostics

Every retained 24/48-rank CPU/GPU case had **1200 voltage solves and 2400 linear
iterations** in its final 200 updates. This is six voltage solves per outer step;
the count does not halve when adding ranks. Local matrix work shrinks, while
collectives, halo exchanges, assembly/control and output retain overhead.
The phase counters do not yet separate communication from local arithmetic.

All 24 workers were on GPU-local socket 0/NUMA 0. At 48, 24 workers were local and
24 were on socket 1/NUMA 1. The GPU is attached to NUMA 0. GPU/48 ionic stragglers:

| Retained pair | Rank | CPU | Socket/NUMA |
|---:|---:|---:|---|
| 1 | 22 | 80 | 0/0, local |
| 2 | 41 | 171 | 1/1, remote |
| 3 | 39 | 169 | 1/1, remote |

Two of three are remote; one is local. Thus remote locality remains a candidate
influence, not a universal explanation. The preceding Bueno repeat had all
three fused/48 stragglers on the remote socket. A rank-to-socket placement
control is needed before a causal conclusion.

## Validation and artifacts

All 24 executions completed. All CPU/GPU serial andMPI state/field checks passed;
maximum serial state difference was 1.990e-13. All rank bindings were verified.
All 8 parallel GPU cases had their full 24/48 process ID sets observed concurrently
in the MPS monitor. See `pipeline/backend-confirmation.json`.

Generated mesh/field data was pruned only after parity and phase exports. Logs,
inputs, all rank phase records, bindings, hashes, MPS evidence and cleanup
manifests remain in:
`/home/simao/cardiacFoam-runs/electrophysiology-tnnp-ranks-20261006`.

`pipeline/results.json`, `summary.json/.csv`, `cpu-topology.csv`,
`allocated-cpus.json` and the PNG/PDF plot provide the consolidated evidence.
The generic plotter is `setup/plot_model_rank_check.py` under the parity tutorial.
Job 10364 completed; no study jobs remain. No production CUDA/numerical code or
normal install changes were made by this repeat.

## There is still room to investigate improvements

A lack of scaling gain from more ranks is not an implementation ceiling.
The measured costs point to controlled tests of:

1. NUMA placement at fixed rank count/decomposition and GPU clients.
2. CPU communication versus local solver work, including potentially redundant
   nonorthogonal correction loops on this orthogonal case, with parity checks.
3. Multiple ionic substeps within one kernel and safe reuse of voltage-only factors.
4. Larger GPU batches/fixed GPU client count while CPU MPI rank count changes.
5. Overlap of eligible CPU preparation with GPU work before collecting current.

[Controlled next-experiment plan](GPU_EP_NEXT_CORE_EXPERIMENTS.md) describes
the hypotheses and checks. These experiments are not launched by this report.
GPU diffusion remains a separate architectural benchmark. There are no 96-rank
results for this workload, so this repeat does not prove that CPU-only 96 cannot
improve or that any GPU layout will benefit from 96 clients.

Related: [Bueno repeat](BUENO_GPU_MPI_SCALING_CHECK.md),
[GPU timeline](GPU_EP_GPU_TIMELINE.md), [full accuracy/performance](GPU_EP_ACCURACY_PERFORMANCE_REPORT.md),
[earlier execution calibration](GPU_IONIC_EXECUTION_PIPELINE.md).
