# 48 MPI ranks sharing one GPU: TWorld Euler/Godunov

**CPU placement qualification (2026-10-04, resumed work):** the launcher used
here did not verify that MPI affinity matched Slurm's reserved CPUs. A later
live probe found ranks bound outside their allocation on this `task/none`
node. Keep these timings as observed shared-node results, with possible
cross-job CPU contention; repeat with the corrected allocation-aware launcher
before using the speedup or 24/48 plateau as a controlled scaling conclusion.
Numerical parity and the observation of 48 simultaneous MPS clients remain
valid. See [the placement correction](GPU_CPU_PLACEMENT_FIX.md).

The goal is to parallelize the CPU diffusion work while keeping ionic
throughput efficient on one GPU. More MPI ranks reduce each rank's ionic
batch size; they do not add GPU capacity. The useful result is the fastest
whole electrophysiology solve at fixed global work, with numerical parity.

## Conditions and numerical checks

Job 10028 used the main partition on xenosim with 48 real Slurm tasks,
one CPU per task, and one RTX 4000 Ada GPU. The dev partition's 24-CPU
allocation limit does not apply to main. The same isolated ionic library
from `178086cf` ran all cases; both mode metadata files contain identical
library hashes. Conditions were 52,500 global cells, Euler/Godunov, five
ionic substeps, a 2 microsecond timestep, and 1,000 tissue updates.

Normal CUDA and private MPS were tested sequentially at 1, 24 and 48 ranks.
Each configuration had one discarded and one retained untraced run. CPU
resources were shared with other jobs; these measurements do not provide
confidence intervals or a universal optimal rank count.

All reconstructed Vm, ionicCurrent and activationTime checks passed against
serial CUDA, and every ionic state passed comparison using cellProcAddressing.
Normal and MPS saved states are byte-identical at the same decomposition
for all three rank counts. The MPS monitor captured 48 simultaneous clients;
the private service shut down after the test. GPU compute mode and power
settings were unchanged.

## Whole-run and sustained throughput

The sustained window is the final 500 updates, measured between profiling
snapshots. It excludes initialization and includes one output period.

| MPI ranks | Normal wall (s) | MPS wall (s) | Normal final 500 updates (s) | MPS final 500 updates (s) | MPS million cell updates/s |
|---:|---:|---:|---:|---:|---:|
| 1 | 64.310 | 60.938 | 29.520 | 28.254 | 0.93 |
| 24 | 95.792 | 23.680 | 44.511 | 9.114 | 2.88 |
| 48 | 186.124 | 28.600 | 86.727 | 9.395 | 2.79 |

48 ranks work. Without MPS, the steady window is 2.94 times slower than
one rank; the fixed total work is fragmented into many inefficient GPU
batches. With MPS, 48 ranks are 9.23 times faster than normal CUDA at that
same decomposition. MPS provides cooperating processes with shared GPU
scheduling resources; see [NVIDIA's architecture description](https://docs.nvidia.com/deploy/mps/architecture.html).

MPS throughput plateaus between 24 and 48 ranks. The sustained difference
is about 3%, while the whole-run difference is about 21%; initialization,
MPI startup and early updates account for much of that distinction. The
current evidence favors 24 ranks for this case, with 48 delivering similar
steady throughput. Repetitions are needed to resolve a small steady difference.
This is a strong-scaling result for this mesh/model, not a restriction on
using 48 ranks for other mesh sizes or models.

The old `benchmarkGPU/BENCHMARK_ANALYSIS_2026-06-28.md` also reported the
problem: its 48-rank TWorld GPU case spent 1,911.90 of 2,138.60 seconds in
the ionic phase. Those runs used Rush–Larsen and different timesteps; use
the new measurements for current Euler/Godunov decisions.

## Where the time goes

The following scopes all come from the **same rank with the longest elapsed
window** in each retained run. This avoids adding unrelated phase maxima.
They are wall-time scopes and include waiting; they are not pure CPU or GPU
arithmetic counters.

| Mode | Ranks | Elapsed (s) | Ionic (s) | Diffusion (s) | Outside both (s) |
|---|---:|---:|---:|---:|---:|
| Normal | 1 | 29.520 | 9.706 | 18.725 | 1.089 |
| Normal | 24 | 44.511 | 38.047 | 5.198 | 1.265 |
| Normal | 48 | 86.727 | 67.138 | 18.941 | 0.648 |
| MPS | 1 | 28.254 | 9.701 | 17.458 | 1.094 |
| MPS | 24 | 9.114 | 7.385 | 1.509 | 0.220 |
| MPS | 48 | 9.395 | 7.614 | 1.638 | 0.143 |

At one rank, CPU diffusion dominates. At 48 ranks with MPS, about 81% of
the elapsed window is in the ionic scope, about 17% in diffusion, and 2%
outside both. The ionic scope includes RHS/update kernels, host/device
transfers and CUDA synchronization.

Nested diffusion scopes provide a further distinction:

| Mode/ranks | Diffusion outside fvMatrix solve (s) | fvMatrix solve outside ldu solver (s) | ldu solver (s) |
|---|---:|---:|---:|
| Normal/1 | 13.840 | 0.419 | 4.466 |
| Normal/48 | 5.423 | 0.125 | 13.392 |
| MPS/1 | 12.933 | 0.423 | 4.102 |
| MPS/24 | 0.964 | 0.098 | 0.446 |
| MPS/48 | 0.711 | 0.094 | 0.833 |

At one rank, most diffusion time lies outside the linear solver. Matrix
assembly, field/boundary updates and related operations need separate
profiling before attributing that remainder. A GPU linear solver alone
would leave much of this CPU scope.

At 48 ranks without MPS, solver scope time includes MPI synchronization
with late ranks. Its large reduction under MPS is consistent with removal
of GPU-induced rank staggering, not GPU acceleration of the CPU matrix
solver. MPI waiting has not been isolated as its own counter.

## Separate short CUDA trace

Job 10029 traced a discarded 100-update run at 1 and 48 ranks, then ran an
untraced repetition. Kernel counts were complete: 1,200 and 57,600. The
trace contained one and 48 process/context pairs, respectively.

| Metric, 100 updates | 1 rank | 48 ranks |
|---|---:|---:|
| GPU memcpy records | 207 | 9,936 |
| Total copied bytes | 353,642,192 | 353,745,216 |
| Sum GPU memcpy durations (s) | 0.0920 | 0.0295 |
| Sum synchronous cudaMemcpy caller lifetimes (CPU-rank seconds) | 2.023 | 656.815 |
| Sum cudaLaunchKernel caller lifetimes (CPU-rank seconds) | 0.011 | 3.718 |

The byte volume remains essentially fixed, but calls fragment across ranks.
GPU memcpy activity is short; blocking copy APIs spend far more time waiting
for the stream's preceding work. Together with the MPS improvement, this
points toward kernel scheduling/context contention and small batches rather
than transfer bandwidth as the leading problem for this workload. Device
memory traffic inside kernels is a separate question and remains unprofiled.

GPU kernel lifetime sums require particular care: at 48 ranks, they total
412.8 seconds inside a 21.56-second first-to-last-kernel interval. Context
contention/descheduling can extend kernel lifetimes. These overlapping
intervals cannot be summed into useful GPU computation time. Their union
is 17.08 seconds, which measures kernels in flight, not SM occupancy.

A live normal-mode observation showed 48 CUDA processes using 192 MiB each,
9,492 MiB total device usage out of 20,475 MiB, and reported GPU utilization
of 100%. Device memory capacity was sufficient for this mesh. That utilization
sample does not establish full SM occupancy or efficient arithmetic throughput.

## Why test block sizes next

The 48-rank x-strip decomposition has 1,050–1,200 cells per rank. Each RHS
launch has only five blocks with the current 256-thread configuration,
compared with 206 blocks for the full mesh. The TWorld RHS still declares
255 registers/thread. Smaller blocks could give the scheduler more blocks
to distribute and more opportunities to pack work from different MPS clients.
This is a testable hypothesis, not a demonstrated fix.

Compare 64/128-thread blocks with 256 at 24 and 48 ranks under MPS, keeping
the mesh, equations, timesteps and library precision fixed. Judge sustained
system cell updates/s and numerical parity over repeated untraced runs.
If the result is flat, prioritize RHS resource use and Euler fusion/stage
organization. A longer-term alternative is fewer GPU clients aggregating
work from more CPU ranks; that adds communication and must be measured.

Detailed SM occupancy, FP64/memory stalls and actual spill traffic have not
been measured. Correction (2026-10-05): Nsight Compute is installed outside PATH, but the compatible version reports `ERR_NVGPUCTRPERM`; see [resource investigation](GPU_EP_HARDWARE_RESEARCH.md). The current characterization
identifies elapsed-time scopes and the contention penalty; it does not yet
provide a complete hardware compute breakdown.

Local evidence under `/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`:
`single-gpu-48-{normal,mps,profile}`, `single-gpu-48-phases.json`,
`single-gpu-48-mode-parity.json`, `single-gpu-48-cuda-timeline.json`, MPS logs,
metadata/library hashes, CUDA CSV reports and profiling snapshots. Large
fields, meshes and raw traces are removed after these checks are preserved.
The reusable `summarize_single_gpu_profiles.py` exports all rank scopes and
selects the critical rank without needing a GPU allocation.
