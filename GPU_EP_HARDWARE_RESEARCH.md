# Ionic GPU resource investigation — 2026-10-05

Scope: continue TWorld double-precision Godunov/Euler optimization from
`d6df1255`. No integrator, equations, mechanics or precision changes.

## Hardware versus implementation

The evidence does not establish faulty hardware. It establishes an interaction
between a resource-heavy implementation and finite GPU resources. Moving state
loads to their first uses already improved serial ionic time about 3.8% on the
52,500-cell case on the same GPU; the small mesh and critical 48-rank phase did
not show the same consistent improvement. See [paired measurements](TWORLD_GPU_RHS_SCHEDULING.md).

The installed device is an NVIDIA RTX 4000 Ada Generation, driver 575.57.08.
[NVIDIA's Ada guide](https://docs.nvidia.com/cuda/ada-tuning-guide/index.html)
specifies 64K 32-bit registers and 48 resident warps per SM, with a 255-register
per-thread limit. Double-precision values consume two 32-bit registers. Our
one-cell-per-thread TWorld RHS has 93 states plus many intermediate values; both
fused kernels use 255 registers and still spill. This is a software mapping
that encounters a hardware limit, not evidence that all 93 states must remain
resident simultaneously or that spills dominate runtime.

[NVIDIA's capability table](https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/compute-capabilities.html)
lists a 64:1 non-Tensor FP32:FP64 throughput ratio for compute capability 8.9.
That makes double-precision throughput a plausible ceiling on this workstation
GPU. It does not prove our kernel is FP64-throughput bound: memory, special
functions, dependency chains and dispatch also contribute. Tensor-core peak
figures are not a substitute for scalar ionic ODE performance.

At 48 ranks, a 52,500-cell global mesh averages approximately 1,094 cells per
client, whereas the 1,500-cell mesh averages only 31.25. These are averages,
not exact per-rank counts. More CPU ranks divide the same GPU workload and
increase the number of clients; they do not add GPU arithmetic or bandwidth.
[NVIDIA's MPS guidance](https://docs.nvidia.com/deploy/mps/when-to-use-mps.html)
identifies small grids as a potential use case for concurrent clients. Benefits
still depend on work size and contention; there is no universal optimal MPI count.

## Actual profiling access

Earlier notes said Nsight Compute was absent. It is installed outside PATH.
Job 10066 attempted `/opt/nvidia/nsight-compute/2025.4.0/ncu`: it rejected the
installed driver. Job 10067 used the older HPC SDK Nsight Compute: it connected
but returned `ERR_NVGPUCTRPERM`, with no kernels profiled. This is a counter
permission restriction, not a GPU execution failure. NVIDIA documents the
[permission error](https://developer.nvidia.com/ERR_NVGPUCTRPERM).
No driver, administrator setting or system permission was changed.

Achieved occupancy, dynamic spill traffic, stall reasons and FP64 utilization
remain unmeasured. Runtime CUDA occupancy APIs can predict resource-limited
residency without those counters; predictions must not be labelled achieved
occupancy. Instrumented/replayed profiler timings would also need separate
untraced confirmation.

## Research and implications

- [NVIDIA CUDA best practices](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/index.html)
  explains the tradeoff between register use and occupancy. Forcing fewer
  registers can cause extra local-memory traffic or instructions. Higher
  occupancy alone is not a performance objective. This motivates the isolated
  two/three-block launch-bound experiment below.
- [NVIDIA's August 2025 shared-memory spilling work](https://developer.nvidia.com/blog/how-to-improve-cuda-kernel-performance-with-shared-memory-register-spilling/)
  introduces opt-in shared-memory backing for spills in CUDA 13. This is relevant
  because our kernels currently do not use shared memory, but allocating it can
  limit residency. Its reported gains are examples, not predictions for TWorld.
  CUDA 13.1 is installed, but the ordinary CUDA 13 runtime path requires driver
  >=580 under [NVIDIA's compatibility rules](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/index.html);
  the current driver is 575. Do not silently upgrade the runtime or driver.
  CUDA 12.3 is also installed and offers a separate native-sm_89 compiler test.
- [de Lima et al., Computing in Cardiology 2025](https://cinc.org/archives/2025/pdf/CinC2025-376.pdf)
  compares single-A100 MonoAlg3D with CPU-MPI openCARP across three mesh
  resolutions and 18/41-state models, separating ODE/PDE costs. Relative
  performance changes with resolution/model. This supports multi-mesh studies,
  but A100, different solvers and different models prevent transferring its
  speedups to our RTX 4000 Ada/TWorld implementation. Its anatomical comparison
  also uses different mesh constructions, limiting direct equivalence.
- [Zhou et al., TorchCor preprint, October 2025](https://arxiv.org/html/2510.12011v1)
  uses explicit Euler for ionic states, default float64 core computation, and
  GPU finite-element/PCG execution. This demonstrates a relevant whole-solver
  design direction; it does not isolate our 93-state RHS or 48-client MPS cost.
- [Ekelund et al., January 2025](https://arxiv.org/html/2501.09398v1)
  evaluates CUDA Graph batching in iterative scientific applications. Graph
  construction has a cost and benefits depend on batch size. [NVIDIA's 2024
  graph study](https://developer.nvidia.com/blog/constant-time-launch-for-straight-line-cuda-graphs-and-other-performance-enhancements)
  likewise measures reduced repeat-launch overhead on its test platform.
  A graph restricted to one ionic update could be tested without changing
  Godunov splitting. Batching across PDE updates would violate the coupling
  schedule unless the intervening work and dependencies were represented.

## Controlled resource experiment

Evidence: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-resource-20261005`.
Experimental CUDA source snapshots restrict only the two fused TWorld kernels
with `__launch_bounds__(256, 2)` or `(256, 3)`. Production source/defaults remain
unchanged. Standalone benchmark executables contain the candidate CUDA object;
their launcher definitions take precedence over the existing shared library.
CUDA attribute/occupancy reports identify the compiled kernels actually queried.
The current unbounded kernel is rebuilt as the control.

Resident fixed-voltage tests use five Euler substeps, 50 updates, one warmup
and three retained repetitions per process. Three alternating-order comparisons
cover 1,094/1,500/2,188/52,500/210,000 cells. CPU affinity is pinned inside the
Slurm allocation. Every final state is compared to the control using the
existing 1e-12 absolute + 1e-10 relative tolerance. CUDA events are collected
without Nsight instrumentation. This excludes PDE, transfer and MPI scheduling
costs and therefore cannot establish a 48-rank solver improvement.


### Results and decision

Job 10071 completed the timing study; job 10072 passed the existing scalar/GPU,
heterogeneous constants, solveVm on/off, round-trip and final-support tests for
all three variants. Largest scalar state difference: 1.42e-14. All 30 candidate
resident comparisons have maximum absolute final-state difference **0**.
Independent source checks found identical kernel bodies after removing only
the launch-bound annotation and diagnostic function.

CUDA reports 48 SMs, compute capability 8.9, and the following predicted
resource-limited residency. These are **potential**, not achieved occupancy:

| Variant | Registers/thread | Blocks/SM | Potential occupancy | Advancing stack bytes | Spill stores / loads bytes (PTXAS) |
|---|---:|---:|---:|---:|---:|
| Current | 255 | 1 | 16.7% | 840 | 856 / 948 |
| Two-block bound | 128 | 2 | 33.3% | 1,496 | 2,068 / 2,580 |
| Three-block bound | 80 | 3 | 50.0% | 1,784 | 2,988 / 3,932 |

Compiler spill bytes are static diagnostics, not measured transfer volume.
Small grids and inactive tail threads further limit useful execution; the
occupancy API does not account for the available grid work or MPS contention.

Median CUDA-event seconds per 50 updates (nine retained samples per entry):

| Cells | Current | Two-block bound | Three-block bound |
|---:|---:|---:|---:|
| 1,094 | 0.165768 | 0.168167 | 0.166634 |
| 1,500 | 0.165543 | 0.167997 | 0.166465 |
| 2,188 | 0.166514 | 0.168887 | 0.167316 |
| 52,500 | 0.844802 | 0.865194 | 0.848594 |
| 210,000 | 3.028582 | 3.024523 | 2.968906 |

The two-block bound slows the 52,500-cell batch by 2.41%, and the three-block
bound slows it by 0.45%. Both are slightly slower for 1,094–2,188 cells.
However, the three-block bound improves the 210,000-cell batch by **1.97%**;
its three paired improvements are 2.01%, 1.93% and 1.94%. Thus the experiment
does not support either a blanket rejection or a global launch-bound change.
Higher potential occupancy is useful only when the extra concurrency outweighs
additional spill/instruction costs for the available batch size.

Keep the current production default. The largest-batch improvement is a
candidate for a larger-mesh solver test, not a validated whole-solver speedup.
Neither variant has been tested with concurrent 48-rank MPS clients: serial
small-batch behavior does not establish concurrent-client behavior.

Next implementation work should reduce intermediate lifetimes or evaluate
smaller RHS groups while preserving old-state dependencies. Benchmark explicit
register bounds alongside that restructuring, because their value can depend
on batch size. Separately test the installed CUDA 12.3 compiler/native sm_89
without replacing the normal installation. Any candidate then needs paired
Godunov/Euler solver runs at multiple mesh sizes and 1/24/48 ranks, with current
and state parity, correct Slurm affinity and separate ionic/transfer/diffusion
scopes. CUDA Graphs are a dispatch hypothesis to test, not an assumed cure.

All study jobs finished. No private MPS service was started by these jobs.
Resident raw states were deleted immediately after comparison; sources,
binaries, compiler reports, CSVs, compact JSON, parity logs and scripts remain.
