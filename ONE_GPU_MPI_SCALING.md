# One-GPU ionic scaling: Euler/Godunov, 2026-10-04

**CPU placement qualification:** The original timing campaigns did not record allocation-aware rank affinity.
The resumed study found the launcher could bind outside Slurm's reserved CPUs
on this node. Treat the existing scaling timings as provisional shared-node
observations; numerical checks remain valid. The corrected launcher pins and
records each rank. See [CPU placement correction](GPU_CPU_PLACEMENT_FIX.md).

The electrophysiology benchmark now holds the global mesh at 52,500 cells
while 1, 4, 16 or 24 MPI ranks share one RTX 4000 Ada GPU. Increasing ranks
changes CPU diffusion parallelism and the size of each CUDA ionic batch; it
does not add GPUs. Report system throughput as global cells times tissue
updates divided by elapsed seconds. Do not multiply throughput by rank count.

The ionic library is the validated constant-residency implementation
`e1925640`, following TNNP Euler fusion `837e6ac0`. All cases use Euler,
Godunov, a 2 microsecond tissue step and five ionic substeps. Active tension
and mechanics are absent. The OpenFOAM diffusion solve remains on the CPU.

## Fixed-work results

Jobs 9997 and 9998 used a shared CPU node with 24 allocated CPU tasks. Each
configuration had one discarded run and one retained untraced run of 100
steps. Normal CUDA was traced only in the discarded run. MPS was tested
separately with its own private control/log directories.

The table reports elapsed seconds for the final 50 updates, from the
cumulative `application::main` profiling snapshots. This excludes startup
and the first 50 updates but includes one output write. It is a short-window
measurement with one retained repetition, not a statistically established
speedup. Both modes use exactly one physical GPU.

| Model | MPI ranks | Normal CUDA (s) | MPS (s) | MPS million cell updates/s |
|---|---:|---:|---:|---:|
| TNNP | 1 | 2.466 | 2.300 | 1.14 |
| TNNP | 4 | 1.160 | 0.910 | 2.89 |
| TNNP | 16 | 1.349 | 0.496 | 5.29 |
| TNNP | 24 | 1.908 | 0.509 | 5.16 |
| TWorld | 1 | 3.151 | 3.510 | 0.75 |
| TWorld | 4 | 2.239 | 1.457 | 1.80 |
| TWorld | 16 | 3.268 | 1.007 | 2.61 |
| TWorld | 24 | 4.679 | 0.990 | 2.65 |
| Gaur | 1 | 2.474 | 2.372 | 1.11 |
| Gaur | 4 | 1.145 | 0.917 | 2.86 |
| Gaur | 16 | 1.358 | 0.495 | 5.30 |
| Gaur | 24 | 1.919 | 0.455 | 5.77 |

Whole-process wall times, including initialization and MPI startup, favor
four ranks in this short sweep. The post-startup window favors 16–24 ranks
with MPS. These answer different questions and are recorded separately.
Rank-phase sums measure accumulated CPU work; they are not elapsed time.
Per-phase maximum rank times may come from different ranks and must not be
added to reconstruct a timestep.

All three models passed reconstructed Vm, ionicCurrent and activationTime
checks against their serial CUDA reference at every decomposition. Normal
CUDA and MPS saved states were byte-identical at the same decomposition
across all 12 retained configurations; reconstructed fields also passed.
Different decompositions introduce small floating-point differences.

Job 10000 repeated TWorld with MPS for 1,000 updates (2 ms of simulated
time), using a 16-task allocation and one discarded plus one retained run.
All field and state checks passed. The MPS monitor captured 16 connected
clients and its private controller shut down successfully after the run.

| MPI ranks | Whole-process wall (s) | Final 500 updates (s) | Million cell updates/s in final window |
|---:|---:|---:|---:|
| 1 | 56.290 | 26.011 | 1.01 |
| 4 | 31.855 | 14.028 | 1.87 |
| 16 | 24.299 | 9.872 | 2.66 |

The sustained 16-rank window is 2.63 times faster than the one-rank MPS
window, with the same global cells and same single GPU. It combines CPU
diffusion scaling with GPU sharing; it is not an isolated ionic-kernel
speedup. At 16 ranks, maximum final Vm error against the serial reference
was 2.66e-13 V. This longer run validates the ranking of the tested MPS
configurations; it does not establish a universal optimal rank count.

## Why decomposition can hurt

At 24 ranks, each CUDA batch has only 2,100–2,250 cells, about nine blocks
at the current block size of 256, versus 206 blocks for the undecomposed
mesh. The workload remains fixed but every rank submits its own sequence
of kernels and transfers. Nsight traces verified 600 TNNP kernel launches
at one rank versus 14,400 at 24 ranks; TWorld and Gaur submit 1,200 versus
28,800. These are launch counts across all rank contexts, not elapsed GPU
time or extra physical GPUs.

TWorld's maximum-rank ionic time over the last 50 updates increases from
1.01 seconds at one rank to 4.32 seconds at 24 ranks without MPS. With MPS,
24 ranks take 0.81 seconds in that phase. MPS allows cooperating processes
to execute CUDA work concurrently and reduces context scheduling overhead;
see [NVIDIA's MPS documentation](https://docs.nvidia.com/deploy/mps/latest/index.html).
This is an observed reduction in the contention penalty, not a guarantee
that more ranks always improve throughput.

The reported diffusion phase also contains synchronization and waiting for
late ionic ranks. Its reduction under MPS does not mean the CPU matrix
solver has been GPU accelerated.

Compiled sm_86 kernel resource usage gives a separate reason to inspect
large-model kernels:

| Kernel | Registers/thread | Stack bytes/thread |
|---|---:|---:|
| TNNP fused Euler update | 232 | 0 |
| TNNP fused final RHS/current | 199 | 0 |
| TWorld RHS | 255 | 824 |
| Gaur RHS | 254 | 0 |

These are compiler resource declarations, not measured occupancy or spill
traffic. Correction (2026-10-05): Nsight Compute is installed outside PATH, but the compatible version cannot access GPU counters (`ERR_NVGPUCTRPERM`); see [resource investigation](GPU_EP_HARDWARE_RESEARCH.md). TWorld's register/stack use
makes intermediate lifetimes and memory traffic the next kernel-level
profiling target. Fusing another large RHS without checking resource use
could make its performance worse.

## Reproducing and interpreting the benchmark

Use the existing isolated OpenFOAM/CUDA build environment, with
`FOAM_USER_LIBBIN` pointing to the intended ionic library and the matching
solver on PATH. Request actual Slurm tasks, not one task with many CPUs:

```bash
# In a single-node allocation with 24 tasks and one CPU per task:
python3 tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/setup/benchmark_single_gpu_mpi.py \
    --output /path/to/new-normal-results --ranks 1 4 16 24 --run --nsys

bash tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/setup/run_single_gpu_mpi_mps.sh \
    --output /path/to/new-mps-results --ranks 1 4 16 24 --run
```

For longer runs add `--steps 1000 --repeats 3`. The harness records allocation,
GPU identity, source commit/dirty status, script hash and ionic-library hash.
It validates final fields, every ionic state mapped by cellProcAddressing,
complete decomposition coverage and profiling call counts. The Nsight path
also checks aggregate kernel-launch counts before accepting the trace.

The three supported families store voltage at state index zero in mV. Its
state comparison uses absolute tolerance 1e-7 mV, equivalent to the field
comparison's 1e-10 V. All other states retain 1e-12 absolute tolerance; the
state relative tolerance remains 1e-10. A preliminary long TWorld run
exposed the old unit-insensitive comparison near a voltage zero crossing:
its 4.89e-14 V discrepancy failed the old state threshold while every other
state passed. The corrected threshold does not change solver code or data.

The MPS wrapper starts a private service, samples its connected clients,
preserves service logs and quits its own controller on exit. It refuses to
start if an MPS server already exists and does not change GPU compute mode.
This follows NVIDIA's [MPS startup workflow](https://docs.nvidia.com/deploy/mps/latest/quick-start.html).
The dev partition limits an allocation to 24 CPUs. A subsequent main-partition
allocation successfully tested 48 ranks; the results and detailed phase
breakdown are in [SINGLE_GPU_48_CHARACTERIZATION.md](SINGLE_GPU_48_CHARACTERIZATION.md).

## Next ionic work

1. Use sustained post-startup throughput to select CPU rank counts for this
   one GPU; repeat promising configurations before making a default choice.
2. Continue inspecting TWorld temporary lifetimes, register use and stack/memory accesses.
   Test a smaller scratch footprint and selective fusion against the existing
   host/CUDA and MPI state references, preserving Euler/Godunov physics.
   The first implemented change and its measurements are documented in
   [TWORLD_GPU_EULER_OPTIMIZATION.md](TWORLD_GPU_EULER_OPTIMIZATION.md).
3. Measure per-step host/device update costs separately from RHS execution.
   Uniform constants already remain resident. Vm must still cross the
   CPU/GPU boundary for the CPU PDE; currents return each tissue update.
   Heterogeneous per-cell constants still use the uncached path and need
   change tracking before uploads can safely be skipped.
4. Compare independent simulations sharing the GPU using aggregate completed
   cell updates/s and each simulation's latency. That ensemble workload is
   distinct from splitting one PDE across ranks and has not yet been measured.

Local evidence is retained under
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`: metadata,
per-case result JSON, summary JSON, CUDA CSV reports, MPS logs,
`single-gpu-mode-parity.json`, `single-gpu-scaling.csv`,
`single-gpu-scaling.png` and `kernel-resources.txt`. Large generated fields,
meshes and raw traces can be removed after these checks are recorded.
