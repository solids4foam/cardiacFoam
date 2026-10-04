# TWorld Euler CUDA fusion

Scope: Euler/Godunov electrophysiology on one RTX 4000 Ada. This optimization
changes CUDA execution, not the equations, timestep, precision or integrator.

The intermediate kernel evaluates the complete RHS for a cell before advancing
any of its 93 states. Voltage advances only when `solveVm` requests it. Unused
gate support remains omitted at intermediate Euler stages. The final kernel
retains full support and rates and writes ionic current directly. Five ionic
substeps therefore require six launches rather than twelve. Existing separate
kernels remain available for reference checks, and Rush–Larsen keeps its original
RHS/step/current path. Voltage extrapolation still precedes each relevant RHS.

The expanded `testTWorldEulerRhs` checks fused and separate kernels against an
independent scalar reference over 100 updates. It covers 257 cells (partial final
block), uniform/heterogeneous constants, prescribed/solved voltage, stimulus
switching, state download/upload continuity and full final support/current.
All four configurations passed; fused and separate GPU states were identical.
Maximum scalar/GPU state difference was 1.42e-14.

Compiler resource declarations remain 255 registers/thread. The advancing fused
kernel declares 1,384 stack bytes versus 1,368 for the separate compact RHS;
the final fused kernel retains 408 bytes. These declarations do not measure
occupancy or actual spill traffic. Fewer launches alone do not prove speedup.

Evidence: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`.
Baseline library: `lib-tworld-block-256`; candidate: `lib-tworld-euler-fused`.
Job 10055 compares 1,500 and 52,500 cells with repeated untraced CUDA timing and
separate 100-update traces. Candidate field checks reuse the unchanged baseline
CPU reference; candidate CPU timings are not claimed. Job 10056 compares baseline
and candidate at 1/24/48 ranks with MPS, on the same reserved CPU allocation,
52,500 cells and 500 updates. One run is discarded and three retained. These
measurements remain specific to their mesh sizes/configurations and shared node.

## Two-mesh serial observations

| Cells | Baseline whole-run median (s) | Fused whole-run median (s) | Baseline / fused trace kernel time (s) |
|---:|---:|---:|---:|
| 1,500 | 1.052 | 1.086 | 0.339 / 0.338 |
| 52,500 | 7.848 | 8.103 | 1.918 / 1.812 |

All saved CUDA states were byte-identical across these builds and all retained
repetitions. CPU field checks and traced/untraced field checks passed. Each
separate 100-update trace contained exactly 1,200 baseline or 600 fused launches.
The short untraced whole-run medians were about 3% slower with fusion. A single
trace showed similar kernel time at 1,500 cells and about 5.5% lower kernel time
at 52,500 cells, which does not establish a repeated whole-solver benefit.

Both builds made 204 `cudaMemcpy` calls in each trace. Blocking API time includes
waiting for preceding kernels, so it must not be treated as pure transfer time
or as proof of a bandwidth bottleneck. Compact evidence is in
`tworld-fusion-serial-analysis.json` and `tworld-fusion-serial-api-summary.json`.

## Sustained MPS comparison: one 52,500-cell mesh

Final 250 of 500 updates, medians of three untraced retained runs. Ionic and
elapsed scopes use the same critical rank in each run; neither is pure GPU
compute time. Both variants ran within the same 48-CPU Slurm allocation.

| Ranks | Baseline / fused ionic (s) | Baseline / fused elapsed (s) |
|---:|---:|---:|
| 1 | 4.852 / 4.591 | 16.554 / 15.780 |
| 24 | 3.682 / 3.528 | 4.695 / 4.731 |
| 48 | 3.716 / 3.793 | 6.885 / 5.138 |

The serial ionic phase is about 5.4% faster. The 24-rank critical ionic phase
is about 4.2% faster, while elapsed time is about 0.8% slower. At 48 ranks,
critical ionic time is about 2.1% higher; typical per-rank ionic time is nearly
unchanged (median of each run's rank medians: 3.729 versus 3.726 s). Fused
48-rank elapsed windows span 4.720–7.276 s; baseline windows span 6.597–7.369 s.
The large elapsed difference accompanies diffusion/waiting variation and must
not be claimed as a GPU fusion speedup. Chronological baseline/fused ordering
and shared-node load remain limitations despite correct CPU binding.

All midpoint/final saved states were byte-identical across both builds at every
decomposition and retained repetition. Field checks passed. A short 1,500-cell
Rush–Larsen regression also matched CPU fields and baseline GPU states exactly.
Evidence: `tworld-fusion-mps48-analysis.json`, `tworld-fusion-rl-parity.json`,
build-source snapshot, library hash manifest, unit logs and exported trace CSVs.

Keep the fused Euler execution and the 256-thread default, but do not treat the
48-rank bottleneck as resolved. Further work should target RHS register/resource
pressure and scheduling across small per-rank batches. Before choosing a global
policy, repeat sustained MPI measurements across multiple global mesh sizes and
use paired/reversed variant ordering. The present sustained MPI data cover only
one mesh; serial checks on two meshes do not establish general MPI scaling.

Generated fusion meshes, fields, states and raw traces were removed after compact
evidence export (3,501,433,632 bytes); profiles, logs, inputs and trace summaries
remain. `tworld-fusion-cleanup.json` records the removed paths. All jobs completed
and private MPS services stopped.
