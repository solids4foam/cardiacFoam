# TWorld CUDA block-size study

Scope: Euler/Godunov electrophysiology, one RTX 4000 Ada, fixed 52,500 cells,
five ionic substeps, 2 microsecond tissue timestep. Active tension and mechanics
are absent. The established block-size default remains 256.

Three isolated builds use 64, 128 and 256 threads for the kernels in
`TWorldBatched_cuda.cu`. The new build variable
`CARDIAC_TWORLD_CUDA_BLOCK_SIZE` controls launch geometry without changing the
equations or precision. RHS instruction hashes are identical across these
builds; both RHS variants still declare 255 registers/thread, with compact/full
stack sizes of 1,368/408 bytes. Stack declarations are not measured spill traffic.

The initial 24-rank campaign (10041) exposed incorrect CPU placement and was
cancelled. Its timings are excluded. See [the placement fix](GPU_CPU_PLACEMENT_FIX.md).
Job 10046 then used 16 reserved CPUs with explicit, recorded rank affinity.
A 1/4/16-rank smoke run passed placement and numerical checks. The longer
study uses 1,000 updates, one discarded run and three retained untraced runs
per configuration, in chronological block order 256,64,128. The sustained
window is the final 500 updates; every phase comes from the same critical rank.
Shared CPU load and chronological ordering limit small performance claims.

## Reproducing a build

Within a configured CUDA build using an isolated `FOAM_USER_LIBBIN`:

```bash
export CARDIAC_TWORLD_CUDA_BLOCK_SIZE=64  # also tested: 128, 256
# wmake does not track changes to environment flags: force this object rebuild.
touch src/ionicModels/TWorldBatched/TWorldBatched_cuda.cu
wmake -j8 libso src/ionicModels
```

When returning to the default, unset the variable and force the same object
rebuild. Keep full-library hashes and the selected value with benchmark metadata.
The benchmark and MPS wrapper now pin work within the Slurm allocation and
preserve per-rank affinity records. Do not compare against the older timings
as if their CPU placement had been controlled.

Evidence directory: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`.
The build manifest, build-source snapshot, RHS instruction hashes, unit-test
logs, per-run metadata/results, MPS logs and compact phase summaries are retained.

## Completed observations: this mesh only

Job 10049 repeated 24/48 ranks with recorded allocation binding, in reverse
block order 128,64,256. All saved states were byte-identical across builds at
each decomposition. The table gives median final-500-update elapsed time and
ionic phase time from three retained runs (seconds).

| Ranks | Block 256 elapsed / ionic | Block 64 elapsed / ionic | Block 128 elapsed / ionic |
|---:|---:|---:|---:|
| 1 | 30.562 / 9.707 | 29.587 / 9.394 | 30.406 / 9.563 |
| 16 | 10.083 / 7.368 | 9.909 / 7.252 | 9.491 / 7.258 |
| 24 | 9.222 / 7.421 | 9.204 / 7.260 | 9.279 / 7.189 |
| 48 | 9.166 / 7.457 | 9.055 / 7.349 | 9.079 / 7.382 |

These are measurements for **one 52,500-cell mesh and one timestep/substep
configuration**, not a general MPI or block-size optimum. The 1/16 and 24/48
cohorts used different allocations. At 24/48 ranks the elapsed improvement is
about 0–1.2%, with overlapping repeat ranges in several comparisons. The
larger 16-rank elapsed difference includes changes in diffusion/waiting;
it cannot all be attributed to faster GPU kernels. Keep the default at 256.

A separate allocation-bound control (job 10047, 500 updates) compared normal
CUDA and MPS with the same library and 16 reserved CPUs. Median final-250-update
time was 15.492 s normal versus 4.917 s MPS at 16 ranks (3.15 times faster).
Serial times were 15.570 and 15.608 s. This is an MPS comparison, not a CPU/GPU
speedup. All corresponding saved states were byte-identical. A corrected
normal-CUDA 48-rank control has not been measured.

Compact evidence includes `tworld-block-mps16-bound-analysis.json`,
`tworld-block-mps48-bound-analysis.json`, `tworld-mps-control-bound-analysis.json`
and `tworld-bound48-mps-clients.json` (48 clients confirmed for each build).

Next investigate inside TWorld: fuse Euler RHS and state advancement, and fuse
the final RHS/current output. This targets launch overhead and state/rate traffic
without changing equations. Validate scalar parity and measure multiple mesh
sizes before selecting it; high register demand could offset the launch saving.

After exporting parity and phase evidence, generated study data were pruned
(7,246,452,892 bytes). Three baseline cases were kept for the fusion comparison;
`tworld-bound-study-cleanup.json` records every removed path.
