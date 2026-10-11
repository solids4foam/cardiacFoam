**TWorld remaining CUDA cost after voltage-coefficient reuse — 11 October 2026**

The committed `64b48349` library is profiled through the accepted bounded capture method. Each fixture runs the unchanged 52,500-cell, 55 ms, 24-rank, float64 Godunov/Rush–Larsen case with a 25 µs outer step and four ionic substeps; one 11–22 ms interval is captured. Every capture represents all 24 ranks, 105,600 kernels and 10,560 current downloads, exits successfully, and matches all five saved field snapshots and final states byte-for-byte against its native control.

| Fixture | Category | Kernels | Duration sum (s) | Activity union (s) |
|---|---|---:|---:|---:|
| uniform | Full first RHS | 10560 | 5.93003 | 1.08714 |
| uniform | RL update | 42240 | 18.25943 | 1.20170 |
| uniform | Reused-coefficient RHS | 42240 | 17.45289 | 3.24401 |
| uniform | Current extraction | 10560 | 0.02792 | 0.01192 |
| uniform | All RHS | 52800 | 23.38293 | 4.32666 |
| heterogeneous-female | Full first RHS | 10560 | 6.08801 | 1.10968 |
| heterogeneous-female | RL update | 42240 | 18.68187 | 1.23950 |
| heterogeneous-female | Reused-coefficient RHS | 42240 | 17.78860 | 3.31178 |
| heterogeneous-female | Current extraction | 10560 | 0.02820 | 0.01322 |
| heterogeneous-female | All RHS | 52800 | 23.87662 | 4.41858 |

One 11–22 ms window per fixture after reuse. Concurrent kernel sums and category unions overlap; neither is an additive partition of native wall time or a recoverable speedup bound. First and reused RHS positions have different scheduling contexts; their duration ratio is descriptive, not an isolated caching speedup. No hardware-counter or achieved-occupancy conclusion.

Source inspection finds 44 Rush–Larsen gate updates but only 29 distinct time-constant assignments in their support table. Thirteen groups share a time constant, accounting for 15 repeated decay calculations in the source per cell/substep. This is a candidate for local within-kernel reuse: evaluate the same `exp(-dt/tau)` once for each proven alias group while retaining each gate’s original steady state, validity/fallback checks and update order. Compiler elimination is not assumed; a new patch would need direct full-output parity, resource inspection and paired native timing before acceptance. No such decay-reuse patch is included here.

Evidence: `/home/simao/cardiacFoam-runs/tworld-post-reuse-profile-20261011` and `/mnt/backup/simao/cardiacFoam-runs/tworld-post-reuse-profile-20261011`; diagnostic source and solver are the already validated profile-only build from job 10850. Profiling job: 10864.
