# GPU electrophysiology handoff — 2026-10-04

Stop here after validating 48 MPI ranks on one GPU. Continue with **Euler,
Godunov and ionic efficiency**; defer active tension, electromechanics and
higher-order integrators. The branch is `GPU-electrophysiology-characterization`
in `/home/simao/cardiacFoam-gpu-characterization`. Latest solver change:
`178086cf` (TWorld Euler RHS support-write reduction and rate-store scheduling).
Earlier commits fused TNNP Euler updates and cached unchanged uniform constants.

The fixed-work test used 52,500 cells, five ionic substeps, 1,000 updates
and one RTX 4000 Ada. All field/state parity checks passed; normal CUDA and
MPS saved states were identical at each decomposition.

| MPI ranks | Normal CUDA, final 500 updates (s) | MPS, final 500 updates (s) |
|---:|---:|---:|
| 1 | 29.520 | 28.254 |
| 24 | 44.511 | 9.114 |
| 48 | 86.727 | 9.395 |

48 ranks are supported, but MPS throughput plateaus between 24 and 48.
At 48 with MPS, ionic work/waiting occupies about 81% of elapsed time and
diffusion about 17%. Normal-CUDA traces point to context contention and
small batches; measured transfer bandwidth does not explain the slowdown.
Overlapping kernel lifetimes must not be summed as useful GPU compute time.
Actual occupancy and spill traffic remain unmeasured; Nsight Compute is absent.

**First experiment on resume:** compare CUDA block sizes 64/128 against 256
at 24 and 48 ranks with MPS, fixed global work, repeated untraced timing and
numerical parity. Each rank currently launches only five blocks for TWorld,
whose RHS uses 255 registers per thread. Block sizing is a hypothesis, not
a demonstrated fix. If it does not help, investigate RHS resource use,
Euler-stage fusion and aggregation into fewer GPU clients. Optimize total
electrophysiology time rather than maximizing MPI count.

Full evidence and limitations: [48-rank characterization](SINGLE_GPU_48_CHARACTERIZATION.md).
Artifacts: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`;
validated library: `lib-tworld-euler-scheduled` there. Compact JSON, profiles,
logs and configurations are retained; generated large fields/meshes/traces
can be regenerated. All submitted jobs finished and the private MPS service
was stopped. No GPU optimization experiment is pending.
