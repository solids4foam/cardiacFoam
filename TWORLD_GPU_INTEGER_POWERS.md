# TWorld fixed-power GPU optimization — 2026-10-05

The batched TWorld RHS replaces six literal cubes and six literal fourth powers
with double-precision multiplication. Configurable/fractional exponents retain
`pow`; the original scalar evaluator remains the independent reference.
Euler/Godunov, layouts and kernel dispatch retain their existing meanings.
Only the twelve power expressions and two helpers change in the RHS.

## Parity and resident measurements

The expanded `testTWorldEulerRhs` passes 257-cell, 100-update comparisons across
full-support, compact-intermediate and fused kernels and the original scalar
Euler evaluator. It covers uniform/heterogeneous tissue/sex constants, prescribed
and solved voltage, stimulus switching, state roundtrip, activated sodium gates,
-90 to 40 mV, and varied calcium/sodium concentrations. Maximum scalar/GPU state
difference is 1.42e-14. Unchanged tolerance is 1e-12 + 1e-10*abs(reference);
GPU-path comparisons use 1e-12 + 1e-12*abs(reference).

Resident comparisons use the same frozen executable and baseline/candidate
libraries: one RTX 4000 Ada, driver 575.57.08, CUDA 11.5 sm_86, one reserved/pinned
CPU, fixed prescribed voltage, 50 updates with five Euler substeps at 0.0004 ms.
Three alternating-order pairs, one warmup and three retained repetitions per
process. Allocation, transfers, diffusion and final output are outside timing.
CUDA event timing includes submission-induced gaps. Host medians per update:

| Cells/client | Baseline (ms) | Candidate (ms) | Reduction | Paired reductions |
|---:|---:|---:|---:|---:|
| 32 | 1.1031 | 1.0048 | 8.92% | 8.88–12.47% |
| 1,094 | 3.3275 | 3.0044 | 9.71% | 9.69–9.73% |
| 2,188 | 3.3287 | 3.0050 | 9.73% | 9.70–9.74% |
| 52,500 | 16.9095 | 15.3041 | 9.49% | 9.47–9.55% |
| 210,000 | 60.5596 | 54.7383 | 9.61% | 9.55–9.61% |

All fifteen saved state/rate/support/current comparisons pass, maximum absolute
difference 1.67e-16. These measurements establish resident ionic gains for this
workload. Full-solver/MPI confirmation is summarized below.

Declared register use stays 255/thread. Fused advancing stack bytes change
840 to 856; final-support stack changes 240 to 232. Static declarations do not
measure achieved occupancy, runtime spills or stalls; hardware counters remain
restricted. Static SASS counts (including padding) decrease from 15,744 to 15,416
in the advancing kernel and from 15,208 to 14,880 in the final kernel. These are
compiled counts, not executed instruction measurements. The gain does not
require reduced register declarations.

## Full Godunov/Euler confirmation

Job 10102 compares candidate host execution, candidate CUDA and baseline CUDA
on 1,500/52,500-cell meshes at 1/24/48 ranks. One discarded outer pair and
three retained pairs; 200 updates at dt=2e-6 s, five Euler substeps, identical
stimulus upper bound 0.001500001 m, allocated CPU bindings and one GPU/private
MPS service. Timings use the final 100 updates, excluding initialization and
the first half. Ionic time is the maximum-rank phase; elapsed is maximum-rank
solver elapsed time, not full wall time. Maximum-rank phases need not add,
because their slowest ranks can differ.

All 72 configurations, 48 parallel-to-serial comparisons and sixteen serial
cross-build state/field comparisons pass. Largest serial cross-build state
difference is 2.56e-13; largest MPI voltage difference is 6.08e-15 V.
All allocated CPU affinities are verified; 48 MPS clients are observed.

| Mesh cells | Ranks | Baseline ionic (s) | Candidate ionic (s) | Ionic reduction | Elapsed reduction |
|---:|---:|---:|---:|---:|---:|
| 1,500 | 1 | 0.336041 | 0.303510 | +9.68% | +4.68% |
| 1,500 | 24 | 0.131569 | 0.120866 | +8.14% | +2.31% |
| 1,500 | 48 | 0.266308 | 0.245058 | +7.98% | +25.57% |
| 52,500 | 1 | 1.762572 | 1.595468 | +9.48% | +4.83% |
| 52,500 | 24 | 1.460066 | 1.318187 | +9.72% | +9.90% |
| 52,500 | 48 | 2.225713 | 1.949755 | +12.40% | -7.07% |

Large-mesh ionic time improves in every retained pair at 1/24 ranks by
9.18–9.51% / 9.20–9.81%. Solver elapsed improves consistently by
3.72–4.83% / 8.81–9.90%. These are the confirmed full-solver improvements.
The small mesh's one-client ionic/elapsed gains are also consistent.
Small/24 ionic improves in all pairs, but elapsed ordering is mixed.

At 48 ranks on both meshes, maximum-rank ionic and elapsed ordering are mixed.
For large/48, paired ionic reductions are -7.95%, +25.49%, +12.40%; elapsed
reductions are -18.40%, -22.28%, +4.25%. The positive ionic median therefore
does not establish a consistent critical-path improvement. Median-rank ionic
time improves consistently by 8.88–9.92%, while diffusion medians rise from
1.943951 to 2.382771 s and vary substantially across pairs. These observations
locate variation in other phases and rank tails; they do not establish its cause.
The node runs concurrent CPU studies. No 48-rank speedup is claimed from this
campaign alone; a focused GPU-only repeat checks reproducibility.

## Independent large/48 repeat

Job 10107 runs a focused GPU-only baseline/candidate repeat on the large mesh,
with 1/48 ranks, fresh allocation/private MPS, one discarded pair and three
retained pairs. Both builds retain their frozen hashes. Repeated host timing is
omitted; original CPU/scalar and full-solver parity gates remain the reference.
Both GPU configurations still check MPI against their own serial result and
compare serial outputs across builds before pruning. All sixteen configurations,
eight MPI and four cross-build comparisons pass; allocated affinities and
48 MPS clients are verified.

| Ranks | Ionic reduction | Paired ionic reductions | Elapsed reduction | Paired elapsed reductions |
|---:|---:|---:|---:|---:|
| 1 | +9.45% | +9.45%, +9.45%, +9.35% | +3.16% | +3.16%, +3.30%, +1.53% |
| 48 | +8.62% | +12.29%, +4.07%, +7.22% | +6.29% | +4.37%, +8.07%, +6.29% |

The initial large/48 elapsed regression is not reproduced: every retained repeat
pair improves. Median-rank ionic improves 7.58–9.28%; critical diffusion medians
are 2.121909/2.031655 s baseline/candidate. Both campaigns remain separate;
their variation prevents a universal 48-rank speedup claim. For the original
large-mesh allocation, the pipeline selects candidate CUDA/24 overall and within
GPU configurations; on the small mesh it selects host/24 overall and leaves the
GPU-only choice unresolved. These choices apply to the measured allocation and
workload, with no automatic production configuration/model changes.

## Evidence and next work

Evidence root:
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-tworld-powers-20261005`.
Baseline is the Gaur-optimized `lib-power8` from the previous campaign; candidate
is `lib-integer-powers`. `manifest.json` records hashes and exact-expression audit.
`expanded-parity.log`, `resident-power8-analysis.json`,
`static-kernel-comparison.json`, `pipeline/results.json` and `solver-audit.json`
retain compact evidence. Jobs 10097/10100 validate candidate parity, 10101
completes resident timings, 10102 completes the original solver campaign, and
10107 completes the focused repeat. `large48-repeat/results.json` and
`large48-repeat-audit.json` retain the independent confirmation.
Checkpoint commit: `5c298213`. Frozen library hashes identify the actual builds
throughout the study, including runs started before that source checkpoint.

Job 10098 aborted on an incorrect baseline path before paired results. Job 10099
ran expanded parity against the baseline after its wrapper copied that library;
it is excluded from candidate evidence. Corrected wrappers relinked the candidate
before the successful parity/timing runs. Normal install and the other checkout
remain untouched. No scalar RKF45 or physiological-accuracy study is added.

Next work should instrument voltage upload, kernel submission/synchronization,
current download and host preparation separately within ionic advancement.
Compare typical and critical ranks at 24/48 clients, across both meshes, before
selecting a submission/transfer optimization. Repeated constant-only expressions
are another RHS candidate, but require auditing heterogeneous constants and
cache invalidation; configurable exponents must preserve their semantics.

All jobs and private MPS services have finished. About 5.71 GB of generated
solver meshes/fields were pruned after parity/phase exports across both campaigns;
resident raw arrays were removed after hashes/errors were recorded. Compact
logs, inputs, profiles, libraries and reproducibility scripts remain.
