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
workload; full-solver/MPI confirmation is running and remains pending.

Declared register use stays 255/thread. Fused advancing stack bytes change
840 to 856; final-support stack changes 240 to 232. Static declarations do not
measure achieved occupancy, runtime spills or stalls; hardware counters remain
restricted. The gain does not require reduced register declarations.

## Evidence and pending confirmation

Evidence root:
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-tworld-powers-20261005`.
Baseline is the Gaur-optimized `lib-power8` from the previous campaign; candidate
is `lib-integer-powers`. `manifest.json` records hashes and exact-expression audit.
`expanded-parity.log` and `resident-power8-analysis.json` contain completed gates.
Jobs 10097/10100 validate candidate parity, 10101 completes resident timings.
Job 10102 runs the existing full-solver pipeline on 1,500/52,500-cell meshes,
1/24/48 ranks, with host/candidate CUDA/baseline CUDA, one discarded and three
retained pairs. Whole-solver gains are not established at this checkpoint.

Job 10098 aborted on an incorrect baseline path before paired results. Job 10099
ran expanded parity against the baseline after its wrapper copied that library;
it is excluded from candidate evidence. Corrected wrappers relinked the candidate
before the successful parity/timing runs. Normal install and the other checkout
remain untouched. No scalar RKF45 or physiological-accuracy study is added.
