# TWorld RHS state-load scheduling — Godunov/Euler

The batched RHS now loads each of its 92 referenced old state values at its
first use instead of loading them all before the first equation. Expressions,
rate-store ordering, double precision and integration are unchanged. State
advancement still follows complete RHS evaluation. An independent token check
confirms the same state-load expressions and identical remaining equation tokens.
No class/interface change was required for this first optimization.

## Compiler evidence

CUDA 11.5, sm_86 code on one RTX 4000 Ada, 256-thread blocks. The advancing
fused Euler kernel has the following compiler declarations:

| Metric | Baseline | Scheduled loads |
|---|---:|---:|
| Registers/thread | 255 | 255 |
| Stack bytes | 1,384 | 840 |
| Compiler-reported spill-store bytes | 1,408 | 856 |
| Compiler-reported spill-load bytes | 1,868 | 948 |
| Static local-load instructions | 260 | 130 |
| Static local-store instructions | 194 | 115 |

Final RHS/current stack size drops from 408 to 240 bytes. These are static
compiler/instruction measurements, not runtime spill traffic or achieved
occupancy. Register occupancy limits have not been removed.

## Resident GPU measurements

Fixed prescribed voltage, five Euler substeps, 50 tissue updates, data resident
on the GPU; no diffusion or timed host/device copies. CUDA events include any
GPU idle time induced by host dispatch. Three alternating-order baseline/candidate
pairs, one warmup and three retained samples per process (nine per build/size).

| Cells per GPU batch | Baseline median (s) | Candidate median (s) | Reduction |
|---:|---:|---:|---:|
| 1,094 | 0.167064 | 0.166431 | 0.38% |
| 1,500 | 0.167068 | 0.166427 | 0.38% |
| 2,188 | 0.166992 | 0.166329 | 0.40% |
| 52,500 | 0.877837 | 0.844841 | 3.76% |
| 210,000 | 3.090717 | 3.026923 | 2.06% |

These are isolated ionic workloads, not MPI/PDE speedups or complete action
potential trajectories. All states meet strict numerical tolerances; the largest
baseline/candidate state difference is 6.78e-21. The scalar/full/compact/fused GPU
parity test also passes for uniform and heterogeneous constants, solved and
prescribed voltage, stimulus switching, state round trips and final support.

## Benchmark forcing correction

The first full-solver small-mesh comparison failed on the unchanged baseline.
At 1,500 cells, x/y cell centres can lie exactly at the 1.5 mm stimulus-box
boundary. Decomposed mesh-centre roundoff changed the membership of cells 703
and 707, producing a 6.85 mV state difference. The stimulus count was unchanged;
the selected cells differed. This is a forcing mismatch, not evidence against
the RHS optimization. That aborted campaign is excluded from timing conclusions.

The new paired study explicitly sets x/y stimulus upper bounds to
0.001500001 m (a 1 nm offset) for both builds and both meshes. This includes
boundary centres consistently and does not cross a neighbouring centre on the
studied meshes. Production stimulus handling and existing benchmark defaults
are unchanged. The new benchmark option records the bound in metadata; serial
references with different bounds are rejected. Parity tolerances remain strict.

The paired study uses 1,500 and 52,500 cells, 1/24/48 ranks, one GPU/private MPS
service, and the same reserved CPU allocation. Each case has 200 Godunov/Euler
updates and profiles at 100/200 updates. Pair zero is discarded; three retained
pairs alternate baseline/candidate ordering. All ranks are explicitly bound.
`--skip-warmup` lets the outer paired study own warmup/discard decisions; regular
benchmark runs retain their existing discarded run. Tracing with this option is
rejected because traces require a separate discarded run.

## Reproduction and artifacts

Evidence root: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-rhs-20261004`.
`rhs-compiler-summary.json`, `rhs-expression-invariance.json`,
`resident-rhs-analysis.json` and paired-run metadata retain the evidence. Baseline
library: previous evidence root's `lib-tworld-euler-fused`; candidate:
`lib-late-state-loads` in the new root. Candidate build/parity job: 10060;
resident measurements: 10061; corrected paired study: 10063.

Build and run the resident utility in a configured isolated CUDA environment:

```bash
wmake src/ionicModels/tests/TWorldEulerPerformance
# cells, updates, retained repetitions, warmups, raw final-state file
# Pin the process to a reserved Slurm CPU before timing.
testTWorldEulerPerformance 52500 50 3 1 final-states.bin
```

The utility writes raw native-double states in state-major order for numerical
comparison. Initialization and final downloads are outside the timed window.
All repeats reset to the same initial state and model-time interval. The utility
is for controlled ionic timing; use the full solver for MPI/PDE conclusions.

## Paired Godunov/Euler results

Medians from three retained pairs, final 100 of 200 updates. Elapsed and ionic
scopes use the same critical rank in each run. All figures are seconds.

| Cells | Ranks | Baseline / candidate ionic | Baseline / candidate elapsed |
|---:|---:|---:|---:|
| 1,500 | 1 | 0.3370 / 0.3360 | 0.5425 / 0.5587 |
| 1,500 | 24 | 0.1294 / 0.1293 | 0.3242 / 0.3238 |
| 1,500 | 48 | 0.1369 / 0.1377 | 0.4159 / 0.3772 |
| 52,500 | 1 | 1.8347 / 1.7650 | 6.4660 / 6.2332 |
| 52,500 | 24 | 1.4742 / 1.4250 | 1.9267 / 1.8710 |
| 52,500 | 48 | 1.4791 / 1.4343 | 1.9538 / 1.8294 |

The large-mesh serial ionic reduction is consistent across all three pairs
(3.64–3.94%), agreeing with the resident measurement. At 24 ranks the paired
critical ionic reduction is 1.19–4.21%. At 48 it ranges from a 1.82% increase
to a 7.11% reduction: the critical-rank result remains variable.

The diagnostic median over rank ionic scopes improves in every large-mesh pair:
1.80–2.54% at 24 ranks and 2.15–3.25% at 48. This describes typical ranks, not
the application's critical path. Do not add independent rank/phase maxima or
attribute all elapsed change to the GPU; diffusion, waiting and output vary.
The small mesh shows no meaningful parallel ionic benefit, with one 48-rank
critical ionic regression of 3.87%. The optimization is workload-dependent.

All midpoint/final state and field checks pass, including serial/MPI parity.
The largest cross-build saved-state difference is 5.42e-20; files are not
byte-identical. The monitor confirmed 48 clients on the single GPU. CPU
reservation IDs, mapped CPU IDs and topology stayed identical; only the
orchestrator's inherited affinity changes after its initial allocation binding.

Keep the scheduling change because it reduces spills and consistently improves
the large resident/serial ionic workload with unchanged equations. It does not
remove the 255-register limit or solve high-MPI scaling generally. Next test
register/launch-bound constraints or smaller RHS calculation groups, checking
whether increased spilling outweighs better potential occupancy. Use the paired
multi-mesh protocol and numerical checks before adopting either.

`paired-rhs-analysis.json` retains every rank's phase scopes, pair reductions,
state hashes and maxima. The first pair is excluded from timing summaries;
three pairs are not an exhaustive statistical characterization. All jobs have
finished and the private MPS service is stopped.

After evidence export, generated meshes/fields/states were pruned (2,686,386,479 bytes). `cleanup.json` records every removed path; original phase profiles, logs, inputs, scripts and compact summaries remain.
