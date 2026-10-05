# Gaur RHS arithmetic optimization — 2026-10-05

The batched Gaur RHS now evaluates its eight fixed eighth-power expressions
using three double-precision multiplications: square, fourth power, eighth
power. The fractional power 1.4 retains general `pow`. Constants, equations,
state/rate/support layouts and Euler/Godunov integration retain their meanings.
Floating-point rounding can differ, so promotion requires numerical parity.
The scalar equation evaluator retains the original `pow` expressions.

NVIDIA recommends explicit multiplication for small integer powers and notes
the register/instruction cost of general exponentiation in its
[CUDA Best Practices Guide](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/index.html).
The measured result below applies to this implementation and machine.

## Investigation and candidate selection

A separate prototype moved Gaur's 29 old-state loads to first use and its
29 rate/31 support stores to the first point where their inputs were available.
An independent token check confirmed unchanged remaining equations and identical
load/store expressions. It passed scalar/batched parity, but registers rose from
254 to 255 and resident large-batch gains were only 1.4–1.5%, with minimal
small-batch changes. That scheduling prototype is retained only in the experiment
artifacts; the source change selects the stronger arithmetic candidate.

For the integer-power candidate, sm_86 declarations remain 254 registers/thread
and zero stack bytes. Static Gaur-kernel SASS instructions drop from 8,544 to
8,384 (including dump padding). This is not a measurement of executed instruction
counts, achieved occupancy or stalls. The gain therefore does not require a
reduction in declared registers. Hardware counters remain restricted.

## Parity gates

The new `testGaurEulerRhs` checks GPU and CPU-batched evaluation against the
independent original scalar equations using the same Euler update. It covers
257 cells, prescribed/solved voltage, 100 updates, stimulus switching, state
roundtrip, -47.13/-40/0 mV branches, calcium-release conditions and every compact
support slot. CUDA null-support rates must match full-support rates.

Largest scalar/CUDA differences in that test: states 2.22e-16, rates 2.27e-13,
support 1.82e-12, current 2.84e-14. All pass the unchanged
`1e-12 + 1e-10*abs(reference)` criterion. This is equation/Euler parity,
not scalar RKF45 accuracy or model-fidelity characterization.

All 15 paired resident baseline/candidate state/rate/support/current comparisons
also pass; maximum absolute difference is 1.08e-19. The discarded scheduling
prototype passed the same comparisons with maximum difference 9.76e-19.

## Resident measurements

One RTX 4000 Ada, driver 575.57.08, CUDA 11.5 sm_86, one reserved/pinned CPU
core. Fixed quiet prescribed voltage, 100 tissue updates, five Euler substeps
at 0.0004 ms. Three alternating-order baseline/candidate pairs, one warmup and
three retained repetitions per process. Transfers, PDE, setup and final output
are outside timing; CUDA-event intervals include submission-induced gaps.

Median host milliseconds per update; pair ranges describe speed reductions.

| Cells/client | Baseline | Integer powers | Reduction | Paired reductions |
|---:|---:|---:|---:|---:|
| 32 | 0.4321 | 0.3949 | 8.60% | 8.41–12.40% |
| 1,094 | 1.2383 | 1.1103 | 10.34% | 10.20–10.52% |
| 2,188 | 1.2392 | 1.1094 | 10.48% | 10.40–10.48% |
| 52,500 | 6.2072 | 5.5515 | 10.56% | 10.52–10.58% |
| 210,000 | 24.1396 | 21.8072 | 9.66% | 9.62–9.67% |

The reduction is positive in every retained pair at every measured size.
Resident improvements alone do not establish MPI/PDE speedup.

## Full Godunov/Euler confirmation

Job 10089 compares the original CUDA library, the arithmetic candidate and
candidate host execution on 1,500/52,500-cell meshes at 1/24/48 ranks. One
outer discarded pair and three retained pairs, 200 updates at dt=2e-6 s,
five Euler substeps, identical benchmark stimulus bound 0.001500001 m,
recorded allocated CPU bindings and one GPU/private MPS service.

All 72 configurations complete; 48 parallel-to-serial and 16 serial
cross-configuration state/field comparisons pass. Largest serial cross-build
state difference is 1.56e-13. The table uses the final 100 updates, excluding
initialization and the first half. Ionic values are maximum-rank phase medians;
elapsed values are maximum-rank solver medians, not complete wall times.

| Mesh cells | Ranks | Baseline ionic (s) | Candidate ionic (s) | Ionic reduction | Elapsed reduction |
|---:|---:|---:|---:|---:|---:|
| 1,500 | 1 | 0.127429 | 0.114952 | +9.79% | +4.86% |
| 1,500 | 24 | 0.060875 | 0.055667 | +8.56% | +3.88% |
| 1,500 | 48 | 0.092908 | 0.089868 | +3.27% | -6.15% |
| 52,500 | 1 | 0.656815 | 0.589588 | +10.24% | +5.64% |
| 52,500 | 24 | 0.535248 | 0.478067 | +10.68% | +8.03% |
| 52,500 | 48 | 0.546860 | 0.488246 | +10.72% | +9.89% |

Large-mesh critical ionic time improves in every retained pair at all three
rank counts. Whole-solver elapsed improves in every pair at 24/48 ranks by
5.1–9.0% / 8.6–10.3%; at one rank the elapsed gain is inconsistent across
pairs because diffusion is a larger share of the workload.

The small mesh's 24-rank ionic result includes one slower candidate pair;
its median does not establish a consistent improvement. Small/48 ionic time
improves in all pairs, but elapsed regresses in all pairs in the initial
campaign. Median implicit-diffusion time is 0.141380 s baseline and 0.164285 s
candidate, with identical logged linear-solver iteration totals (1,938).
This locates the measured timing difference in another phase; it does not
establish its cause. A focused independent small/48 repeat checks reproducibility.

The independent small/48 repeat (job 10092, the same protocol and three
retained pairs) gives only +0.77% median ionic reduction, with inconsistent
pair ordering, and -1.11% elapsed reduction with mixed paired results
(-1.11%, -3.67%, +1.49%). Its diffusion medians are 0.140543/0.144241 s.
The initial 6% elapsed regression is not reproduced; neither campaign
establishes a reliable small/48 whole-solver benefit. Both campaigns remain
visible in the evidence, rather than combining them into a favorable average.
All 24 repeat configurations and their parity/binding checks pass.

## Next target and retained evidence

Keep calibration per model, mesh and decomposition. The clear confirmed gain
here is the larger-mesh ionic path at 24/48 clients; all-configuration/backend
selection still includes CPU costs and other solver phases. The shared node
has concurrent CPU studies, so paired comparisons and their variation matter.
Observed phase timings do not identify a GPU stall cause.

The TWorld source audit finds 89 exponential and 77 general-power occurrences,
including six fixed cubes and six fixed fourth powers. These source counts
are not executed instruction counts. The next arithmetic experiment can test
those fixed powers with TWorld's scalar/full/compact/fused parity suite and
matched resident/MPI measurements. Configurable and fractional exponents must
retain their intended semantics. TWorld source is unchanged in this step.

Evidence root:
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-gaur-rhs-20261005`.
Frozen original library: previous campaign's `lib-configurable`; final candidate:
`lib-power8`. `manifest.json`, `source-math-audit.json`, parity logs,
`resident-power8-analysis.json`, `pipeline/results.json`,
`small48-repeat/results.json` and `solver-audit.json` retain compact evidence.
Scheduling source/results and expression checks are also retained. Job 10085
failed on an experiment-script label after its first parity check; it is excluded,
and corrected job 10086 provides the complete scheduling sweep. Full all-model
SASS dumps were removed after exporting the Gaur kernels and static comparison.
Solver meshes/fields and resident raw arrays are pruned after parity exports.
The normal install and the other checkout are unchanged; private MPS services
are stopped after their jobs.
