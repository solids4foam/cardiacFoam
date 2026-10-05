# TWorld CUDA Euler support traffic and rate stores

The first TWorld optimization after the one-GPU MPI study keeps Euler,
Godunov and the existing model equations. It changes what the CUDA RHS
materializes and when it stores completed rates. The baseline library is
`e1925640`; benchmark workflows are from `863eeddc`.

During each intermediate Euler stage, TWorld now skips the 88 tau/steady-state
support values used by Rush–Larsen. Euler still receives every rate, and the
current support slot remains valid. The final RHS evaluation writes all 89
support slots and all rates, preserving output, checkpoint and derivative
access. Rush–Larsen continues to use full-support evaluation at every stage.

With five substeps, this avoids 440 double stores per cell per tissue update:
184.8 MB of nominal support writes on the 52,500-cell mesh. This is the count
of omitted stores, not a measured reduction in DRAM traffic. Kernel launch
count remains 12 per tissue update; no additional Euler fusion is introduced.

Each rate is also stored after its last computational use, rather than
retaining all completed rates until the end of the RHS. All 490 local double
expressions retain their original text and order, and all 93 rate destinations
and source values are preserved. States remain an immutable input snapshot
during the RHS; the existing separate Euler kernel updates them afterward.

## Validation

The GPU test in `src/ionicModels/tests/TWorldEulerRhs` compares full-support
and specialized evaluation, and independently compares every state, rate
and current with the scalar TWorld implementation. It exercises 257 cells,
a partially filled CUDA block, paired tissue/sex settings 0/0, 1/1 and 2/2
through heterogeneous constants, internal/external voltage integration,
stimulus onset/offset, a host-state roundtrip and final full support.

All checks passed. Full/specialized GPU state differences were zero; the
largest state difference against the scalar reference was 1.42e-14. Skipped
intermediate gate support remained untouched. Final full support and rates
passed comparison.

Small (1,500-cell) and large (52,500-cell) coupled cases passed host/CUDA and
profile/control field checks. The final candidate's saved states match the
baseline exactly on both meshes. The comparison checks all states, not just
voltage or activation time. Generated state errors, field errors, timings,
profiling snapshots, Nsight CSVs and library hashes are retained locally.
The small Rush–Larsen/Godunov and Euler/SBDF2 host/CUDA and profiling/control
compatibility checks also passed.

## Measurements

Jobs 10017/10021 built isolated candidate libraries; job 10018 compared the
baseline with support omission alone. Job 10026 tested the final candidate
with rate-store ordering. Baseline and support-only serial timings each
retain three repetitions; final-candidate serial timing retains one. All
have a discarded run and separate traced/control cases. These are shared-node
characterizations, with no statistical confidence interval.

| Mesh | Baseline total kernel time (s) | Final total kernel time (s) | Reduction | Baseline solver wall (s) | Final solver wall (s) |
|---|---:|---:|---:|---:|---:|
| 1,500 cells | 0.356945 | 0.341260 | 4.4% | 1.14293 | 1.06427 |
| 52,500 cells | 2.037286 | 1.916684 | 5.9% | 8.47783 | 8.41138 |

Each kernel trace covers 100 tissue updates, 500 ionic substeps and 1,200
launches. CUDA kernel time is summed across kernel instances in one solver
process. Whole solver wall also includes initialization, CPU diffusion and
output, explaining why the larger case's wall improvement is small despite
the kernel-time reduction. These measurements do not establish an equivalent
speedup for the full electrophysiology solve.

Sustained 1,000-update tests also used one GPU with MPS, with one discarded
and one retained run at each decomposition. All field and state checks
passed. In the sustained cases, voltage and all three compared fields are
identical at the same decomposition; the largest
difference in other ionic states is 6.94e-18. All 16 processor state files
pass the state comparison.

| MPI ranks | Baseline wall (s) | Candidate wall (s) | Baseline final 500 updates (s) | Candidate final 500 updates (s) | Baseline maximum-rank ionic phase (s) | Candidate maximum-rank ionic phase (s) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 61.620 | 64.205 | 28.206 | 29.715 | 10.141 | 9.700 |
| 16 | 24.085 | 23.098 | 9.954 | 9.429 | 7.990 | 7.530 |

The 16-rank post-startup window improved by 5.3% in this comparison. At one
rank, the ionic phase improved but total elapsed time worsened. CPU diffusion,
output and shared-node conditions affect total time; these results support
a modest ionic improvement without establishing a universal solver speedup.

A direct CUDA-event probe uses fixed resting-state inputs, batch sizes 1,500,
3,282 and 52,500, 20 warmup launches and five samples of 200 RHS calls. It
compares isolated full-support and compact-support kernels. This separates
RHS latency from the PDE and MPI launch costs; it does not represent a full
wavefront or evolving-state simulation. Each library runs in a separate
process to avoid duplicate OpenFOAM runtime registrations.
The probe was repeated in reverse library order and confirmed the ranking;
the summary combines ten samples per kernel/batch size across both orders.

| Batch cells | Baseline RHS (ms) | Candidate intermediate Euler RHS (ms) | Reduction |
|---:|---:|---:|---:|
| 1,500 | 0.572121 | 0.543764 | 5.0% |
| 3,282 | 0.573596 | 0.544459 | 5.1% |
| 52,500 | 2.986770 | 2.800555 | 6.2% |

## Register and stack limits

| Kernel | Registers/thread | Declared stack bytes/thread |
|---|---:|---:|
| Baseline full support | 255 | 824 |
| Support omission only: full support | 255 | 840 |
| Support omission only: intermediate Euler | 255 | 1,456 |
| Final candidate: full support | 255 | 408 |
| Final candidate: intermediate Euler | 255 | 1,368 |

Rate-store ordering reduces the full-support stack, but compact evaluation
still has a larger stack than the baseline. The measured kernel reduction
therefore does not prove reduced register pressure or spill traffic. The
255-register limit remains. Resource declarations come from sm_86 code via
`cuobjdump`; actual occupancy and local-memory transactions have not been
profiled, and Correction (2026-10-05): Nsight Compute is installed outside PATH; compatible-version counter access is restricted (`ERR_NVGPUCTRPERM`). See [resource investigation](GPU_EP_HARDWARE_RESEARCH.md).

The next kernel work should inspect component-wise temporary lifetimes and
compare block sizes using both small per-rank batches and large batches.
Another large fused RHS should first demonstrate acceptable register and
stack use. For transfer efficiency, uniform constants already remain resident;
heterogeneous constants still need safe change tracking to avoid repeated
flattening/uploads. Vm/current transfers remain necessary while the PDE runs
on the CPU.

Local evidence is under
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`: the
`tworld-euler-*` benchmark directories and logs,
`tworld-optimization-comparison.json`, `tworld-library-hashes.json`,
`tworld-kernel-probe-*.csv`, `tworld-kernel-probe-summary.json` and
`tworld-euler-scheduled-kernel-resources.txt`. Generated fields, meshes and
raw traces are removed after compact validation evidence is preserved.
