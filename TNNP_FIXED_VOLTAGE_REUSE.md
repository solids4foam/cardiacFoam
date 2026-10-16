**TNNP voltage-gate coefficient reuse — 16 October 2026**

The CUDA TNNP path can reuse all twenty existing tau/steady-state support roots for `Xr1`, `Xr2`, `Xs`, `m`, `h`, `j`, `d`, `f`, `s` and `r` while prescribed voltage and cell constants remain unchanged within one outer update. Their transitive mutable input is voltage alone. Calcium-dependent `fCa`/`g` rates, concentrations, other gate states, intrinsic stimulus and ionic current are freshly evaluated. This builds on the zero-voltage correction in `299dd741`; it is separate from that correctness change.

The change touches three production files: the batch evaluator adds a default-full compile-time specialization, the CUDA file adds its reused specialization/launcher, and the wrapper selects it. The guard is `!solveVm && !useVmExtrapolant && !useEulerIntegrator()`. Every outer update starts with a full evaluation; only later RHS evaluations and the endpoint can reuse support. Empty batches still return before dispatch. Euler, solved/predicted voltage, default host-batch and null-support calls retain full evaluation. There is no cross-outer-step cache or new allocation, synchronization, support layout or kernel sequence. Timestep, substeps, integration method, precision and tolerance settings are unchanged.

The twenty original full expressions are retained exactly; a transitive dependency/token audit confirms that all other batch-header equations are unchanged. Static tissue tables are not updated during a run. The test's parameter-table replacement between outer updates exercises refresh correctness, rather than requiring production updates to static inputs.

**Direct correctness and regression evidence**

Slurm job 11159 completes with exit `0:0` in 1 minute 9 seconds. All sixteen direct configurations produce bit-identical full-versus-reused GPU rates, support, advanced states and endpoint current. The largest independent scalar/host rate difference is 1.77636e-15 under the existing direct tolerance `1e-12 + 1e-12*abs(reference)`.

Configurations combine two substep durations, 1/257 cells, resting/varied states and uniform/native/blended heterogeneous constants. Each runs twelve outer updates with four RL substeps, including branch-adjacent -40/-60 mV cells, tiny/zero voltages, active intrinsic stimulus, poisoned support before each first-full evaluation and changed voltage/parameters/states between outer updates. The scalar reference evaluates both TNNP rates and algebraics; null-support evaluation remains valid.

Memcheck and initcheck each report zero errors. Existing checks pass 324 all-model lifecycle cases, 48 native-heterogeneity cases, 1,872 TNNP/Trovato GHK-boundary configurations and the TNNP Euler-fusion/constant-residency suite. These cover the guarded bypass modes and the preceding correctness fix. Static compiler usage is 197 registers for the full RHS and 205 for reuse, with zero stack bytes in both; these numbers do not establish achieved occupancy or speedup.

**Matched native measurements**

The native campaign compares frozen baseline `299dd741` (ionic library `08061bab812cf131002ab346faffea3a697f5f13ef60f3fcc3bc42e0d0151ec9`) with the exact reuse patch (ionic library `11db5600951f16d37f097482a0900ed509387f255feb14ccc9ebe75ebc1773ab`). All seven dependent shared libraries remain identical. Actual loaded ionic-library paths are verified in all 24 ranks.

Uniform and native/blended heterogeneous fixtures use 52,500 cells, 55 ms duration, Godunov/Rush–Larsen, 25 microsecond outer steps, four 6.25 microsecond substeps, float64 and an ordinary 24-core Slurm allocation with private MPS. Each fixture has two discarded 10 ms warmups and three alternating-order retained pairs. Detailed CUDA profiling and Nsight are disabled. All settings, physical inputs, output schedule and the solver executable are matched between builds.

| Fixture | Full-run median baseline → reuse (s) | Full-run reduction | Ionic-phase median baseline → reuse (s) | Ionic-phase reduction |
|---|---:|---:|---:|---:|
| Uniform | 22.793212 → 19.251454 | 15.54% | 8.933865 → 6.324328 | 29.21% |
| Heterogeneous | 22.602784 → 19.142081 | 15.31% | 9.025279 → 6.394879 | 29.14% |

All six retained pairs are faster. Paired full-run reductions are 16.92%, 13.73%, 15.78% (uniform) and 15.31%, 15.71%, 15.23% (heterogeneous). Independent auditing passes all thirty saved snapshot pairs and six complete 17-state final pairs under unchanged strict tolerances; every saved array is also bit-identical. Both fixtures' discarded warmups pass separately preserved cross-build parity checks.

Ionic phase means the host `cardiac::ionic.advance` scope, including preparation, transfers, submissions and completion waits. Values are medians across runs of each run's median rank accumulation over the final 44 ms. They are not pure kernel times and cannot be added to overlapping phase counters. Diffusion-phase medians are 4.984239 → 4.899358 s (uniform) and 4.920086 → 4.846525 s (heterogeneous), so the observed full-run change is not assigned wholly to a GPU arithmetic counter.

Native job 11160 completes with exit `0:0` in 5 minutes 27 seconds; the independent warmup archival audit, job 11161, also completes with exit `0:0`. Three pairs per fixture on one local GPU establish a consistent local improvement, not a universal all-model/HPC speedup or a long-horizon physiological/convergence result. This incremental gain must not be added to percentages from earlier campaigns with different baselines.

Controls, exact source hashes, the twenty-root dependency audit, sanitizer/regression logs, all paired results and the independent numerical audit are under `/home/simao/cardiacFoam-runs/tnnp-voltage-reuse-20261016`. Frozen libraries, binaries and compressed native snapshots are archived under `/mnt/backup/simao/cardiacFoam-runs/tnnp-voltage-reuse-20261016`. Candidate metadata records the base commit plus the exact frozen production patch, rather than representing an uncommitted source change as a clean base revision.

The reviewed Luna audit of the remaining models is summarized in [OTHER_MODEL_VOLTAGE_REUSE_AUDIT.md](OTHER_MODEL_VOLTAGE_REUSE_AUDIT.md). Trovato's 28 eligible gate pairs are the next dense candidate; calcium/release terms and full rates/current must stay fresh. Fabbri needs an additional internal-clamp guard, Gaur/Grandi have alpha/beta consumers to preserve, and the cheapest models require measurement before adding support loads.
