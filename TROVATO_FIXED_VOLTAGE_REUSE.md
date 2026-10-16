**Trovato voltage-gate coefficient reuse — 16 October 2026**

The source dependency audit identifies 28 eligible Rush–Larsen gate pairs out of 30. Their 56 support slots include three constant taus and 44 distinct nonconstant roots. Eight of those roots are cheap aliases/scalings that keep their original expressions; the optimization therefore substitutes **36 voltage/static-parameter roots**. Both RyR release pairs, ICaL `nca`, calcium/CaMK terms and ionic current remain fresh. Trovato has no native heterogeneity or sex setting; this work does not add either.

**File-by-file justification**

| File | Reason for the change |
|---|---|
| `src/ionicModels/TrovatoBatched/Trovato_2020Batch.H` | Add an opt-in compile-time reuse path for only the 36 audited roots. Retain each original full expression, aliases/scalings, constant taus and dynamic equations. The default stays full evaluation. |
| `src/ionicModels/TrovatoBatched/TrovatoBatched_cuda.cu` | Instantiate full/reused RHS kernels and add a separate internal launcher. Preserve existing launcher interfaces, bounds checks, launch geometry and state-update kernels. |
| `src/ionicModels/TrovatoBatched/TrovatoBatched.C` | Select reuse only for fixed prescribed voltage, no extrapolant and Rush–Larsen, after the first full evaluation of each outer update; include the endpoint under the same guard. |
| `src/ionicModels/tests/TrovatoFixedVoltageReuse/TrovatoFixedVoltageReuseParity.C` | Compare complete full/reused rates, support, advanced states and current against host/scalar references, including evolving calcium/release terms and input replacement between outer updates. |
| `src/ionicModels/tests/TrovatoFixedVoltageReuse/Make/files` | Register the standalone regression executable without adding it to ordinary production builds. |
| `src/ionicModels/tests/TrovatoFixedVoltageReuse/Make/options` | Supply the existing ionic, OpenFOAM and CUDA include/link dependencies for that executable. |
| `src/ionicModels/tests/TrovatoFixedVoltageReuse/README.md` | Explain fixtures, tolerances, invocation and limits so the test can be reproduced. |
| `src/ionicModels/tests/README.md` | Make the focused test discoverable alongside the preceding TNNP and GHK checks. |
| `OTHER_MODEL_VOLTAGE_REUSE_AUDIT.md` | Update the rollout status only after validation; distinguish the implemented Trovato scope from remaining candidates. |
| `IONIC_GPU_CORE_CUMULATIVE.md` | Update the remaining-work entry without changing its historical two-model timing aggregate. |
| `TROVATO_FIXED_VOLTAGE_REUSE.md` | Record this rationale, eligibility proof, results, provenance and limits for the implemented scope. |

**Eligibility and intended behavior**

Reuse requires `!solveVm && !useVmExtrapolant && !useEulerIntegrator()`. Every outer update starts with a full RHS; later substeps and the endpoint may read existing support. Empty, solved-voltage, predicted-voltage and Euler paths retain their established behavior. This introduces no cross-update cache, storage layout, allocation, kernel fusion, timestep, substep, method, precision or tolerance change. Static parameter changes in the regression exercise refresh between updates, rather than requiring production updates to static inputs.

The transitive assignment audit follows each selected root through its actual algebraic definitions, rather than their initial zero declarations. Every selected root reaches only `state_membrane_v` and static constants; none reaches concentration, CaMK, another gate state or time. Replacing the 36 guarded assignments with their original full expressions reconstructs the original batch-header token stream, apart from the template declaration and comments.

| Gate family | Cached roots | What remains fresh |
|---|---:|---|
| ICaT `b/g` | 4 | Gate states and calcium current/reversal potential. |
| IK1 `xk1` | 2 | Potassium current and reversal potential; the cached steady state also uses static extracellular potassium. |
| IKr `xrf/xrs` | 3 | Both gate states, their mixture and potassium current. |
| IKs `xs1/xs2` | 3 | Calcium-dependent current multiplier and potassium current; the second steady state remains an alias. |
| INa gates | 7 | Sodium current, CaMK-dependent multiplier and gate-state mixture; scaled taus and `jss` alias are retained. |
| If `y` | 2 | Sodium/potassium current and reversal potentials. |
| Ito `a/i1/i2` | 5 | Gate states and transient outward current. |
| INaL gates | 3 | Sodium current and CaMK multiplier; constant taus and the `tmL` alias are retained. |
| ICaL gates | 7 | Calcium/CaMK current multipliers, mixed gate states, GHK currents and `nca`; aliases/scalings and constant `jca` tau are retained. |

The two RyR release pairs are deliberately outside this table: their four support values depend on evolving calcium/CaMK/release inputs and are recalculated on every RHS.

The baseline is the checked TNNP checkpoint `1ccfc918`; it already includes the Trovato zero-voltage correction and intrinsic-stimulus ordering fix. Correctness and timing are separate acceptance evidence below.

**Direct validation results**

Slurm job 11180 completes with exit `0:0` in 1 minute 28 seconds. All sixteen configurations pass with bit-identical full/reused GPU rates, support, advanced states and extracted current. The maximum separate scalar/host rate difference is 3.55271e-15 under the unchanged direct tolerance `1e-12 + 1e-12*abs(reference)`. Memcheck and initcheck each report zero errors.

Existing regressions pass 324 all-model lifecycle cases, 48 native-heterogeneity cases, 1,872 TNNP/Trovato GHK-boundary configurations, 144 host plus 144 CUDA stimulus-ordering cases and sixteen TNNP reuse cases. The heterogeneity suite validates the models that natively support it; it does not imply heterogeneity was added to Trovato. These checks preserve the preceding correctness fixes and production bypass behavior.

Compiler resource usage is 255 registers with 104 stack bytes for the full RHS and 255 registers with 56 stack bytes for reuse. This is static compiler information, not measured occupancy or a timing result.

**Matched native measurement controls**

The campaign compares baseline ionic library SHA256 `11db5600951f16d37f097482a0900ed509387f255feb14ccc9ebe75ebc1773ab` with the frozen candidate `cb4baea65723611965238c835be7d9469bd2aad6f6ca743a532766474b6edea2`. Seven dependent shared libraries are identical. All 24 ranks' actual loaded ionic-library paths are checked. Candidate metadata identifies the base commit plus the exact frozen production patch, rather than presenting modified code as the clean base revision.

The actual uniform model uses 52,500 cells, 55 ms physical duration, Godunov/Rush–Larsen, a 25 microsecond outer timestep, four 6.25 microsecond substeps and float64. The same solver executable, inputs, mesh, rank count, output schedule and numerical settings are used in both builds. An ordinary 24-core Slurm allocation runs private MPS, with detailed CUDA profiling and Nsight disabled. Two discarded 10 ms warmups must pass cross-build parity before three alternating-order retained pairs. No heterogeneous fixture is invented for a model without that feature.

**Matched native results and conclusion**

| Measurement | Baseline → reuse (s) | Time reduction |
|---|---:|---:|
| Full-run median | 33.155572 → 29.558991 | **10.85%** |
| Ionic-phase median | 15.216762 → 12.412448 | **18.43%** |

All three retained pairs are faster, with full-run reductions of 10.18%, 10.85% and 11.19%. Independent auditing passes fifteen saved snapshot pairs and three complete final-state pairs, including all 46 states. Every saved array is bit-identical and finite. The discarded warmup pair passes cross-build parity and its result is retained separately. These observations support promoting this specific implementation.

Ionic phase is the host `cardiac::ionic.advance` scope, including preparation, transfers, submissions and completion waits. The reported value is the median across runs of each run's median rank accumulation over the final 44 ms. It is not pure GPU arithmetic time and cannot be added to overlapping phase counters. Diffusion-phase medians change from 5.996119 to 5.913853 s, so the full-run saving is not attributed entirely to a kernel-time counter.

Slurm job 11181 completes with exit `0:0`. Three paired runs of one uniform fixture on one local GPU establish a consistent local improvement, not a universal all-model/HPC speedup, physiological validation or convergence result. These percentages are incremental from `1ccfc918` and must not be added to gains measured against other baselines. No timestep, substep, integrator, precision or tolerance was relaxed.

Full evidence is under `/home/simao/cardiacFoam-runs/trovato-voltage-reuse-20261016`; frozen libraries, binaries, exact tested source and compressed native exports are archived under `/mnt/backup/simao/cardiacFoam-runs/trovato-voltage-reuse-20261016`. The report's file ledger documents every repository file changed by this rollout; campaign helper rationale is recorded separately above.

**Campaign helper justification**

The following controls live under `/home/simao/cardiacFoam-runs/trovato-voltage-reuse-20261016`, outside production code. They adapt the preceding TNNP campaign to Trovato's actual uniform-only model and 46-state output. Numerical comparison rules are retained.

| Helper | Purpose |
|---|---|
| `build-validate.slurm` | Build an isolated candidate and run direct parity, sanitizers and existing regressions under Slurm. |
| `check_source.py` | Require repository and isolated source hashes to match the frozen manifest before/after checks and timing. |
| `campaign.py` | Run discarded warmups and alternating paired full-solver measurements; require strict parity and verify the loaded ionic library in all ranks. |
| `run_case.py` | Register Trovato's `myocyte` preset, record a uniform fixture and truthfully identify the exact frozen candidate patch. It introduces no heterogeneity. |
| `run_mps.sh` | Own a private MPS service and benchmark lock while leaving foreign services untouched; use the same service for both builds. |
| `timing.slurm` | Request an ordinary 24-core allocation and execute the matched, untraced campaign plus independent numerical audit. |
| `verify_numerical.py` | Independently check exported hashes, actual libraries, fixed controls, all saved fields, all 46 final states and phase summaries. |

`manifest.json`, `candidate.patch` and `source-dependency-audit.json` preserve the exact inputs, production delta and eligibility/token proof. Generated logs and results preserve failures as well as successes; a timing gain is not assumed from the source audit.
