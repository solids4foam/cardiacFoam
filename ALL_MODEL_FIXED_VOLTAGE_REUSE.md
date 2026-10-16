**Complete model rollout for fixed-voltage coefficient reuse — 16 October 2026**

The common backend already serves all twelve physiological batched models and the manufactured wrapper. This rollout applies the same coefficient-reuse construction to every remaining eligible model, with explicit full-evaluation fallbacks. Baseline `714b366e` includes the independently reproduced Grandi finite-limit correction; correctness changes are not counted as optimization gains. Timestep, substeps, solver method, precision, tolerances and state/support layouts remain unchanged.

**Shared policy and per-model invariance**

`canReuseVoltageGateSupport(modelAllowsReuse)` requires prescribed voltage, no pending voltage predictor, Rush–Larsen and any additional model condition. Each outer solve starts with a full RHS; later RHS evaluations and the endpoint may reuse existing support. There is no cross-outer-step cache. Fabbri requires its internal time-dependent clamp to be disabled, both at wrapper selection and inside the reused evaluator. Gaur `aa` and Grandi late-sodium `ml` retain the alpha/beta work required by their original rate expressions. Aliev–Panfilov's tau depends on evolving recovery state, so full evaluation is its correct policy; no safe complete pair is omitted. The manufactured wrapper has no physiological channel coefficient set.

Only Bueno–Orovio, TNNP, ToRORd and TWorld have native heterogeneity; the absence elsewhere is intentional. Static heterogeneity/sex settings are not updated per mesh point. A model's source dependency audit determines which coefficients may be reused, rather than treating every support slot as invariant.

| Newly covered model | Cached root expressions | Additional restriction / fresh terms |
|---|---:|---|
| Courtemanche | 24 | Keep calcium-dependent fCa and Fn-driven release u/v fresh; release w is voltage-only. |
| PerisYague | 21 | Keep fCa, qCa and Fn-driven release u/v fresh; retain shared aliases. |
| Stewart | 24 | Keep subspace-calcium-dependent fCass fresh. |
| Gaur | 18 | Keep calcium/CaMK/release terms and original aa alpha/beta rate fresh. |
| Grandi | 23 | Keep local calcium-buffer pairs and original late-sodium ml alpha/beta rate fresh. |
| Fabbri | 31 | Require internal clamp disabled; keep calcium-dependent fCa fresh. |
| BuenoOrovio | 6 | Keep current fresh and native per-cell constants; benchmark the small kernel. |

**Every changed production file and its reason**

| File | Justification |
|---|---|
| `src/ionicModels/ionicModel/batchedIonicModel.H` | Centralize the established fixed-voltage/no-predictor/RL guard, with an explicit per-model eligibility argument; allocation, synchronization and integration are unchanged. |
| `src/ionicModels/TWorldBatched/TWorldBatched.C` | Use the common guard with logic equivalent to the previously checked local guard; preserve first-full and endpoint dispatch. |
| `src/ionicModels/ToRORd_dynClBatched/ToRORd_dynClBatched.C` | Use the common guard with logic equivalent to the previously checked local guard; preserve first-full and endpoint dispatch. |
| `src/ionicModels/TNNPBatched/TNNPBatched.C` | Use the common guard with logic equivalent to the previously checked local guard; preserve first-full and endpoint dispatch. |
| `src/ionicModels/TrovatoBatched/TrovatoBatched.C` | Use the common guard with logic equivalent to the previously checked local guard; preserve first-full and endpoint dispatch. |
| `src/ionicModels/CourtemancheBatched/Courtemanche_1998Batch.H` | Reuse only 24 audited roots; retain each original full expression, default/null-support behavior, aliases and dynamic equations. Keep calcium-dependent fCa and Fn-driven release u/v fresh; release w is voltage-only. |
| `src/ionicModels/CourtemancheBatched/CourtemancheBatched_cuda.cu` | Instantiate full/reused RHS variants and add a matching internal launcher; keep old interfaces, bounds checks, geometry and advancement kernels. |
| `src/ionicModels/CourtemancheBatched/CourtemancheBatched.C` | Select the reused variant only under the shared policy after a full first RHS, including the endpoint; preserve all bypass paths. |
| `src/ionicModels/PerisYagueBatched/PerisYague_2022Batch.H` | Reuse only 21 audited roots; retain each original full expression, default/null-support behavior, aliases and dynamic equations. Keep fCa, qCa and Fn-driven release u/v fresh; retain shared aliases. |
| `src/ionicModels/PerisYagueBatched/PerisYagueBatched_cuda.cu` | Instantiate full/reused RHS variants and add a matching internal launcher; keep old interfaces, bounds checks, geometry and advancement kernels. |
| `src/ionicModels/PerisYagueBatched/PerisYagueBatched.C` | Select the reused variant only under the shared policy after a full first RHS, including the endpoint; preserve all bypass paths. |
| `src/ionicModels/StewartBatched/Stewart_2009Batch.H` | Reuse only 24 audited roots; retain each original full expression, default/null-support behavior, aliases and dynamic equations. Keep subspace-calcium-dependent fCass fresh. |
| `src/ionicModels/StewartBatched/StewartBatched_cuda.cu` | Instantiate full/reused RHS variants and add a matching internal launcher; keep old interfaces, bounds checks, geometry and advancement kernels. |
| `src/ionicModels/StewartBatched/StewartBatched.C` | Select the reused variant only under the shared policy after a full first RHS, including the endpoint; preserve all bypass paths. |
| `src/ionicModels/GaurBatched/Gaur_2021Batch.H` | Reuse only 18 audited roots; retain each original full expression, default/null-support behavior, aliases and dynamic equations. Keep calcium/CaMK/release terms and original aa alpha/beta rate fresh. |
| `src/ionicModels/GaurBatched/GaurBatched_cuda.cu` | Instantiate full/reused RHS variants and add a matching internal launcher; keep old interfaces, bounds checks, geometry and advancement kernels. |
| `src/ionicModels/GaurBatched/GaurBatched.C` | Select the reused variant only under the shared policy after a full first RHS, including the endpoint; preserve all bypass paths. |
| `src/ionicModels/GrandiBatched/Grandi_2011Batch.H` | Reuse only 23 audited roots; retain each original full expression, default/null-support behavior, aliases and dynamic equations. Keep local calcium-buffer pairs and original late-sodium ml alpha/beta rate fresh. |
| `src/ionicModels/GrandiBatched/GrandiBatched_cuda.cu` | Instantiate full/reused RHS variants and add a matching internal launcher; keep old interfaces, bounds checks, geometry and advancement kernels. |
| `src/ionicModels/GrandiBatched/GrandiBatched.C` | Select the reused variant only under the shared policy after a full first RHS, including the endpoint; preserve all bypass paths. |
| `src/ionicModels/FabbriBatched/Fabbri_2017Batch.H` | Reuse only 31 audited roots; retain each original full expression, default/null-support behavior, aliases and dynamic equations. Require internal clamp disabled; keep calcium-dependent fCa fresh. |
| `src/ionicModels/FabbriBatched/FabbriBatched_cuda.cu` | Instantiate full/reused RHS variants and add a matching internal launcher; keep old interfaces, bounds checks, geometry and advancement kernels. |
| `src/ionicModels/FabbriBatched/FabbriBatched.C` | Select the reused variant only under the shared policy after a full first RHS, including the endpoint; preserve all bypass paths. |
| `src/ionicModels/BuenoOrovioBatched/BuenoOrovio_2008Batch.H` | Reuse only 6 audited roots; retain each original full expression, default/null-support behavior, aliases and dynamic equations. Keep current fresh and native per-cell constants; benchmark the small kernel. |
| `src/ionicModels/BuenoOrovioBatched/BuenoOrovioBatched_cuda.cu` | Instantiate full/reused RHS variants and add a matching internal launcher; keep old interfaces, bounds checks, geometry and advancement kernels. |
| `src/ionicModels/BuenoOrovioBatched/BuenoOrovioBatched.C` | Select the reused variant only under the shared policy after a full first RHS, including the endpoint; preserve all bypass paths. |

**Every regression/documentation file and its reason**

| File | Justification |
|---|---|
| `src/ionicModels/tests/AllModelVoltageReuse/FixedVoltageReuseHarness.H` | Share complete rate/support/state/current comparisons, scalar/host references, poisoned support, input replacement and CUDA ownership checks across separate enum-safe model translation units. |
| `src/ionicModels/tests/AllModelVoltageReuse/AllModelVoltageReuse.C` | Attempt every model and report failures independently; cover Aliev's justified fallback alongside optimized paths. |
| `src/ionicModels/tests/AllModelVoltageReuse/CourtemancheReuse.C` | Bind the actual Courtemanche equations, launchers, valid state/parameter fixtures and model-specific restrictions to the common regression. |
| `src/ionicModels/tests/AllModelVoltageReuse/PerisYagueReuse.C` | Bind the actual PerisYague equations, launchers, valid state/parameter fixtures and model-specific restrictions to the common regression. |
| `src/ionicModels/tests/AllModelVoltageReuse/StewartReuse.C` | Bind the actual Stewart equations, launchers, valid state/parameter fixtures and model-specific restrictions to the common regression. |
| `src/ionicModels/tests/AllModelVoltageReuse/GaurReuse.C` | Bind the actual Gaur equations, launchers, valid state/parameter fixtures and model-specific restrictions to the common regression. |
| `src/ionicModels/tests/AllModelVoltageReuse/GrandiReuse.C` | Bind the actual Grandi equations, launchers, valid state/parameter fixtures and model-specific restrictions to the common regression. |
| `src/ionicModels/tests/AllModelVoltageReuse/FabbriReuse.C` | Bind the actual Fabbri equations, launchers, valid state/parameter fixtures and model-specific restrictions to the common regression. |
| `src/ionicModels/tests/AllModelVoltageReuse/BuenoOrovioReuse.C` | Bind the actual BuenoOrovio equations, launchers, valid state/parameter fixtures and model-specific restrictions to the common regression. |
| `src/ionicModels/tests/AllModelVoltageReuse/AlievPanfilovReuse.C` | Bind the actual AlievPanfilov equations, launchers, valid state/parameter fixtures and model-specific restrictions to the common regression. |
| `src/ionicModels/tests/AllModelVoltageReuse/Make/files` | Register the focused test translation units and executable. |
| `src/ionicModels/tests/AllModelVoltageReuse/Make/options` | Link existing OpenFOAM/ionic/CUDA dependencies without adding a production dependency. |
| `src/ionicModels/tests/AllModelVoltageReuse/README.md` | Record invocation, model fixtures, fallback checks, tolerances and validation limits. |
| `src/ionicModels/tests/README.md` | Make the complete-model regression discoverable. |
| `OTHER_MODEL_VOLTAGE_REUSE_AUDIT.md` | Replace rollout-status gaps with tested implementation or justified fallback, preserving historical source audit evidence. |
| `IONIC_GPU_CORE_CUMULATIVE.md` | Update remaining-work status without modifying its historical timing aggregate. |
| `ALL_MODEL_FIXED_VOLTAGE_REUSE.md` | Record per-file rationale, exact eligibility, correctness and performance results, provenance and limits. |

**Validation and measurement contract**

Each eligible model must pass direct full/reused scalar/host/CUDA rate/support/state/current checks, actual RL advances, sanitizers and actual wrapper lifecycle modes. Fabbri must also cross internal clamp transitions while reusing no stale support. Aliev must demonstrate changing recovery tau at fixed voltage and retain full evaluation. The shared guard changes in earlier models require their existing direct regressions. Matched native runs keep mesh, physical inputs, timesteps, four substeps, integrator, precision, rank count and output schedule fixed. Each model's timing is reported separately; no all-model speedup is assumed or obtained by summing percentages. Small-model neutral results and regressions must be retained and evaluated.

Campaign controls and per-model eligibility/token proofs live under `/home/simao/cardiacFoam-runs/all-model-voltage-reuse-20261016`; frozen source, libraries, binaries and compressed native snapshots are archived under `/mnt/backup/simao/cardiacFoam-runs/all-model-voltage-reuse-20261016`. Production changes, correctness and timing conclusions are recorded separately below before promotion.

**Executed correctness checks**

Slurm job 11188 completed with exit 0. All 120 optimized configurations and eight Aliev fallback checks pass. Compute-sanitizer memcheck and initcheck each report zero errors. TNNP, Trovato, ToRORd and the existing TWorld direct regressions also pass against the candidate library; all-model lifecycle passes 324 cases, native heterogeneous constants 48, TNNP/Trovato GHK boundaries 1,872, Grandi numerical boundaries 2,232, and stimulus ordering 144 host plus 144 CUDA cases. The existing TWorld executable is the frozen checked binary; the other direct executables are rebuilt from the frozen candidate source.

The new direct suite compares every rate/support slot, actual CUDA RL state advances and support current after each RHS/endpoint. Scalar/host references, null-support full calls, poisoned support, changed voltage/constants and dynamic-state replacement are covered. The native runs below also check the actual exported ionic-current field. Existing tolerances are unchanged (`1e-12 + 1e-12*abs(reference)` for the new direct suite); byte equality is a separate observation.

| Model | Configurations | Max rate / support / state / current-slot difference | CUDA full/reuse byte equality |
|---|---:|---|---|
| Courtemanche | 16 | 0 / 0 / 0 / 0 | yes |
| PerisYague | 16 | 2.33147e-15 / 2.27374e-13 / 2.81893e-18 / 1.13687e-13 | no; within unchanged tolerance |
| Stewart | 16 | 2.71051e-20 / 1.42109e-14 / 0 / 1.42109e-14 | no; within unchanged tolerance |
| Gaur | 16 | 8.67362e-19 / 2.84217e-14 / 0 / 2.84217e-14 | no; within unchanged tolerance |
| Grandi | 16 | 0 / 0 / 0 / 0 | yes |
| Fabbri | 24 | 0 / 0 / 0 / 0 | yes |
| BuenoOrovio | 16 | 0 / 0 / 0 / 0 | yes |

**Bueno scalar-reference distinction**

The first scalar-reference run (job 11187, preserved under `attempt3/`) fails on Bueno–Orovio at a threshold. This is an existing equation distinction: `BuenoOrovio_2008.H` calls sharp `heaviside(x)` (zero at x=0), while `BuenoOrovio_2008Batch.H` uses `0.5*(1+tanh(x/1e-4))` (one half at zero). The full/default batched evaluator is token-equivalent to the pre-change source. This optimization preserves that smoothing and does not establish unconditional scalar/batched model equivalence. The adapter evaluates the original scalar rate form with the existing batched smoothing independently of effective-tau/steady-state construction; it additionally compares the actual sharp scalar wherever every switch is exactly saturated. No tolerance was relaxed. Resolving sharp versus smoothed model semantics is a separate correctness decision, not a performance gain.

Earlier test-build attempts 11184/11186 found enum shadowing and a missing inline initializer symbol in the new adapter; both were corrected in test code and their logs retained. They are not passing-validation evidence. No failed attempt is included in timing.

**Kernel resources**

`cuobjdump --dump-resource-usage` records the original/full/reused kernels. The candidate full variants retain their original resource counts. Reuse does not uniformly lower registers or stack, so source expression counts do not establish occupancy or speedup.

| Model | Full → reused registers | Full → reused stack bytes |
|---|---:|---:|
| Courtemanche | 180 → 186 | 0 → 0 |
| PerisYague | 202 → 205 | 0 → 0 |
| Stewart | 242 → 220 | 0 → 0 |
| Gaur | 254 → 255 | 0 → 0 |
| Grandi | 254 → 255 | 256 → 272 |
| Fabbri | 255 → 255 | 0 → 0 |
| BuenoOrovio | 92 → 64 | 0 → 0 |

**Matched native measurements**

Slurm job 11190 uses ordinary shared-node allocation with 24 ranks, a private MPS service, one RTX 4000 Ada, 52,500 cells and the same solver executable. Both arms use 55 ms, 25 us outer timestep, four substeps, Godunov/Rush–Larsen, float64, identical output/probes and fusion disabled. Two 10 ms warmups precede three alternating-order retained pairs per fixture. No Nsight or detailed CUDA instrumentation is enabled. Loaded library paths are checked in every rank; seven dependent libraries are byte-identical. Each model has uniform constants; only Bueno adds native heterogeneous constants. Fabbri's mesh workload measures prescribed-voltage computation with internal clamp disabled, not a physiological validation of a sinoatrial/tissue experiment.

Ionic phase is the median across runs of each run's median-rank accumulated `cardiac::ionic.advance` time over the final 44 ms, including host work and waits. It is not a kernel-only duration. Full-run values are medians of solver wall time. Three pairs on one shared local GPU do not establish an HPC or universal average benefit.

| Model / fixture | Full solver baseline → candidate (s) | Whole-run reduction | Ionic phase baseline → candidate (s) | Ionic-phase reduction |
|---|---:|---:|---:|---:|
| Courtemanche / uniform | 21.937220 → 18.970450 | 13.52% | 6.347962 → 4.409748 | 30.53% |
| PerisYague / uniform | 19.195145 → 18.055521 | 5.94% | 4.843274 → 3.420905 | 29.37% |
| Stewart / uniform | 26.125490 → 22.302240 | 14.63% | 9.129270 → 6.411707 | 29.77% |
| Gaur / uniform | 23.750842 → 21.727322 | 8.52% | 7.522946 → 6.055151 | 19.51% |
| Grandi / uniform | 31.002641 → 26.891757 | 13.26% | 12.695752 → 10.133781 | 20.18% |
| Fabbri / uniform | 24.762388 → 22.739508 | 8.17% | 8.440646 → 6.603074 | 21.77% |
| BuenoOrovio / uniform | 15.154096 → 15.085985 | 0.45% | 1.350232 → 0.904565 | 33.01% |
| BuenoOrovio / heterogeneous | 15.968320 → 14.700959 | 7.94% | 1.355017 → 0.911944 | 32.70% |

Bueno's uniform timing is effectively neutral: its small median change and mixed pair directions do not establish acceleration. The reuse path is mathematically validated and adds no allocations or launches, but its benefit needs separate HPC/workload evidence; it is not grouped with the six clear local improvements.

Independent audits pass all 120 retained saved-snapshot pairs and 24 complete final-state pairs across eight fixtures. All saved arrays are within the unchanged strict tolerances; byte equality is recorded per model in the raw audits. Each model's exact pair ratios, outliers and phase measurements are retained. The historical TWorld/ToRORd two-case cumulative total is unchanged and is not combined by adding percentages.

**Remaining limits and follow-up**

The coefficient-reuse construction now covers all eleven eligible physiological models; Aliev and the manufactured wrapper have justified full-evaluation behavior. This completes reuse coverage, not proof of global physiological correctness. The Bueno sharp/smoothed distinction remains explicit. A separate source review identifies Stewart's original ICaL denominator at exactly +15 mV as an unguarded removable singularity; Gaur's exact-zero guards also do not provide the near-zero neighborhood treatment used by the newer GHK helper. These equations are unchanged in this rollout and these boundary neighborhoods are outside this suite's coverage. They need independent numerical-boundary reproduction/correction, without changing model semantics or counting correctness fixes as acceleration. Longer physiological trajectories and fixed-setting HPC measurements remain separate. Further optimization should be selected from measured remaining RHS/RL costs, including TWorld's repeated RL decays, rather than changing timestep counts or integration accuracy.

**Campaign helper rationale and provenance**

Every helper is external to the production tree. `audit_models.py` records the pre-change support dependency graph (not a complete scoped C++ parser); `eligibility-audit.json` retains expressions, mutable leaves, slots, exclusions and dispatch names. Manual source review and actual full-output regressions supplement that graph. `verify_tokens.py` inversely restores substitutions and proves the original expression/unrelated token stream for all seven headers plus the earlier-wrapper guard equivalence; the eight-entry Boolean truth table proves shared-guard equivalence. It does not prove every valid trajectory, so the executed checks and their limits remain necessary.

| Control | Reason |
|---|---|
| `apply_reuse.py` | Initial explicit per-root and per-wrapper edits driven by the preserved pre-change graph. |
| `refine_sources.py` | Preserve original expressions with consistent indentation; install the independent Bueno reference after recording the sharp/smoothed mismatch. |
| `make_adapters.py` | Produce separate enum-safe model adapters; final checked adapter sources and hashes are authoritative after documented binding/reference corrections. |
| `prepare.py`, `refresh_test_snapshot.py` | Freeze isolated source/dependencies and retain test-build attempts; no existing user work is staged. |
| `build-validate.slurm` | Build actual CUDA library/tests and run direct parity, sanitizers and existing regression suites under Slurm. |
| `check_source.py` | Check live and frozen source hashes before and after validation/timing. |
| `prepare_timing.py` | Instantiate separate model controls, true state counts, uniform/native fixtures and canonical library links. |
| `freeze_candidate.py` | Freeze tested library/binaries/source archive; verify dependent-library identity and capture original kernel resources before timing. |
| `run_mps.sh`, `timing.slurm` | Own only this campaign's benchmark lock/private MPS service and run the complete native matrix on allocated CPUs. |
| `<model>/campaign.py` for all seven rows above | Run discarded warmups and alternating paired native cases, check all-rank loaded libraries and strict cross-build parity, retain compressed exports. |
| `<model>/run_case.py` for all seven rows above | Use the true model/tissue selection and record exact fixtures/patch provenance; native heterogeneity is requested only for Bueno. |
| `<model>/verify_numerical.py` for all seven rows above | Independently verify saved-array bytes/tolerances, model state dimensions, physical/numerical controls and rank/library evidence; extract phase medians. |
| `summarize_validation.py`, `write_completion_report.py` | Assert pass markers and audit counts; produce reviewed correctness/timing summaries and this evidence without changing historical measurements. |

Baseline ionic SHA256 `2576f7327c38d57d1a50a4130696c8cbee49339205dcabeb5349d30768a4b351`; candidate `2ca35270b610a80104140e6bda2c83d96435687c97cf48b954b8b7e067537d86`. `manifest.json` records frozen source/control hashes and `candidate.patch` SHA256 `897f4e4319c3d7ecadd3d7ee9f1a34e39f48255a416705cb7580a622c0845e94`. The new test sources are included individually in the source manifest/archive, since an unstaged tracked diff alone does not contain newly created files. `validation-summary.json`, per-model `independent-numerical-audit.json`, `rhs-resources.json` and the final evidence manifest provide the detailed checks.
