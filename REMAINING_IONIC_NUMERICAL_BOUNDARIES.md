**Stewart/Gaur finite GHK limits — 16 October 2026**

This is a separate correctness follow-up to the [complete coefficient-reuse rollout](ALL_MODEL_FIXED_VOLTAGE_REUSE.md). Its baseline is the frozen checked all-model optimization library, SHA256 `2ca35270b610a80104140e6bda2c83d96435687c97cf48b954b8b7e067537d86`. None of its corrections contributes to the preceding acceleration percentages. Timestep/substeps, model parameters, integration method, precision, tolerances, state/support layout and ownership remain unchanged.

**Problem and correction**

Stewart's calcium-current GHK term uses shifted voltage `W=V-15`. At +15 mV its original numerator and denominator vanish. The finite driving-force limit is `2*F*(0.25*Ca_ss-Ca_o)`, multiplied by the original permeability and gates. Even a zero activation factor cannot rescue `0*NaN`; Rush–Larsen also cannot repair nonfinite current/concentration rates supplied by an earlier RHS.

Gaur already supplies the correct value at exactly zero voltage. Its five original GHK expressions nevertheless divide `x` by `exp(x)-1` immediately beside zero: cancellation/underflow can produce zero denominator or large relative error. This affects calcium-channel calcium/sodium/potassium driving forces and background calcium/sodium currents. It is a neighborhood problem, so another exact-equality special case is insufficient.

All six terms use the existing `ghkDrivingForce` helper only where `abs(z*V*F/(R*T)) < 1e-4`, using Stewart's shifted voltage. The helper evaluates the analytic removable limit/series and `expm1` concentration difference. Every original far-branch expression is retained verbatim in each source assignment. An inverse source proof restores all twelve scalar/batch assignments and compares unrelated tokens. The helper itself is unchanged. No gate equation or model switching semantics is altered.

**Each changed file and its justification**

| File | Reason |
|---|---|
| `src/ionicModels/Stewart/Stewart_2009.H` | Guard the single scalar shifted GHK current and use its analytic finite limit while retaining the original far expression. |
| `src/ionicModels/StewartBatched/Stewart_2009Batch.H` | Apply the same guarded current to the shared host/CUDA evaluator; all coefficient reuse and dynamic state equations remain intact. |
| `src/ionicModels/Gaur/Gaur_2021.H` | Guard five scalar GHK terms throughout the small-voltage neighborhood, preserving exact-zero semantics and original far expressions. |
| `src/ionicModels/GaurBatched/Gaur_2021Batch.H` | Apply matching five guards to the shared host/CUDA evaluator, including full and fixed-voltage reused variants. |
| `src/ionicModels/tests/AllModelVoltageReuse/StewartReuse.C` | Add exactly +15 mV to the evolving-state full/reused regression rather than checking only the full evaluator at the new boundary. |
| `src/ionicModels/tests/AllModelVoltageReuse/GaurReuse.C` | Add signed 1e-14 mV samples to the evolving-state full/reused regression, where an exact-zero guard cannot suffice. |
| `src/ionicModels/tests/RemainingIonicBoundaries/RemainingIonicBoundaries.C` | Attempt all model/backend groups and preserve every failure, then return a clear combined result. |
| `src/ionicModels/tests/RemainingIonicBoundaries/StewartBoundary.C` | Bind the real scalar/batch/CUDA equations, complete support, real RL advancement and independent shifted GHK reference with finite activated gates. |
| `src/ionicModels/tests/RemainingIonicBoundaries/GaurBoundary.C` | Bind real scalar/batch/CUDA equations and independent long-double references for all five GHK terms, checking full rates/support/current/states. |
| `src/ionicModels/tests/RemainingIonicBoundaries/Make/files` | Register three test translation units and the focused executable. |
| `src/ionicModels/tests/RemainingIonicBoundaries/Make/options` | Reuse existing OpenFOAM/ionic/CUDA linking; add no production dependency. |
| `src/ionicModels/tests/RemainingIonicBoundaries/README.md` | Specify configurations, unchanged tolerances, original failure proof and invocation. |
| `src/ionicModels/tests/README.md` | Make the new numerical-boundary regression discoverable. |
| `ALL_MODEL_FIXED_VOLTAGE_REUSE.md` | Link the completed follow-up while preserving its frozen optimization source and timing claims. |
| `OTHER_MODEL_VOLTAGE_REUSE_AUDIT.md` | Update boundary follow-up status; retain historical audit evidence and the Bueno semantics limitation. |
| `IONIC_GPU_CORE_CUMULATIVE.md` | Update remaining numerical work without modifying historical measured reductions. |
| `REMAINING_IONIC_NUMERICAL_BOUNDARIES.md` | Record exact rationale, independent evidence, separation from optimization and validation limits. |

**Validation contract**

The original library must fail Stewart/Gaur on scalar, host-batched and CUDA paths, and the corrected source must pass those same unchanged reference checks. The shared harness uses independent long-double `expm1` references, tolerance `2e-12*(1+abs(reference))`, and complete backend comparisons at `1e-12*(1+abs(reference))`. Each model/backend checks 360 configurations: 1/257 cells, solved/prescribed voltage, resting/varied gates and calcium, adjacent/tiny signed voltages, ordinary values and both valence-dependent series boundaries (2,160 total). CUDA performs an actual RL advance before finiteness/comparison checks. The updated full/reused suite checks another 120 evolving-state configurations and eight Aliev fallback cases.

Slurm is used for builds and GPU execution. Memcheck/initcheck and existing all-model lifecycle, heterogeneous-constant, earlier numerical-boundary and stimulus-ordering suites remain regression gates. A separate single matched native pair for each changed model at the existing 52,500-cell/24-rank/55 ms settings checks coupled numerical parity only; it is not acceleration evidence. Broader physiological trajectories and HPC measurements remain distinct. The existing Bueno sharp scalar versus smoothed batched distinction is unchanged and still prevents claiming universal scalar/batched equation equivalence.

**External control-file rationale**

`prepare_adapters.py` creates isolated enum-safe boundary adapters from actual launcher/gate declarations. `stage_baseline.py` freezes the unchanged checked optimization source/library and adds only independent test sources. `baseline.slurm` builds and requires six original model/backend failures before any correction. `apply_limits.py` makes twelve explicit guarded substitutions, proves original/unrelated token preservation, adds the targeted reuse fixtures and copies tests. `stage_candidate.py` asserts that exactly four production headers changed, then freezes source/dependencies/patch hashes. `build-validate.slurm` builds the actual CUDA candidate and runs regression/sanitizer gates; `check_source.py` checks live/frozen source hashes. `freeze_candidate.py` freezes the tested library/binaries. `prepare_native_checks.py` creates Stewart/Gaur native-check controls using the established exact-input and loaded-library/parity verification; each model's `campaign.py`, `run_case.py`, `verify_numerical.py` records real native execution and independently checks exported arrays. `run_mps.sh`/`native-checks.slurm` own only the private service/lock and Slurm allocation. `write_report.py` assembles the evidence without changing the optimization timing aggregate.

Controls/logs: `/home/simao/cardiacFoam-runs/remaining-numerical-boundaries-20261016`; durable frozen source, libraries, binaries and compressed native exports: `/mnt/backup/simao/cardiacFoam-runs/remaining-numerical-boundaries-20261016`.

**Executed results**

Original-failure proof is job 11194, corrected validation is 11195, and native coupled checks are 11196. The superseded first diagnostic attempt (11193) exposed a test-oracle error: Gaur's support enum puts `aa` before the two release pairs, although its CUDA gate calls list `aa` last. The host RL reference is corrected to support-slot order; its complete source is frozen and all original model/backend groups are rerun before correction. Job 11194 records actual nonfinite scalar values, host rates and CUDA RL states for both models, not a reference-order mismatch. The earlier attempt is retained under `attempt1/` and excluded from accepted failure proof.


The frozen original reproduces all six model/backend failures. Corrected scalar/host/CUDA passes all 2,160 boundary configurations, including complete rates/current/support and actual CUDA RL states. Updated full/reused evaluation passes all 120 configurations plus eight Aliev checks. Memcheck and initcheck each report zero errors. Existing TNNP/Trovato GHK (1,872), Grandi (2,232), all-model lifecycle (324), native heterogeneity (48) and stimulus-ordering (144 host + 144 CUDA) regressions pass. The two native checks pass all ten saved snapshot pairs and both complete final-state pairs under unchanged strict tolerances, with each rank's actual loaded library path verified. Raw differences and case metadata are retained; no speedup is attributed to these correctness changes.

Candidate ionic SHA256 `12e4fdd35828956e265637fc3465baef498584d91fec37c66f0017d3c62cedc6`. `source-preservation-proof.json` records the twelve original expressions and inverse token proof; `manifest.json` records the baseline, frozen patch and exact source files. Final accepted commit/source archive and evidence hashes are recorded in `completion.json` and `evidence-manifest.json`.
