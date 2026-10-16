**Other-model voltage-support reuse audit — 11 October 2026**

**16 October follow-up:** ToRORd reuse has since been implemented and checked
(`de0d7684`); TNNP reuse also passes its direct, sanitizer, regression and
matched native checks; see [TNNP_FIXED_VOLTAGE_REUSE.md](TNNP_FIXED_VOLTAGE_REUSE.md).
A new Luna audit, reviewed
against the source, covers all nine remaining physiological models and the
manufactured wrapper. The historical slot inventory below remains useful;
the refreshed inventory here counts **complete eligible gate pairs**, including
constant taus, rather than distinct expressions or expensive computations.

Trovato has subsequently passed its [36-root implementation and matched native
checks](TROVATO_FIXED_VOLTAGE_REUSE.md), leaving eight physiological models from
this inventory without a reuse rollout. Its row is retained to document the
eligibility decision and exclusions; the inventory is not an implementation
claim for the other models.

| Audited model | Eligible pairs / dispatched pairs | Required exclusions or restriction |
|---|---:|---|
| Trovato | 28 / 30 | Keep both RyR release pairs fresh. ICaL `nca` is outside this RL set and remains fresh. |
| Fabbri | 16 / 17 | Exclude calcium-dependent `fCa`; conservatively disable reuse during internal voltage clamp. |
| Grandi | 13 / 15 | Exclude both calcium-buffer pairs; late-sodium `ml` retains alpha/beta work under its original rate equation. |
| Courtemanche | 12 / 15 | Exclude `fCa` and release `u/v`; release `w` is voltage-only. |
| Stewart | 12 / 13 | Exclude calcium-dependent `fCass`. |
| Gaur | 12 / 15 | Exclude `fca` and both release pairs; `aa` retains alpha/beta work under its original rate equation. |
| PerisYague | 11 / 15 | Exclude `fCa`, `qCa`, release `u/v`; release `w` is voltage-only. |
| Bueno–Orovio | 3 / 3 | Small RHS; measurement must justify added support loads. |
| Aliev–Panfilov | 0 / 1 | Recovery tau depends on evolving recovery state. Its cheap voltage-only steady state alone is not a reusable pair. |

Trovato's dense subset is now implemented and validated. Its calcium-related gate names do not
imply calcium-dependent coefficients: `fcaf/fcafp/fcas/jca` use the voltage-only
`fss` steady state; current multipliers and `nca` still depend on evolving
calcium/CaMK/gate states. Fabbri's usual spontaneously integrated voltage would
bypass fixed-voltage reuse. For all candidates, preserve the full rate/current
contract, first-full evaluation, per-outer-step refresh and solved/predicted
voltage/Euler bypass. Pair counts alone do not predict speedup. Shared roots,
constant taus and alpha/beta consumers reduce the useful substitution count.

The Grandi concern has now been [independently reproduced and corrected](GRANDI_NUMERICAL_BOUNDARIES.md),
including late sodium at -47.13 mV, calcium activation at its shifted threshold
and GHK currents at zero, on scalar/host/CUDA paths. Its reuse rollout must
use that corrected baseline. The manufactured wrapper has
no physiological gate-pair set to target. No further model implementations
are changed by this audit. Detailed Luna notes are archived under
`/home/simao/cardiacFoam-runs/tnnp-voltage-reuse-20261016/other-model-coefficient-audit.md`.

**Original 11 October audit follows; implementation status is historical.**

Read-only source audit at `64b483493ed11045a22a43d9d6fcf6cdee91d80d`. TWorld's committed change is specific to its batch evaluator, CUDA kernels and wrapper dispatch. The common ionic backend owns the support buffers, but does not automatically cache model equations. None of the other eleven physiological models currently implements this within-update reuse. This report identifies candidates; it does not establish their correctness or speedup through execution.

The applicable invariant is the voltage actually used by each RHS, rather than merely the voltage passed into `solveODE`. Each audited CUDA wrapper imports prescribed voltage once, then executes `nSubsteps()` RHS/advance pairs and a final RHS/current evaluation. A voltage predictor updates voltage each substep, and solved-voltage integration evolves it. The TWorld guard—prescribed voltage, no predictor, Rush–Larsen—therefore applies to most models, with an additional Fabbri clamp exception below. First evaluation of every outer update must remain full. Static per-cell constants may participate in a cached expression because each cell's table remains unchanged within that update, and the next outer update refreshes the coefficients.

A small dependency graph collected every local assignment and followed each existing support output transitively to state loads. Mutable generated algebraics were included, rather than treating their initial `0.0` declarations as their definitions. Time references, support assignments, update equations and exceptional branches were then inspected in the source. Counts below are support **slots**, not independent computations, exponential counts or measured kernel costs. They distinguish mathematical eligibility from substitutions that actually avoid calculation while preserving the original full rate equations.

| Priority | Model | Voltage-dependent support slots / total support | Surgical useful scope | Important exclusions |
|---|---|---:|---|---|
| 1 | ToRORd_dynCl | 45 / 53 | Sodium, late sodium, Ito, ICaL voltage gates and IKs. 35 distinct root variables, roughly 29 worthwhile substitutions after retaining aliases/scalings. | Four release outputs and current remain fresh. Three constant taus need no cache load. |
| 2 | TNNP | 20 / 21 | All ten stored voltage-gate tau/inf pairs. 20 root variables; `h_inf` and `j_inf` have identical formulas. | Calcium-dependent `fCa` and `g` derivatives are outside these support pairs and remain fresh; current remains fresh. |
| 3 | Trovato | 53 / 61 | Voltage gates for ICaT, IK1, IKr, IKs, sodium, If, Ito and ICaL; 44 distinct support root expressions. | Four release outputs and current remain fresh; three constant taus are cheap. |
| 4 | Courtemanche | 24 / 31 | tau/inf for m, h, j, d, f, oa, oi, ua, ui, xr, xs and release w. | Calcium-dependent fCa inf, release u/v coefficients and current remain fresh. Two constant taus are cheap. |
| 4 | PerisYague | 22 / 31 | tau/inf for m, h, j, xr, xs, ua, uif, uis, d, f and release w. | Calcium-dependent fCa inf, qCa inf, release u/v coefficients and current remain fresh. Three constant taus are cheap. |
| 4 | Stewart | 24 / 27 | All stored gate tau/inf pairs except fCass. | fCass tau/inf depend on subspace calcium; current remains fresh. |
| 4 | Gaur | 23 / 31 | 21 slots are useful without rewriting rates: sodium/late sodium, ICaL d/ff/fs, IKr and IKs. Shared aliases should retain their original calculation order. | Both aa support slots are voltage-only but do not eliminate the alpha/beta evaluation needed by the original rate. Calcium/CaMK-dependent fca and release outputs, current and constant hl tau remain fresh. |
| 4 | Grandi | 25 / 31 | 23 slots are useful without rewriting rates: all voltage-gate pairs except late-sodium ml. | ml alpha/beta must still refresh under the original rate expression. Four calcium-dependent fCaB outputs, current and constant late-sodium hl tau remain fresh. |
| 5 | Bueno–Orovio | 6 / 7 | All three stored gate tau/inf pairs are functions of fixed normalized voltage U and static constants. | Current depends on evolving v/w/s. Small RHS and extra loads mean native benefit is uncertain. |
| 6 | Fabbri | 32 / 35, conditionally | All voltage-gate outputs except fCa, **only with internal voltage clamp disabled**. 31 distinct root expressions. | Effective voltage may change with time despite fixed mesh voltage. fCa tau/inf depend on subspace calcium; current remains fresh. Normal spontaneous solved-voltage use would bypass this optimization. |
| 7 | Aliev–Panfilov | 1 / 3 | Only recovery steady state, a cheap voltage polynomial. | Recovery tau depends on evolving recovery_r through epsilon. Current remains fresh. A load may cost more than the polynomial. Defer unless measurement justifies it. |

Only Bueno–Orovio, TNNP, ToRORd_dynCl and TWorld natively implement heterogeneous constants. The absence of this feature in other models is intentional and does not create a parity gap. No new tissue or sex logic is proposed.

**Why ToRORd_dynCl first**

Its coefficients closely match the successful TWorld pattern and it has more eligible expensive expressions than TNNP: double-exponential d steady state, sodium branch expressions, several two-exponential time constants, and heterogeneous Ito modifiers. Its full release/current evaluation still depends on concentrations and CaMK; these terms must not be reused. ToRORd's existing IKr Markov state rates also remain freshly calculated even though some transition coefficients are voltage-only: those coefficients are not represented in the existing gate-support layout, so caching them would require a separate design and is outside this surgical change.

The approximately 29 proposed cached root variables are `a_ass`, `a_assp`, `a_dss`, `a_fss`, `a_hLss`, `a_hLssp`, `a_hss`, `a_hssp`, `a_iss`, `a_jcass`, `a_mLss`, `a_mss`, `a_ta`, `a_td`, `a_tfcaf`, `a_tfcas`, `a_tff`, `a_tfs`, `a_th`, `a_tiF`, `a_tiFp`, `a_tiS`, `a_tiSp`, `a_tj`, `a_tm`, `a_tmL`, `a_txs1`, `a_txs2` and `a_xs1ss`. Each maps directly to an existing support slot. Preserve original expressions for `a_fcass=a_fss`, `a_jss=a_hss`, `a_tfcafp=2.5*a_tfcaf`, `a_tffp=2.5*a_tff`, `a_tjp=1.46*a_tj` and `a_xs2ss=a_xs1ss`. Loading both `a_tiFp` and `a_tiSp` avoids their shared expensive develop/recover modifiers. `a_tm` and `a_tmL` are identical formulas but should retain their respective slot mappings initially; compiler common-subexpression elimination is not assumed.

TNNP has a smaller and simpler implementation surface and an existing direct GPU fusion test. It is a good second candidate, or a fallback pilot if the ToRORd test target takes longer to establish. Neither source-expression count nor TWorld's runtime gain predicts a ToRORd/TNNP speedup. Retain an implementation only after matched native timing and parity.

**Exceptions that prevent a blanket transformation**

Fabbri computes `alg_AV_V_clamp` from model time and then selects it when `AC_clamp_mode >= 1.0` (batch header lines 273–283). A holding/test transition can occur between substeps even if `membrane_V` is prescribed and unchanged. The initial candidate should bypass reuse whenever clamp mode is active, rather than introducing transition bookkeeping. With the clamp disabled, the effective voltage's existing ±500 mV bounds are functions of fixed input voltage and do not invalidate reuse. Tests must cross both holding/test boundaries with the clamp enabled and require the full-evaluation path.

Gaur's aa derivative is `alpha_aa*(1-aa)-beta_aa*aa` (line 494). Its stored outputs are only `1/(alpha_aa+beta_aa)` and `alpha_aa/(alpha_aa+beta_aa)`. Grandi's late-sodium ml uses the same rate form (line 467). Reconstructing alpha/beta from support, or rewriting these rates as `(inf-state)/tau`, changes floating arithmetic and breaks the full-output contract even if the mathematical equation is equivalent. Those pairs should stay fully calculated in the first implementation. All other proposed substitutions read the exact quantity that the full evaluator originally writes, while leaving the original rates intact.

Cheap constants, aliases and scalings do not justify extra global support loads by themselves. Null-support calls must continue to work in the full-evaluation variant; a reused variant must require a valid previously populated support array. Partial GPU blocks need the existing bounds check. No cache lifetime should extend beyond one outer update, so state imports, voltage changes and constant reconfiguration refresh through the mandatory first full evaluation.

**Implementation and validation gates**

Use a compile-time default-full variant in each selected batch header and CUDA RHS kernel. The wrapper selects reuse only after its first full evaluation and for the endpoint current when the model-specific guard holds. Keep every rate/support output populated, public launcher signatures available, all current extraction behavior intact, and existing state/support layouts unchanged. There is no reason to alter common backend ownership or interfaces for this work.

ToRORd has separate RHS/RL kernels and current extraction; it has no existing fused RHS/RL path. TNNP and Bueno–Orovio have fused **Euler** paths, which remain full under the RL-only guard. The remaining models also use separate RHS/RL kernels. Do not add new fusion merely to roll out reuse. Host scalar/default batch evaluation should remain full and serve as a reference. Courtemanche, ToRORd and Bueno–Orovio invoke their batch evaluator from CPU hot-path methods, so their default instantiation must remain the original behavior.

Existing `IonicLifecycle` covers 324 model API cases including both integrators, prescribed/solved voltage, voltage prediction, empty/one/257 cells, imports and restart. `HeterogeneousConstants` covers 48 cases including TNNP/ToRORd region reconfiguration and resident constants. These are important regression gates but do not expose every intermediate rate/support output. TNNP's direct test is currently Euler/fusion parity, not within-update RL reuse parity. ToRORd currently has no dedicated direct GPU RHS parity target. Add a meaningful direct test for the selected model, following the TWorld reuse test's structure:

- Compare full/reused states, all rates and all support outputs after every RHS and RL substep, then endpoint current, for multiple outer updates.
- Include 0/1/257-cell handling at the production API, varied activated states, physiological voltage ranges and relevant branch boundaries. ToRORd should cover −40 mV, 0 mV and its 31.4978 mV d-gate branch; TNNP should cover −40 mV and the −60 mV fCa/g freeze condition while changing calcium.
- Exercise uniform and native heterogeneous constants, blended tissue parameters, voltage changes and constant/state replacement between updates. Check stimulus onset/offset independently because time and stimulus are not reused.
- Verify Euler, solved-voltage and predictor paths bypass reuse; require existing scalar/host parity, lifecycle and heterogeneous suites. Run CUDA memcheck/initcheck.
- Record compiler registers/stack before and after. TWorld improved native runtime despite larger stack usage; this is not a license to assume every other model will improve.
- Freeze source, libraries and loaded paths; keep timestep/substeps/precision/device/ranks fixed; compare alternating-order native paired runs with all states/current exports and retained outliers. A faster isolated RHS is insufficient if the coupled workload regresses.

**Source locations**

All paths are relative to the repository. Header line numbers identify the evaluator and support assignment block; wrapper line numbers identify the CUDA substep loop. CUDA launch implementation is in the corresponding `*Batched_cuda.cu`.

| Model | Batch header (evaluator; support) | Wrapper loop |
|---|---|---|
| ToRORd_dynCl | `src/ionicModels/ToRORd_dynClBatched/ToRORd_dynCl_2020Batch.H:96`; `:706` | `src/ionicModels/ToRORd_dynClBatched/ToRORd_dynClBatched.C:366` |
| TNNP | `src/ionicModels/TNNPBatched/TNNP_2004Batch.H:63`; `:370` | `src/ionicModels/TNNPBatched/TNNPBatched.C:325` |
| Trovato | `src/ionicModels/TrovatoBatched/Trovato_2020Batch.H:102`; `:777` | `src/ionicModels/TrovatoBatched/TrovatoBatched.C:396` |
| Courtemanche | `src/ionicModels/CourtemancheBatched/Courtemanche_1998Batch.H:72`; `:350` | `src/ionicModels/CourtemancheBatched/CourtemancheBatched.C:454` |
| PerisYague | `src/ionicModels/PerisYagueBatched/PerisYague_2022Batch.H:72`; `:372` | `src/ionicModels/PerisYagueBatched/PerisYagueBatched.C:425` |
| Stewart | `src/ionicModels/StewartBatched/Stewart_2009Batch.H:70`; `:350` | `src/ionicModels/StewartBatched/StewartBatched.C:395` |
| Gaur | `src/ionicModels/GaurBatched/Gaur_2021Batch.H:81`; `:503` | `src/ionicModels/GaurBatched/GaurBatched.C:324` |
| Grandi | `src/ionicModels/GrandiBatched/Grandi_2011Batch.H:72`; `:595` | `src/ionicModels/GrandiBatched/GrandiBatched.C:397` |
| Bueno–Orovio | `src/ionicModels/BuenoOrovioBatched/BuenoOrovio_2008Batch.H:60`; `:181` | `src/ionicModels/BuenoOrovioBatched/BuenoOrovioBatched.C:339` |
| Fabbri | `src/ionicModels/FabbriBatched/Fabbri_2017Batch.H:76`; `:465` | `src/ionicModels/FabbriBatched/FabbriBatched.C:395` |
| Aliev–Panfilov | `src/ionicModels/AlievPanfilovBatched/AlievPanfilov_1996Batch.H:44`; `:89` | `src/ionicModels/AlievPanfilovBatched/AlievPanfilovBatched.C:339` |

No production code, numerical settings, existing work in progress, build outputs or GPU jobs were changed by this audit. Dependency helper outputs were written only under `/tmp`.

**Independent reference finding during the ToRORd pilot**

The pilot's scalar-reference test exposed a preexisting intrinsic-stimulus ordering defect in scalar Courtemanche, ToRORd-dynCl and Trovato, and in Trovato's batch/CUDA evaluator. This is separate from coefficient reuse. Original host tests reproduce all three missing potassium-rate contributions, and an independent original-CUDA analytic test reproduces Trovato's shared defect. The correction is committed as `0f6dea0e`, with 144 host/144 CUDA analytic cases, zero memcheck/initcheck errors, 324 lifecycle and 48 heterogeneous cases passing. See [the correctness evidence](IONIC_STIMULUS_ORDERING.md). The ToRORd reuse campaign restarts from that corrected baseline; its first attempt is excluded. Matched backend parity alone cannot rule out shared equation-evaluation defects.
