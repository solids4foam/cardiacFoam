# All-model numerical review — 16 October 2026

All **12 physiological models** have been reviewed in this workstream. The
manufactured wrapper is retained as a thirteenth regression model. Three models
need additional production corrections in this pass: Courtemanche, Fabbri and
Gaur. Other models retain their already tested equations. This completes the
identified switch/removable-limit work; it does not certify every possible
state, parameter choice or long physiological trajectory.

No timestep, substep count, method, precision, tolerance, backend architecture,
state/support layout, heterogeneity policy or sex-update behavior changes.
Static tissue and sex constants remain static during each run/evaluation.
Absence of native spatial heterogeneity in eight models remains intentional.
No active artificial Heaviside smoothing remains after Bueno's separate sharp
adoption. Intrinsic physiological thresholds and sigmoids remain.

## Per-model outcome

| Model | Production action in this pass | Current executable evidence |
| --- | --- | --- |
| Bueno–Orovio | None; sharp adoption already committed. | 80 sharp scalar/host/CUDA configurations, production integration bridge, fused Euler and heterogeneous lifecycle/residency checks. Earlier 52 pacing fixtures and two native adoption pairs remain valid; long strict state-parity limitation remains recorded. |
| Peris–Yague | None; its analytic gate-limit correction is already committed. | 3,504 independent boundary configurations plus reuse, lifecycle and residency regression checks. |
| Courtemanche | Correct seven removable gate-rate expressions in scalar and shared host/CUDA evaluator. | 3,480 new independent configurations; full/reused checks; corrected host/CUDA native parity and original/corrected characterization. |
| Fabbri | Replace voltage nudges and stabilize dL, sodium, funny-current and GHK removable ratios in scalar/shared evaluator. | 3,888 new independent configurations; full/reused checks including clamp transitions; corrected host/CUDA native parity and original/corrected characterization. |
| Gaur | Stabilize the late-sodium alpha neighborhood in scalar/shared evaluator. Earlier GHK corrections are unchanged. | 1,032 new late-sodium configurations and 1,080 established GHK configurations; reuse and native checks. |
| Grandi | No additional correction justified in this pass. | 2,232 established independent sodium/d-gate/GHK boundary configurations and reuse regression. |
| Stewart | No additional correction justified in this pass. | 1,080 established independent shifted-GHK configurations and reuse regression. |
| TNNP | No additional correction justified in this pass. | 1,248 established independent GHK configurations, dedicated full/reused regression and heterogeneous lifecycle/residency checks. |
| Trovato | No additional correction justified in this pass. | 624 established independent GHK configurations, dedicated full/reused and stimulus-ordering regressions. |
| ToRORd_dynCl | No production edit; explicitly test its established stable GHK terms. | 1,536 new independent GHK configurations, dedicated full/reused, stimulus-ordering and heterogeneous lifecycle/residency checks. |
| TWorld | No production edit; explicitly test established stable GHK terms. | 4,608 new independent GHK configurations across neutral/male/female and mixed native tissues; current RHS and earlier dedicated full/reused/fusion regressions against the candidate library. |
| Aliev–Panfilov | Retain full evaluation: its recovery tau depends on recovery state. | Eight explicit fallback/host/scalar/CUDA checks, plus lifecycle. No removable exponential singularity requiring this transformation was identified; this is not a finite-output promise for arbitrary invalid states. |

The manufactured model has no physiological channel set requiring a rate-limit
change. Its existing Euler/RL, empty/small/257-cell and lifecycle checks pass.
The complete lifecycle suite checks 324 API configurations; heterogeneous
residency checks 48 configurations and preserves static constants.

## Independent proof before changes

Parent commit: `5c84cde7a194672daefdf9dc35b45fdb42c2698d`.
Job 11221 reproduces nine failing model/backend combinations on the original
library: all three scalar/host/CUDA paths for Courtemanche, Fabbri and Gaur.
Examples:

| Original case | Actual | Independent expectation |
| --- | ---: | ---: |
| Courtemanche, next double below -47.13 mV, sodium m infinity | 0.3702539598 | 0.3553358694 |
| Gaur, same voltage, late-sodium alpha | 3.4133333333 | 3.2 |
| Fabbri, -41.8 mV, dL alpha | 0.07300039558 | 0.07300054118 |

The exact equality guards at -47.13 mV hide cancellation immediately beside
that value. Fabbri's voltage nudges produce the wrong limiting coefficient.
This is why exact-center finiteness and shared-backend parity are insufficient.

A separate original scalar family diagnostic checks the remaining changed
coefficient families individually, so the first failed assertion cannot hide
later ones. The same grid is rebuilt against matching corrected headers and
library. The expanded scalar grid records 117 Courtemanche, 223 Fabbri and
57 Gaur coefficient discrepancies on original equations, and zero on the
corrected equations. Original/corrected outputs and matched-source builds are
archived. These diagnostic counts
are coefficient discrepancies, not physiological failures or parity passes.

## Production changes and invariant checks

Six production headers change, two per affected model. Existing `xOverExpm1`
is reused close to each dimensionless singularity, at absolute argument below
1e-4. No helper implementation or threshold is changed.

- Courtemanche: sodium m alpha, xr alpha/beta, xs alpha/beta, calcium d tau and
  release w tau. Far expressions remain; near-center tau formulas retain their
  voltage dependence rather than substituting a constant.
- Fabbri: dL alpha/beta use the actual effective voltage and analytic ratios;
  adVm/bdVm no longer perturb voltage. Sodium and funny-current ratios and the
  calcium-channel GHK prefactors retain their analytic voltage dependence near
  zero. Existing effective-voltage clamp, calcium floors, minimum funny-current
  tau and far-branch overflow protection remain. Internal voltage-clamp reuse
  bypass is unchanged.
- Gaur: late-sodium alpha uses the analytic removable ratio near -47.13 mV.
  Existing rate forms, gate support mapping, current and calcium terms remain.

An inverse source proof restores all 36 original RHS assignments and removes
only the newly added helper includes, recovering every original byte in the
six headers. All unrelated production bytes are preserved. No CUDA translation
unit or wrapper is edited: each uses the shared evaluator.

## Test scope and results

`RemainingGateLimits` passes **8,400** scalar/host/CUDA configurations. References
use long-double expm1 and separate tanh identities; they do not use production
helpers or a truncated series. Coverage includes exact centers, adjacent
doubles, tiny offsets, series boundaries, 1/257 cells, resting/varied states,
solved/prescribed voltage, complete rates/support/current, null support and
actual CUDA Rush–Larsen advances. Memcheck/initcheck report zero errors.

`EstablishedGhkLimits` adds **6,144** configurations for unchanged TWorld and
ToRORd call sites, including the six channel driving forces, ToRORd background
sodium/calcium, native tissue mixtures and all three TWorld sex presets.
Gate-to-support mapping follows the actual support enums, independently of
kernel macro order. ToRORd checks null support; TWorld's evaluator requires a
valid current/support buffer, so its rates-only specialization is tested with
scratch support, matching its production calling contract.

The existing independent analytic tolerance stays
`2e-12*(1+abs(reference))`; direct backend tolerance stays
`1e-12*(1+abs(reference))`. Neither is widened. All-model full/reused checks,
dedicated TNNP/ToRORd/Trovato/TWorld regressions, lifecycle, heterogeneous
residency, previous GHK/Grandi/Peris/Stewart/Gaur boundary tests, Bueno sharp and
Euler fusion, and stimulus ordering pass against the candidate library.

## Native numerical checks

Nine runs, three per changed model: original CUDA, corrected CUDA and corrected
host. Controls are fixed at 52,500 cells, 24 bound ranks, 55 ms,
Godunov/Rush–Larsen, 25-us outer step, four ionic substeps and fusion off.
Every rank's loaded library is verified; CUDA runs retain concurrent MPS-client
evidence. Saved arrays are finite and checked against their export hashes.
Original/corrected CUDA native inputs have identical hashes.

| Model | Maximum corrected host/CUDA Vm difference (mV) | Maximum original/corrected CUDA Vm difference (mV) | Native parity |
| --- | ---: | ---: | --- |
| Courtemanche | 4.754e-13 | 1.916e-12 | Pass |
| Fabbri | 1.111e-13 | 1.111e-13 | Pass |
| Gaur | 6.282e-12 | 2.221e-13 | Pass |

Native parity uses the existing field/state tolerances and is not advertised
as bitwise equality. All five snapshots and final states are compared per
corrected host/CUDA pair; original/corrected activation masks agree. Full
per-state, current, activation and probe metrics are retained. Ordinary native
cases do not replace exact/neighborhood tests, nor establish a long pacing or
physiological acceptance budget. Single-run wall times make no acceleration
claim, and these numerical fixes are not added to earlier performance savings.

## Provenance and rejected attempts

Baseline library SHA256:
`f7e166abb7277830f7dc935e9e3a283b9dbb4c0fd104bbbc5a2c83e0787319c1`.
Candidate library SHA256:
`bff6824c979d07041c369af71dcabc4637ac783459185ade27f81f149cf093be`.
Slurm: 11221 original nine-backend proof; 11224 accepted build/regressions;
11225 nine native runs; 11229 accepted established-model checks. Scalar family
diagnostics 11228/11230/11231 and their submitted controls are also archived;
11231 supplies the accepted matched-source expanded comparison.

Raw evidence, frozen source patches, individual source hashes and controls:
`/home/simao/cardiacFoam-runs/all-model-final-limits-20261016`.
Durable archive:
`/mnt/backup/simao/cardiacFoam-runs/all-model-final-limits-20261016`.
`all-model-source-inventory.json` identifies all 24 physiological scalar/shared
headers; the manufactured regression is identified separately.

Setup/source-application failures are retained and excluded. The edit parser
first matched a generated local initialization; it was restricted to actual
assignments. Its inverse-proof restoration was then scoped to each LHS.
Build 11222 failed before simulation on a missing direct Fabbri helper include.
Supplemental build 11226 used an algebraic name for a model constant. Test 11227
passed unsupported null support to TWorld; GDB confirms the access in that
specialization, and the adapter now supplies its required current buffer.
Production calling code is unchanged. The family probe is rebuilt for each
source/library variant because Gaur's scalar body is header-defined. No result
from these rejected attempts is counted as a passing regression. A final blank-line
whitespace cleanup in the Courtemanche test preserves every source token and
line count; its original source/manifest and before/after hashes are retained
in `post-validation-formatting/`.

## Per-file justification

| File | Reason |
| --- | --- |
| `src/ionicModels/Courtemanche/Courtemanche_1998.H` | Correct independently reproduced scalar gate-ratio cancellation and inaccurate limiting neighborhoods. |
| `src/ionicModels/CourtemancheBatched/Courtemanche_1998Batch.H` | Apply the same seven corrections to shared host/CUDA math, retaining support/reuse contracts. |
| `src/ionicModels/Fabbri/Fabbri_2017.H` | Remove scalar voltage nudges and correct independently tested dL/sodium/funny/GHK coefficient neighborhoods. |
| `src/ionicModels/FabbriBatched/Fabbri_2017Batch.H` | Apply identical local corrections to shared host/CUDA math without changing clamp or reuse policy. |
| `src/ionicModels/Gaur/Gaur_2021.H` | Correct independently reproduced late-sodium alpha cancellation beside -47.13 mV. |
| `src/ionicModels/GaurBatched/Gaur_2021Batch.H` | Preserve the same analytic rate and support in shared host/CUDA. |
| `src/ionicModels/tests/RemainingGateLimits/RemainingGateLimits.C` | Aggregate all three independent model/backend results without hiding later model failures. |
| `src/ionicModels/tests/RemainingGateLimits/Reference.H` | Share independent long-double references and explicit center/neighbor/series-boundary sampling. |
| `src/ionicModels/tests/RemainingGateLimits/CourtemancheLimits.C` | Bind actual scalar/shared/CUDA and RL paths to independent gate references. |
| `src/ionicModels/tests/RemainingGateLimits/FabbriLimits.C` | Independently check all corrected Fabbri coefficient families and real stepping. |
| `src/ionicModels/tests/RemainingGateLimits/GaurLimits.C` | Independently check late-sodium alpha, infinity and tau in all backends. |
| `src/ionicModels/tests/RemainingGateLimits/Make/files` | Register only the new regression and isolated model translation units. |
| `src/ionicModels/tests/RemainingGateLimits/Make/options` | Use existing candidate-library/CUDA build conventions. |
| `src/ionicModels/tests/RemainingGateLimits/README.md` | Document reproduction, unchanged tolerances and scope. |
| `src/ionicModels/tests/EstablishedGhkLimits/EstablishedGhkLimits.C` | Aggregate unchanged-model independent GHK checks. |
| `src/ionicModels/tests/EstablishedGhkLimits/TWorldLimits.C` | Validate six GHK terms, all sex presets, native tissues and supported RHS/RL/current-buffer paths. |
| `src/ionicModels/tests/EstablishedGhkLimits/ToRORd_dynClLimits.C` | Validate eight GHK terms, native tissue mixtures and actual RHS/RL paths. |
| `src/ionicModels/tests/EstablishedGhkLimits/Make/files` | Register the two-model supplemental regression. |
| `src/ionicModels/tests/EstablishedGhkLimits/Make/options` | Link actual selected model library and CUDA runtime using existing conventions. |
| `src/ionicModels/tests/EstablishedGhkLimits/README.md` | Record scope and TWorld's explicit current/support-buffer contract. |
| `src/ionicModels/tests/README.md` | Make the remaining-limit review discoverable. |
| `OTHER_MODEL_SWITCH_AND_LIMIT_AUDIT.md` | Link completion of its earlier open numerical findings and retain historical evidence. |
| `ALL_MODEL_NUMERICAL_REVIEW.md` | Record all 12 dispositions, independent proof, changes, validation, limitations and this ledger. |

## Practical conclusion and limits

All 12 physiological models are covered by the targeted audit and appropriate
executable regressions; only demonstrated local defects require edits. All
identified switch/removable-exponential-limit findings in this review are
addressed. This does not establish arbitrary-parameter validity, long pacing
convergence, absolute physiological accuracy or an HPC performance result.
Bueno's previously reported long sharp endocardial/blended host/CUDA state
discrepancy is still outside a universal 1e-12 trajectory-parity claim; it is
not hidden by these local checks. Future work should use explicit physiological
protocols and observables rather than assume local backend parity proves them.
