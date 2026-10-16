# Remaining-model switch and numerical-limit audit

The [completed all-model review](ALL_MODEL_NUMERICAL_REVIEW.md) addresses the
Fabbri/Courtemanche findings below and the newly exposed Gaur late-sodium
neighborhood. This earlier audit and its open-item descriptions are retained
as historical evidence; the linked report gives the current disposition of
all 12 models.

After [adopting the original sharp Bueno switches](BUENO_SHARP_IMPLEMENTATION.md),
all 12 physiological model pairs were scanned and their scalar/shared evaluator
call sites inspected. There are no remaining active `smoothHeaviside` or
`bo_smoothHeaviside` calls. Bueno's three intrinsic tanh terms occur in both its
original scalar and shared evaluators and remain. The generic `gpuMath.H`
helper has no active model call sites; its inclusion by the Bueno wrapper does
not execute smoothing. Physiological sigmoids and model-specific piecewise
conditions are not interchangeable with the removed numerical regularization.

This is a source audit and focused numerical study, **not** proof that every
model is correct over every state or that all long trajectories satisfy strict
host/CUDA state parity.

| Model | Outcome / next relevant check |
| --- | --- |
| Bueno–Orovio | Sharp adoption committed separately; 52 paced fixtures and native uniform/heterogeneous adoption checks match the accepted sharp experiment exactly. Long sharp endocardial/blended state-parity limitation remains documented. |
| Aliev–Panfilov | No analogous Heaviside smoothing. Recovery-state-dependent tau justifies retaining full evaluation; eight fallback checks pass. |
| Courtemanche | Original threshold/limit branches are present in scalar and batch. Six exact-center probes pass for finite rates and d tau; this is not an independent audit of every gate or nearby cancellation error. |
| Peris–Yague | Independent probes reproduce three nonfinite rate centers and the incorrect -5-mV d-tau limit on all backends. Corrected and tested in [its dedicated report](PERISYAGUE_NUMERICAL_BOUNDARIES.md). |
| Fabbri | Shared voltage nudges at -41.8/-6.8/-1.8 mV cause measurable dL-tau errors against analytic limits. Nine diagnostic findings across the three backends remain an open correction target. Existing voltage clamp and calcium floor are shared scalar/model policies, not a CUDA-only Heaviside change. |
| Gaur | No analogous smoothing. Corrected zero-voltage GHK neighborhoods pass the existing independent boundary regression. |
| Grandi | No analogous smoothing. Corrected sodium/d-gate/GHK boundaries pass the existing independent regression. |
| Stewart | No analogous smoothing. Shifted GHK limit at 15 mV passes the independent corrected regression. |
| TNNP | No analogous smoothing. Existing voltage/calcium gate conditions remain; GHK finite-limit checks pass. |
| ToRORd_dynCl | No analogous smoothing. Native voltage-dependent gates and established finite-limit helpers remain; lifecycle coverage is retained. |
| Trovato | No analogous smoothing. GHK and independently corrected stimulus ordering regressions pass. |
| TWorld | No analogous smoothing. Native voltage gates and established finite-limit helpers remain; lifecycle and all three sex-preset residency checks pass. |

The manufactured wrapper is a verification model, with no physiological channel
set requiring switch conversion. Native spatial heterogeneity belongs to Bueno,
TNNP, ToRORd and TWorld. Its absence elsewhere is intentional and not a gap.

## Executed follow-up diagnostic

Slurm job 11210 calls the actual scalar evaluator, host-batched evaluator and
production CUDA RHS for Peris–Yague, Courtemanche and Fabbri. References use
long-double expm1/tanh identities, not the production helpers. It reports 21
findings, **not a test pass**: 12 Peris findings and nine Fabbri findings. The
Peris failures are separately reproduced and corrected. At Fabbri's three exact
dL rate centers, original tau errors are approximately 5.18e-7, 3.29e-7 and
1.73e-8 ms, respectively. These values establish local coefficient errors;
no APD, propagation or runtime effect is inferred from them.

Controls and raw source hashes:
`/home/simao/cardiacFoam-runs/other-model-switch-audit-20261016`.
`source-audit.json` identifies all 24 scalar/shared headers and their hashes;
`scan_sources.py` records the call-site search. `probe/` contains the full
reproducer, and `probe.log` retains all 51 model/voltage/backend records.
Peris's pending correction is explicitly identified in that source snapshot;
other production headers remain the Bueno-adoption version. The diagnostic
exit status means the diagnostic ran to completion; it does not mean its
reported findings were accepted as accurate equations.

## Remaining work

Fabbri's voltage-nudge limits are the next independently justified correction.
Expand neighborhood/branch tests before changing those equations. Extend
Courtemanche's checks beyond exact centers, where finite scalar/batch parity
alone cannot exclude shared cancellation or constant-window approximation.
Keep long-trajectory state parity and physiological conditioning separate from
local RHS tests. No blanket sharp conversion is justified in the other models.
