# Ionic GPU implementation status — 16 October 2026

Production code checkpoint: `afe65be4`. All twelve physiological models have
the common batched backend and CUDA lifecycle. The identified coefficient-reuse,
switch-consistency and removable-limit changes are implemented and checked.
This document reconciles completed work; historical campaign reports retain
their own tested revisions and measurements.

| Construction | Completed behavior |
| --- | --- |
| Common backend | Shared backend selection, buffer ownership, synchronization, state replacement and restart handling for all twelve models, plus the manufactured regression wrapper. |
| Static constants | Bueno, TNNP, ToRORd and TWorld retain their native heterogeneous constants on the GPU. Tissue and sex configuration do not update during an ordinary run. The other eight models intentionally have uniform parameters. |
| Fixed-voltage coefficient reuse | Implemented for all eleven eligible models. Each outer solve starts with a full evaluation; reuse requires prescribed voltage, Rush–Larsen and no pending predictor. Dynamic coefficients remain fresh. Fabbri's internal clamp forces full evaluation. |
| Required full evaluation | Aliev–Panfilov's recovery time constant depends on evolving state, so its full evaluation is intentional. The manufactured wrapper has no physiological channel set to cache. |
| Numerical corrections | Removable exponential ratios are evaluated at their analytic limits and stable neighborhoods in the affected scalar/shared host/CUDA equations. Independent references check the corrections. |

The twelve models are Aliev–Panfilov, Bueno–Orovio, Courtemanche, Fabbri, Gaur,
Grandi, Peris–Yague, Stewart, TNNP, ToRORd_dynCl, Trovato and TWorld.

There was **one sharp-Heaviside adoption**, in Bueno (`fa57faee`). Its five
batched/CUDA switches now match the original scalar convention, including
H(0) = 0. Intrinsic physiological tanh terms remain. The later Peris correction
(`5c84cde7`) and Courtemanche/Fabbri/Gaur corrections (`afe65be4`) stabilize rate
ratios; they do not change Heavisides. Bueno's production and single-cell test
sources are unchanged between its sharp adoption and `afe65be4`.

**Parity was already checked.** The common-backend campaign passed 324 lifecycle
and 48 heterogeneous configurations, dispatch/fallback checks, sanitizers and
30 cross-build coupled pairs. Those coupled pairs cover eleven myocardial
models and native heterogeneous fixtures; Fabbri is covered through its model
API rather than a myocardial slab. The coefficient-reuse rollout passed direct
scalar/host/CUDA and full/reused checks, with separate native paired results.
Subsequent corrections reran the affected regressions. The final numerical
checkpoint passed 14,544 new independent boundary configurations, the existing
regressions, zero-error CUDA memcheck/initcheck and nine native runs for the
three newly corrected models. These are defined comparisons on recorded
fixtures, rather than a claim of bitwise equality for every possible trajectory.

**The sharp single-cell ODE protocols were also already checked.** At production
adoption, all 52 repeated-pacing, S1S2 and Euler protocols matched the accepted
sharp experiment bitwise in sampled voltage, current, final states and
excitation brackets. The suite covers three tissues and a constant blend.
Its long cell kernel calls the production evaluator; a separate 6,400-step
bridge checks it against actual production RHS/advance launchers. The earlier
study also checked eight-beat BCL-300 traces using separate production launches.
Final-library replay job **11275** completed successfully: all 52 protocols
again reproduce the adopted sharp results bitwise, including 3,804,852 voltage
samples, the corresponding currents, 208 final-state values and eight bracket
endpoints. The 80 direct configurations and production bridge also pass.
The loaded final library is verified, with SHA256
`bff6824c979d07041c369af71dcabc4637ac783459185ade27f81f149cf093be`.
Inputs and dt = 0.00625 ms are unchanged. Raw results and reproduction controls
are in `/home/simao/cardiacFoam-runs/ionic-final-single-cell-recheck-20261016`,
with a durable copy under `/mnt/backup/simao/cardiacFoam-runs/`.

The previously characterized long Bueno host/CUDA difference remains explicit:
maximum state error 5.691e-8, voltage difference 2.397e-6 mV and APD90 difference
1.254e-6 ms in the endocardial replay, with matching capture sequences. This
does not pass a universal 1e-12 whole-trajectory state criterion. It is an
already measured qualification, not a missing parity campaign or evidence by
itself of another implementation defect. No tolerance is changed or discrepancy
removed from the record.

**Code-only performance was already measured at fixed settings.** The direct
two-model cumulative campaign measured 21.38% less whole-run time for TWorld
and 15.77% for ToRORd, or 18.94% for one run of each measured fixture. The later
reuse rollout measured 5.94–14.63% less whole-run time across its six larger
newly covered models. Bueno's uniform reuse result was effectively neutral.
These are separate, frozen campaign comparisons; their percentages cannot be
added or presented as an all-model final-build average. Sharp-versus-smooth
Bueno timings are excluded from code-only savings because the equations differ.

For this implementation task, the final-library single-cell replay and this
consolidated description close the requested work. No additional all-model
parity programme or new timing campaign is required by the identified changes.
Real-HPC acceleration measurements remain the user's planned later step.
Optional profiling or new physiological questions would be separate work.
Production timesteps, substeps, methods, precision and tolerances are unchanged.

Evidence: [common backend](IONIC_GPU_COMMON_BACKEND.md),
[complete reuse rollout](ALL_MODEL_FIXED_VOLTAGE_REUSE.md),
[sharp adoption](BUENO_SHARP_IMPLEMENTATION.md),
[sharp/smooth ODE results](BUENO_SWITCH_COMPARISON.md),
[final all-model numerical checks](ALL_MODEL_NUMERICAL_REVIEW.md), and
[measured cumulative gains](IONIC_GPU_CORE_CUMULATIVE.md).

This reconciliation and the final-library replay change documentation and
evidence only. No production or test source is edited. Existing unrelated
worktree changes remain untouched.
