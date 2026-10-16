# Peris–Yague: independent gate-limit correction

The follow-up to [Bueno's sharp adoption](BUENO_SHARP_IMPLEMENTATION.md)
reproduces a shared numerical defect in Peris–Yague, then corrects scalar and
shared host/CUDA equations together. This is not a replacement of physiological
thresholds or a performance change. Timesteps, substeps, methods, precision,
tolerances, storage and backend policies are unchanged.

## Original evidence

Slurm diagnostic 11210, using the committed Bueno-sharp library with original
Peris equations, observes the following in **scalar, host-batched and actual
production CUDA RHS**:

| Voltage (mV) | Original result | Mathematical requirement |
| --- | --- | --- |
| -14.1 | Nonfinite xr rate | Finite alpha-xr limit |
| 3.3328 | Nonfinite xr rate | Finite beta-xr limit |
| 18.80816 | Nonfinite xs rate | Finite alpha/beta-xs limits |
| -5 | Calcium d tau = 1 ms | Analytic tau = 2.2893772893772894 ms |

A separate permanent regression, job 11212, reproduces the incorrect -5-mV
limit on all three backends against an independent long-double reference.
Parity between accelerated backends alone would miss these shared defects.
Rush–Larsen does not repair a nonfinite RHS or an incorrect coefficient.

## Narrow correction

Only the scalar `PerisYague_2022.H` and shared host/device
`PerisYague_2022Batch.H` change in production. Seven rate expressions per file
use the existing `xOverExpm1` helper only when the corresponding dimensionless
argument has absolute value below 1e-4:

- Sodium m alpha, including the neighborhood of -47.13 mV.
- Potassium xr alpha and beta at -14.1 and 3.3328 mV.
- Potassium xs alpha and beta at 18.80816 mV, using their respective scales.
- Calcium d tau at -5 mV.
- Release w tau at 7.9 mV.

The d-tau and w-tau formulas use sums of removable ratios, preserving their
voltage dependence through the limiting region rather than assigning a flat
constant or perturbing voltage. The existing helper and its series threshold
are unchanged. The prior complete expressions remain the far branches; this
also preserves ordinary-voltage arithmetic. Old flat-limit branches inside
those retained expressions are unreachable outside the new limiting region.
An inverse source proof restores all 14 original RHS assignments and removes
the two helper includes, recovering every original byte from parent `fa57faee`.
No physiological piecewise condition, stimulus term or reuse guard changes.

## References and tests

The permanent test uses long-double expm1 ratios and a separate tanh identity
for d tau. It does not call the production helper or use its truncated series.
It checks tau/infinity coefficients, complete rates, support, current and real
CUDA Rush–Larsen advancement at six centers, adjacent doubles, offsets from
1e-14 to 1e-6 mV and both sides of each series boundary. Cases include 1/257
cells, solved/prescribed voltage, resting/varied gates and calcium, and null
support. Peris–Yague has no native spatial heterogeneity feature.

Job 11214 passes:

- 1,168 configurations per backend, **3,504 total**, at unchanged analytic
  `2e-12*(1+abs(reference))` and backend `1e-12*(1+abs(reference))` tolerances.
- Memcheck and initcheck of the boundary suite, zero errors.
- All-model reuse 120 configurations and eight Aliev fallback checks.
- Lifecycle 324 and heterogeneous-residency 48 checks.
- Bueno sharp 80 direct cases/production bridge and fused Euler regressions.
- Earlier GHK 1,872, Grandi 2,232, Stewart/Gaur 2,160 and stimulus ordering
  144 host/144 CUDA checks.

Native job 11220 completes three 52,500-cell, 24-rank, 55-ms runs: original
CUDA, corrected CUDA and corrected host. Godunov/Rush–Larsen, 25-us outer step,
four ionic substeps and fusion off remain fixed. Corrected host/CUDA pass the
existing native field/state tolerances at all five snapshots and final states;
this is tolerance parity, not bitwise equality. Maximum Vm error is
1.09e-12 mV, activation error 1.04e-17 s and maximum final
per-state error 4.26e-14 in the respective state units.

Original/corrected CUDA characterization retains identical native input hashes.
Maximum snapshot Vm difference is 4.146e-13 mV, with no activation-mask
mismatches. The corrected exact-center behavior is covered by the independent
boundary tests; ordinary tissue propagation does not substitute for those
cases. All 24 loaded library paths are verified per run, and CUDA ranks have
concurrent MPS-client evidence. Case exports, probes, hashes and per-state
metrics are retained. Single-run wall times are not an acceleration claim.

No broad physiological accuracy budget or acceleration gain is inferred.
The corrected limit deliberately changes the old erroneous -5-mV behavior.
Long pacing and steady-state physiological certification remain separate.

## Provenance and setup failures

Parent commit: `fa57faee1aa66fbd6064f2cda1d1fefdecf3fe8d`.
Original library: `9af916d74cc47b37cef3e76790d738f4b8fc2d2019c7bd5be50ece069264320f`.
Corrected library: `f7e166abb7277830f7dc935e9e3a283b9dbb4c0fd104bbbc5a2c83e0787319c1`.
Controls, exact replacements, source hashes, logs and diagnostics:
`/home/simao/cardiacFoam-runs/perisyague-boundaries-20261016`.
Durable archive:
`/mnt/backup/simao/cardiacFoam-runs/perisyague-boundaries-20261016`.
The original wider diagnostic is retained under
`/home/simao/cardiacFoam-runs/other-model-switch-audit-20261016`.

Rejected setup attempts are retained and excluded from accepted results.
The first harness reversed two release support slots; correcting its host
reference order yields the independent three-backend failure proof in 11212.
Incomplete test staging caused immediate cancellation of 11213. Native 11215
stopped at argument parsing because the copied external runner registered the
wrong model; 11216 stopped on the empty archive directory left by that attempt.
Neither started a simulation. The accepted native attempt uses a registered
Peris model and job-specific output/archive directories. Production source and
numerical controls are unchanged across those native setup corrections.

## Per-file justification

| File | Reason |
| --- | --- |
| `src/ionicModels/PerisYague/PerisYague_2022.H` | Correct independently reproduced scalar limits and near-center cancellation in seven local assignments. |
| `src/ionicModels/PerisYagueBatched/PerisYague_2022Batch.H` | Apply the identical analytic limits to the evaluator shared by host, full CUDA and reused CUDA while retaining support/reuse contracts. |
| `src/ionicModels/tests/PerisYagueBoundary/PerisYagueBoundary.C` | Independent scalar/host/production-CUDA limit references and full RHS/support/RL checks, with correct support ordering. |
| `src/ionicModels/tests/PerisYagueBoundary/Make/files` | Register only the new focused regression executable. |
| `src/ionicModels/tests/PerisYagueBoundary/Make/options` | Use existing CUDA-enabled build/link conventions and selected candidate library. |
| `src/ionicModels/tests/PerisYagueBoundary/README.md` | Document invocation, coverage, tolerances and limits of evidence. |
| `src/ionicModels/tests/README.md` | Make the focused regression discoverable. |
| `PERISYAGUE_NUMERICAL_BOUNDARIES.md` | Record original proof, correction, validation, failures and this ledger. |
| `OTHER_MODEL_SWITCH_AND_LIMIT_AUDIT.md` | Separate the all-model switch audit from individually reproduced numerical defects and unfinished follow-ups. |
