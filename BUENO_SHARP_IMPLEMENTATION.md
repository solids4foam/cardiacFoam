# Bueno–Orovio: adopt the original sharp switch

The host-batched and CUDA evaluators now use the scalar model's original
`x > 0` convention, including H(0) = H(-0) = 0. This is the authorized production
adoption following [the controlled experiment](BUENO_SWITCH_COMPARISON.md).
It changes the model equations near the former width-1e-4 smoothing region;
it is not advertised as an accuracy-preserving optimization of that smoothed
model. No timestep, substep count, integrator, precision or tolerance changes.

## Surgical production change

Only `src/ionicModels/BuenoOrovioBatched/BuenoOrovio_2008Batch.H` changes in
production. `bo_heaviside` is a host/device comparison with no width parameter;
all five switch calls use it. The intrinsic tanh terms remain model equations.
Full and reused RHS, separate CUDA stepping and fused Euler include this same
header. No wrapper, backend, launcher, memory layout, support layout, cache
policy, heterogeneity or sex handling changes. The original scalar evaluator
already uses the sharp convention and needs no edit.

## Validation and provenance

Frozen parent: `f76df4c9ea475725491f8146b7ff7faa802ae12a`.
Candidate library SHA256:
`9af916d74cc47b37cef3e76790d738f4b8fc2d2019c7bd5be50ece069264320f`.
Reference is the previously tested **experimental sharp** library
`236e08cfe4d8918263372f2131ba6d1bd366bc176a0c668ee7732a085a90ba6c`,
not the historical smooth production library.

Build/test controls, exact patch, source hashes and raw results:
`/home/simao/cardiacFoam-runs/bueno-sharp-adoption-20261016`.
Durable evidence:
`/mnt/backup/simao/cardiacFoam-runs/bueno-sharp-adoption-20261016`.
All builds and GPU tests use Slurm; unrelated worktree files are verified
against their previously saved hashes and excluded from this commit.

Job 11208 passes:

- 80 sharp scalar/host/CUDA configurations, exact/adjacent thresholds, signed
  zero, all three tissues, constant blends and mixed cells, Euler/Rush–Larsen,
  solved/prescribed voltage, full/reused RHS and null support. The original
  scalar evaluator is called directly. Maximum scalar rate error: 2.776e-17.
- The 6,400-step, four-tissue production/persistent integration bridge.
- All 52 repeated-pacing/S1S2/Euler cell protocols. Voltage, current, final states
  and resting-excitation brackets are **bitwise equal** to the accepted sharp
  experiment, including the rapid-pacing counterexample.
- All-model reuse: 120 configurations plus eight Aliev fallback checks. Bueno's
  16 configurations have exact full/reused rates, support, states and current;
  its reference now calls the original scalar model unconditionally.
- Four fused/separate Euler configurations, 100 advances each, including
  heterogeneous cells, prescribed/solved voltage and restart roundtrip.
- Bueno memcheck and initcheck: zero errors.
- Existing lifecycle 324, heterogeneous residency 48, GHK 1,872, Grandi boundary
  2,232, Stewart/Gaur boundary 2,160 and stimulus ordering 144 host/144 CUDA cases.

Job 11209 passes two matched native pairs, uniform and heterogeneous tissue:
52,500 cells, 24 bound ranks, 55 ms, 25-us outer step, four ionic substeps,
Godunov/Rush–Larsen, fusion off. All five snapshots per pair, saved fields and
final state arrays are bitwise equal to the accepted experimental sharp
library. Actual loaded ionic library paths are verified in every rank, with
concurrent MPS client evidence retained. Numerical settings and input hashes
match; these are parity checks, not a new timing campaign.

These checks adopt the already characterized sharp equations; they do not
repeat or extend the prior performance claim. The earlier large pacing change
relative to smooth is intentional. The prior long sharp endocardial/blended
host/CUDA state discrepancy is still documented in the comparison: this change
does not resolve or hide it, and no tolerance is widened. Strict local/backend
checks must not be described as strict parity over every long trajectory.

## Per-file justification

| File | Reason |
| --- | --- |
| `src/ionicModels/BuenoOrovioBatched/BuenoOrovio_2008Batch.H` | The only production edit: replace artificial switch smoothing with the original exact convention in the evaluator shared by host and every CUDA path. Rename the helper and remove its obsolete width argument. |
| `src/ionicModels/tests/AllModelVoltageReuse/BuenoOrovioReuse.C` | Delete the adapted smoothed scalar equations and conditional scalar check; use the actual original scalar evaluator for every sample. |
| `src/ionicModels/tests/AllModelVoltageReuse/README.md` | Record unconditional sharp scalar reference coverage rather than the historical smoothing exception. |
| `src/ionicModels/tests/BuenoSwitchStudy/BuenoSwitchStudy.C` | Check the new production helper while retaining the independent rate-form and actual scalar references. |
| `src/ionicModels/tests/BuenoSwitchStudy/Make/options` | Default the test to sharp so an ordinary build checks the production equations; retain explicit macro selection for archived experimental builds. |
| `src/ionicModels/tests/BuenoSwitchStudy/README.md` | Explain the new default and how historical smooth reproduction requires its archived source/library. |
| `BUENO_SWITCH_COMPARISON.md` | Mark the comparison as historical and link this production adoption so its unchanged-default statements cannot misdescribe current code. |
| `BUENO_SHARP_IMPLEMENTATION.md` | Record the authorized behavior change, all validation, remaining limitations and this file ledger. |
