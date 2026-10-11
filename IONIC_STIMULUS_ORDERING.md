**Intrinsic-stimulus ordering correction — 11 October 2026**

Independent scalar-reference testing for the proposed ToRORd voltage-coefficient reuse exposed a preexisting ordering defect. Courtemanche, ToRORd-dynCl and Trovato scalar evaluators read the stimulus algebraic when calculating a potassium-concentration derivative, then assign its current value afterward. Their original scalar ODE derivatives allocate zero algebraic scratch each call, so the potassium stimulus contribution is omitted. Reused scratch can instead introduce a previous value. Trovato's batch/CUDA evaluator similarly initializes its local stimulus to zero, uses it for Ksl, then updates it before calculating voltage.

Courtemanche and ToRORd batched host/CUDA integration already use fresh stimulus; their scalar paths are affected. Trovato's scalar, batched host and CUDA paths are affected. TWorld and the other eight physiological models were inspected and do not have this premature stimulus read.

The correction moves the scalar stimulus assignment before its concentration-rate consumer in three headers, and initializes Trovato's batch stimulus from the current time before its consumers. Token comparison confirms every other formula is unchanged. No timestep, substep count, integrator, buffer layout, public interface, tissue or sex behavior changes. The ToRORd performance patch is excluded from this correctness-only build and commit.

For fixed states, switching intrinsic stimulus from zero to `I` must change exactly these potassium derivatives:

| Model | State | Required rate change |
|---|---|---|
| Courtemanche | potassium_Ki | `−I * Cm / (V_i * F)` |
| ToRORd-dynCl | Ki | `−I * Acap / (F * vmyo)` |
| Trovato | Ksl | `−I * cm * Acap / (F * vsl)` |

The solved-voltage derivative changes by `−I`; prescribed-voltage derivative remains zero. Ionic current and other derivatives do not change when the states are held fixed. These expectations independently test the stimulus contribution, rather than treating agreement between implementations as proof of correctness.

**Baseline reproduction**

The original source at `64b483493ed11045a22a43d9d6fcf6cdee91d80d` fails the new host test in all three models. At the first active-pulse sample, the observed potassium-rate changes are zero; required changes are 0.00015165529300043888 (Courtemanche), 0.00012304148576473747 (ToRORd) and 0.00034956960145634744 (Trovato), in each model's derivative units.

The original CUDA library is tested separately using `--cuda-only`, so its analytic concentration check does not depend on the already failing scalar path. Courtemanche and ToRORd pass all 48 CUDA cases each. Trovato fails at the first active pulse: its Ksl rate change is zero rather than 0.00034956960145634744. This directly demonstrates the shared GPU defect. Scalar Courtemanche/Trovato functions are library exports, so merely compiling test code against corrected headers while loading the old library does not supply a corrected scalar reference. That excluded workflow attempt is retained explicitly; the revised workflow uses the real corrected library.

**Fixed-source validation**

The fixed candidate passes 48 host and 48 CUDA cases per model: 144 host and 144 CUDA cases across the three models. Memcheck and initcheck each report zero errors. Existing production suites pass 324 lifecycle cases and 48 heterogeneous-constant cases. The source patch and every tested file hash match the committed implementation; seven dependent shared libraries remain byte-identical between baseline and candidate. Slurm jobs 10870 (baseline reproduction and fixed build/host checks) and 10871 (old-CUDA counterexample, fixed CUDA, sanitizers, lifecycle/reconfiguration) complete with their required pass markers.

The regression target uses separate model translation units because their global state/constant enums collide. Its shared harness covers 1/257 cells, prescribed/solved voltage, two S1 pulses and one S2 pulse, exact and adjacent floating-point onset/offset samples, zero/stale/NaN stimulus scratch, independent potassium/voltage deltas, unaffected current/other rates/support and full scalar/host/CUDA comparison. It performs no state advance and changes no integration settings. The ordinary lifecycle and heterogeneous suites remain regression gates; they previously used zero intrinsic stimulus and therefore did not expose this defect. Even active-stimulus host/CUDA parity could miss Trovato's shared error.

This corrects a demonstrated evaluator-ordering defect, not every possible physiological or numerical issue. It does not invalidate the previous TWorld reuse measurements. The next performance campaign must use the corrected baseline and retain independent scalar-reference checks.

Evidence: `/home/simao/cardiacFoam-runs/ionic-stimulus-ordering-v2-20261011` and `/mnt/backup/simao/cardiacFoam-runs/ionic-stimulus-ordering-v2-20261011`. Excluded first ToRORd attempt: `/home/simao/cardiacFoam-runs/torord-voltage-reuse-20261011/EXCLUDED_ATTEMPT.json`. Correctness source patch SHA256: `16c659beed4e426686c341c24cda1df08b1a65f76135f796a38a03e66b8b357c`. Baseline ionic library SHA256: `800fb5cf1f52582ea5bc14b39d354e0574380e29b9c537d6f1f114bd262083ba`; corrected candidate: `f5e79090a16817700c38da7d8d61127b743861a94aa749824a9deac1e76f3d4d`.
