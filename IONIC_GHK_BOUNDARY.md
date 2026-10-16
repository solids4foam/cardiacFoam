**TNNP and Trovato zero-voltage correction — 16 October 2026**

Rush–Larsen integrates selected gate equations after the model evaluates its currents and derivatives. It cannot repair a nonfinite current already produced by a GHK expression. At exactly zero voltage, the original expressions evaluate zero divided by zero, although their mathematical limits are finite. Near zero, direct subtraction in `exp(x)-1` also loses precision.

The defect is reproduced from checkpoint `662a77ba` using the frozen, validated ionic library from `de0d7684`. Both models fail independently on scalar, host-batched and CUDA paths. In the CUDA counterexample, an actual Rush–Larsen step leaves state index 3 nonfinite: intracellular calcium in TNNP and subsarcolemmal sodium in Trovato. These are new runtime counterexamples; the previous normal-trajectory parity results did not establish boundary correctness.

The correction touches four production headers: TNNP scalar/batch and Trovato scalar/batch. TNNP's calcium current is corrected in both scalar entry points and the shared host/CUDA batch evaluator. Trovato's calcium-channel potassium/calcium/sodium driving forces and its calcium/sodium background currents are corrected in scalar and shared host/CUDA evaluators. Each affected expression uses the existing `Foam::ghkDrivingForce` helper when `abs(z*V*F/(R*T)) < 1e-4`. Outside that interval, its original expression is retained. This dimensionless numerical threshold does not alter voltage, timesteps, model parameters or solver tolerances.

The helper already used by TWorld and ToRORd evaluates the analytic finite limit, with `expm1` and a local series near zero. The independent reference instead evaluates the GHK expression in long double using `x/expm1(x)`, with its exact limit at zero. No integration method, substep count, precision, backend interface, storage layout, heterogeneity or sex behavior changes. A token audit confirms all 13 original far-from-zero expressions and every unrelated production token are unchanged, apart from the helper includes and comments. No CUDA launcher or gate-update kernel is modified.

The corrected source passes:

- **1,872 boundary configurations:** 416 TNNP and 208 Trovato cases on each of scalar, host batch and CUDA. Coverage includes signed zero, tiny signed voltages, adjacent doubles around both valence switches, normal voltages, 1/257 cells, prescribed/solved voltage, resting/activated gates, varied concentrations and TNNP native heterogeneous tissues. Checks include analytic current/driving forces, full rates/current, null-support rates, full CUDA support and finite/parity-checked Rush–Larsen states.
- **CUDA memcheck and initcheck:** zero errors, each exercising all 624 CUDA boundary configurations.
- **Existing regressions:** 324 all-model lifecycle cases, 48 native-heterogeneity cases, 144 host plus 144 CUDA stimulus-ordering cases, 16 ToRORd fixed-voltage reuse cases, and the independent shared-helper limit test.

Analytic boundary checks use `2e-12*(1+abs(reference))`; direct implementation comparisons retain `1e-12*(1+abs(reference))`. Existing regression tolerances are unchanged. These checks establish the targeted correction and regression parity, not exhaustive physiological validation, sustained zero-voltage trajectory stability, convergence or a performance gain. The previously reported performance measurements remain measurements of `de0d7684`; this correctness build is not a new timing campaign.

Slurm job **11152** reproduces the original defect. Job **11156** rebuilds the final baseline test, repeats all six original failures, builds the correction and completes all corrected checks. Both jobs finish `COMPLETED`, exit `0:0`; validation runtime is 1 minute 17 seconds. The test and corrected library are built in an isolated RAM checkout; all seven dependent shared libraries remain identical to the baseline.

Baseline ionic SHA256: `77e8e2e7feabc8c1c7f7634ac2bbcdd069f382a4d3167262a056b4c1dc1afa76`. Corrected ionic SHA256: `08061bab812cf131002ab346faffea3a697f5f13ef60f3fcc3bc42e0d0151ec9`. Source hashes, the preserved failing baseline, pass logs and formula audit are under `/home/simao/cardiacFoam-runs/ionic-ghk-boundary-20261016`, with frozen libraries, binaries and source in `/mnt/backup/simao/cardiacFoam-runs/ionic-ghk-boundary-20261016`.

The next optimization candidate remains TNNP voltage-gate coefficient reuse, followed by separately justified model-specific work. This correction closes the identified TNNP/Trovato zero-voltage gap before that rollout.
