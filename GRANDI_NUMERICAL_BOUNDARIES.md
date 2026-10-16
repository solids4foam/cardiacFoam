**Grandi finite-limit baseline correction — 16 October 2026**

Before completing the all-model coefficient-reuse rollout, job 11182 reproduces three independent preexisting singularities at checkpoint `10a148b2`: late-sodium alpha at -47.13 mV, calcium activation tau at -9 mV (ISO=0), and five GHK currents at zero voltage. Each fails separately on scalar, host batch and CUDA; all three CUDA counterexamples leave nonfinite states after an actual Rush–Larsen update. Matched backend parity cannot exclude a shared formula defect.

The correction uses analytic removable limits only near the problematic arguments (`abs(x)<1e-4`); every original far expression is retained. The shifted calcium threshold remains `V+3*ISO+9`, rather than hard-coding -9. No timestep, integrator, substep, precision or tolerance changes. The generic exponential ratio has limit one; alpha has limit 3.2 and calcium tau has limit `d_inf/0.21`. Existing stable GHK evaluation supplies the finite zero-voltage currents.

**Every changed file and its purpose**

| File | Justification |
|---|---|
| `src/ionicModels/Grandi/Grandi_2011.H` | Correct seven scalar expressions: late-sodium alpha, calcium tau, five GHK currents; preserve original far branches. |
| `src/ionicModels/GrandiBatched/Grandi_2011Batch.H` | Apply the same limits to the shared host/CUDA evaluator, without changing state updates or support layout. |
| `src/ionicModels/ionicModel/ionicNumerics.H` | Add the host/device `xOverExpm1` removable ratio for the two shifted channel expressions; existing GHK helper behavior remains unchanged. |
| `src/ionicModels/tests/IonicGhkBoundary/GhkBoundaryHarness.H` | Allow additional voltage samples through an optional argument; existing TNNP/Trovato tests keep their original samples and results. |
| `src/ionicModels/tests/GrandiBoundary/GrandiBoundary.C` | Independently check all seven expressions with long-double `expm1` references; compare complete scalar/host/CUDA rates/current, support and actual RL states at three boundary centers and nearby voltages. |
| `src/ionicModels/tests/GrandiBoundary/Make/files` | Register the isolated regression executable. |
| `src/ionicModels/tests/GrandiBoundary/Make/options` | Use the existing ionic, OpenFOAM and CUDA test dependencies. |
| `src/ionicModels/tests/GrandiBoundary/README.md` | Record invocation, diagnostic samples and limits. |
| `src/ionicModels/tests/README.md` | Expose the new regression alongside the existing GHK tests. |
| `OTHER_MODEL_VOLTAGE_REUSE_AUDIT.md` | Close the identified Grandi boundary concern with reproduced evidence before its optimization rollout. |
| `GRANDI_NUMERICAL_BOUNDARIES.md` | Record this separate correctness baseline, file rationale, proof and limitations. |

Job 11183 passes 2,232 configurations (248 per boundary/backend combination), zero-error memcheck/initcheck, the existing 1,872 TNNP/Trovato GHK configurations, 324 all-model lifecycle cases and 48 native heterogeneous-constant cases. Analytic checks use `2e-12*(1+abs(reference))`; direct implementation checks retain `1e-12*(1+abs(reference))`. All original boundary failures and successful correction logs are retained. These checks establish targeted finite limits and implementation parity, not exhaustive physiological validation or a performance improvement. Separate coefficient reuse must use this corrected baseline.

Evidence and exact source hashes: `/home/simao/cardiacFoam-runs/grandi-boundary-20261016`; frozen source/libraries/binaries and logs: `/mnt/backup/simao/cardiacFoam-runs/grandi-boundary-20261016`. Controls build isolated source under Slurm and leave existing libraries untouched.
