# GPU electrophysiology branch guide — 16 October 2026

For the connected methods, preserved ODE research/tools and tables of measured
gains, read [the parent guide](GPU_ELECTROPHYSIOLOGY_README.md) first.

Start here for branch `GPU-electrophysiology-characterization`. It was created
on 4 October from `fa49cfa9`, the active-tension-characterization branch tip.
**The batched models and CUDA kernels already existed at that starting point.**
This branch profiles, repairs, optimizes and tests them; it did not introduce
all GPU support from scratch. Active tension/electromechanics are inherited
work and receive no production changes in this branch.

At the reviewed documentation checkpoint `be6492f3`, the branch has 109 commits:
27 touch production files and 82 contain tests, benchmark infrastructure,
analysis or documentation without production edits. Relative to `fa49cfa9`,
65 production/build files and 131 test files differ, and 53 top-level reports
were added or modified. Commit count therefore greatly exceeds the number of
implementation changes. The complete inventory and commit ledger are retained
in `/home/simao/cardiacFoam-runs/ionic-branch-reconciliation-20261016`.

The work developed in the following stages. Correctness fixes and optimization
overlap in time, so these rows group the purpose rather than imply separate
nonoverlapping experiments.

| Stage | What was done and why | Result / principal commits |
| --- | --- | --- |
| Establish what takes time | Add ionic/diffusion timing scopes and controlled host/CUDA, mesh and MPI-rank benchmarks. Inspect all-client GPU timelines and CPU affinity. | CPU diffusion and GPU-client scheduling can limit whole-run speed. More MPI clients, smaller launch counts or shorter copy times do not automatically make a run faster. `44593ca6`, `863eeddc`, `2b444c52`, `1c8d66d6`. |
| Optimize existing kernels | Fuse Euler RHS/advance operations in TNNP, TWorld and optionally Bueno; reduce intermediate TWorld support writes and state lifetimes; replace fixed integer powers in Gaur/TWorld with multiplication. Add optional TWorld Rush–Larsen fusion. | Tested code paths, with separate resident and coupled measurements. TWorld RL fusion remains off by default because its 0.83% measured wall-time reduction was small and mixed across pairs. `837e6ac0`, `178086cf`, `46f4ff48`, `d6df1255`, `d1a0d20c`, `7951f9ab`, `5c298213`, `72d8cea0`. |
| Study numerical settings separately | Freeze a build, compare timestep/substeps/integrators and assess propagation activation/conduction velocity against a refined reference. | 95 candidate configurations: 39 accepted, 31 above the error criterion, 25 nonfinite. This supplies a benchmark operating point; its timing gains are not code-only acceleration. `84f66ed3` through `a3be7ccf`. |
| Repair and generalize backend behavior | Fix host/device state ownership and invalidation, numerical boundaries, Fabbri prediction and rate diagnostics; keep unchanged constants resident; centralize repeated backend lifecycle logic. | All twelve physiological models and the manufactured wrapper use the shared lifecycle. Static heterogeneity is resident for the four models that define it. API, heterogeneous, sanitizer and coupled regressions pass. `e1925640`, `3c2cfc36`, `dde468a2`, `9db21d2f`, `e63c29b8`. |
| Avoid repeated coefficient calculations | Compute voltage-only gate coefficients once per eligible fixed-voltage solve and reuse them within its substeps; preserve fresh state-dependent terms. Start with TWorld, then cover all eligible models. | Eleven models use the construction; Aliev correctly retains full evaluation. Numerical settings are fixed in the implementation comparisons. `64b48349`, `de0d7684`, `1ccfc918`, `10a148b2`, `55f46b6c`. |
| Correct model equations at problematic evaluations | Evaluate intrinsic stimulus before affected potassium derivatives; stabilize removable exponential ratios in scalar and shared host/CUDA code; test rather than assume scalar/backend agreement. | Independently reproduced defects corrected, with affected regressions and native comparisons. `0f6dea0e`, `299dd741`, `714b366e`, `72aa7736`, `5c84cde7`, `afe65be4`. |
| Resolve Bueno's model-definition mismatch | Compare its historical smoothed batched switches with the scalar model's sharp switches, then adopt the original sharp definition in host/CUDA. | Sharp works on CUDA. Smoothing materially changed rapid-pacing behavior; adopting sharp is a deliberate equation correction, not a same-equation speed optimization. Direct, cell and native adoption checks pass. `f76df4c9`, `fa57faee`. |

Production changes are concentrated in `src/ionicModels`: the shared backend,
per-model batched wrappers/evaluators/launchers, and affected scalar formulas.
The only production changes outside ionic models are profiling scopes in
`myocardiumDomain.C` and `monodomainSolver.C`. Their diffusion/coupling algorithms
are unchanged. Benchmark preparation and numerical-setting sweeps live in the
protocol/tutorial scripts, not a new production timestep algorithm.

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
description close the identified work. There is no pending HPC campaign or
additional all-model parity programme. The earlier mention of possible tests
on another machine was incorrectly promoted into a remaining deliverable.
Production timesteps, substeps, methods, precision and tolerances are unchanged
by the code-only optimization and correction campaigns. The separate frozen
accuracy study deliberately varies numerical settings in its generated cases.

Use these documents according to the question being asked:

| Document | Why it matters / how to read it |
| --- | --- |
| **This guide** | Current branch overview, completed scope and reading order. |
| [ALL_MODEL_NUMERICAL_REVIEW.md](ALL_MODEL_NUMERICAL_REVIEW.md) | Final per-model correctness outcome, independent references, actual checks, limitations and justification for each file in the last correction. |
| [ALL_MODEL_FIXED_VOLTAGE_REUSE.md](ALL_MODEL_FIXED_VOLTAGE_REUSE.md) | Main all-model optimization: eligibility, dynamic exceptions, per-file implementation, parity and repeated per-model timings. Its earlier Bueno smoothing discussion is historical; sharp adoption supersedes it. |
| [IONIC_GPU_CORE_CUMULATIVE.md](IONIC_GPU_CORE_CUMULATIVE.md) | Direct old/new code-only timing for TWorld and ToRORd. Read the measured comparison; its older remaining-work list is superseded by this guide and later completion reports. |
| [BUENO_SHARP_IMPLEMENTATION.md](BUENO_SHARP_IMPLEMENTATION.md) | Exact production Heaviside change and post-adoption checks. Read [BUENO_SWITCH_COMPARISON.md](BUENO_SWITCH_COMPARISON.md) only for the experiment and ODE explanation behind that decision. |
| [IONIC_GPU_COMMON_BACKEND.md](IONIC_GPU_COMMON_BACKEND.md) | Shared lifecycle construction and its all-model API/coupled parity evidence. [IONIC_GPU_HETEROGENEITY_RESIDENCY.md](IONIC_GPU_HETEROGENEITY_RESIDENCY.md) explains the static-constant transfer removal. |
| [GPU_EP_ACCURACY_PERFORMANCE_REPORT.md](GPU_EP_ACCURACY_PERFORMANCE_REPORT.md) | Separate, frozen timestep/accuracy study. Its 95-case tables describe numerical choices; neither its old timings nor old next steps describe the final library. The previously local ending update is retained in the parent-guide preservation commit. |

The other optimization, profiling and numerical-boundary reports are supporting
evidence for individual experiments. Their dated proposals and "remaining work"
sections are historical snapshots, not an accumulated task list. In particular,
`GPU_EP_HANDOFF.md` and the old `GPU_EP_NEXT_*` plans are not current instructions.
The previously local `GPU_ODE_IMPLEMENTATION_PLAN.md`,
`GPU_ODE_ADVERSARIAL_WORKFLOW.md`, `TWorldGroupedTransport/` and `TWorldRLReplay/`
are now retained with [their parent guide](GPU_ELECTROPHYSIOLOGY_README.md).
They contain valuable completed diagnostic evidence as well as historical plans
and a synthetic transport scaffold. They are not deployed production grouping
features. The parent guide distinguishes those outcomes and indexes the files.

To inspect the actual code delta independently, use
`git diff fa49cfa9..afe65be4 -- src/ionicModels`.
For test entry points and reproduction instructions, use
[`src/ionicModels/tests/README.md`](src/ionicModels/tests/README.md) and the
individual report's frozen source/library hashes. All builds and runs cited in
the reports refer to their recorded revisions; earlier timing results are not
silently reassigned to the final library. The original installation and other
checkout were preserved; tested candidate builds live in the study archives.

The reconciliation and final-library replay change documentation and evidence
only. The later parent-guide preservation commit adds the previously local
diagnostic tools without changing their contents or production implementation.
