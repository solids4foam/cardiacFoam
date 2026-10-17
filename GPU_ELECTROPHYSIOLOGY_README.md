# GPU electrophysiology: parent guide, methods and results

This is the entry point for the implementation reports, historical ODE audit,
experimental plan and diagnostic tools on `GPU-electrophysiology-characterization`.
It connects their methods and conclusions without replacing or deleting the
original evidence. Read this first, then follow a row's source for its exact
inputs, frozen source/library hashes, individual repetitions and limitations.

The branch began on 4 October 2026 at `fa49cfa9`, with batched models and CUDA
kernels already present. The last production-code checkpoint is `afe65be4`.
The [branch status](IONIC_GPU_IMPLEMENTATION_STATUS.md) gives the commit history
and final validation. This parent guide explains how the investigation was
developed and what each experiment gained. There is no pending HPC campaign.

## How the work developed

1. **Measure the existing implementation.** Add timing scopes and compare host,
   CUDA, mesh sizes and MPI decompositions. Use Nsight traces to inspect actual
   kernels, copies and concurrent clients. Correct CPU binding and input-matching
   problems before accepting comparisons. This produced the profiling and scaling
   reports, not a conclusion that more GPU clients must be faster.
2. **Improve local execution.** Test Euler fusion, reduced intermediate support
   writes, shorter variable lifetimes and fixed-power arithmetic. Keep scalar and
   separate-kernel references. Retain neutral and slower whole-run results: a
   smaller launch count or compiler stack does not establish solver acceleration.
3. **Choose a numerical benchmark separately.** Freeze an implementation and
   study timestep/substeps/integrators against a refined activation/conduction
   reference. The 95-case accuracy study supplied a useful TWorld operating point:
   52,500 cells, 55 ms, Godunov/Rush–Larsen, 25-us outer step and four ionic
   substeps. Changing those numbers is not a code-only speed improvement.
4. **Challenge the interpretation of the timings.** The adversarial audit checked
   whether waiting really meant copying, whether resident benchmarks represented
   a propagating cell population, and whether client-count results transferred to
   the coupled solver. The implementation plan turned those questions into bounded
   capture, replay, client and stream experiments.
5. **Build representative replay instead of relying only on resting cells.** A
   diagnostic source copy captured real pre-ODE states, constants, staged voltage
   and expected outputs at four windows of a solver run. Stable mesh IDs preserved
   ordering when the same global work was repartitioned. Separate/fused GPU replay
   reproduced the captured outputs; host replay passed its declared tolerance.
6. **Compare concurrency and batch organization.** Test one large grid, four serial
   grids, four MPS clients and a four-stream diagnostic. These established replay
   results, not a deployed grouped solver. The two-file grouped-transport scaffold
   checks synthetic MPI ownership/mapping only; it does not solve the real ODE/PDE.
7. **Repair and generalize production code.** Correct state ownership, static
   constant residency and common backend lifecycle; then reuse demonstrably
   unchanged voltage coefficients, starting with TWorld and extending to all
   eleven eligible models. Keep fresh dynamic terms and justified fallbacks.
8. **Close the numerical findings.** Correct stimulus ordering and removable
   exponential limits, restore Bueno's original sharp switches, and run affected
   direct, sanitizer and native comparisons. Replay the existing 52 Bueno cell
   protocols on the final library. These correctness changes are recorded
   separately from the speed measurements made on earlier frozen builds.

## What each retained document contains

| Document or tool | How it was created / what it contains | How to use it now |
| --- | --- | --- |
| [GPU_EP_ACCURACY_PERFORMANCE_REPORT.md](GPU_EP_ACCURACY_PERFORMANCE_REPORT.md) | Consolidation of frozen numerical sweeps, reference comparisons, activation/CV errors, failures and timings. Its previously uncommitted ending records completed host/CUDA/fusion and profiling results. | Numerical-method and timestep evidence. The 95 configurations comprise 39 accepted, 31 above criterion and 25 nonfinite. Its dated next steps do not describe current implementation gaps. |
| [GPU_ODE_ADVERSARIAL_WORKFLOW.md](GPU_ODE_ADVERSARIAL_WORKFLOW.md) | Evidence audit begun 7 October, expanded with dated completed capture, replay, client and stream results. Recomputed records and independent audits challenge attractive but unsupported interpretations. | Scientific reasoning behind the diagnostics, including unsuccessful attempts and limits. Later dated completions supersede earlier proposed work within this preserved document. |
| [GPU_ODE_IMPLEMENTATION_PLAN.md](GPU_ODE_IMPLEMENTATION_PLAN.md) | Experimental milestones derived from that audit: representative replay, fixed-global-work controls, a selected prototype and possible coupled promotion. Includes environment recipes and completion updates. | Historical design and reproduction context. A proposed milestone is not an implemented production feature or an automatically outstanding task. |
| [TWorldRLReplay/README.md](src/ionicModels/tests/TWorldRLReplay/README.md) | Diagnostic harness and fixture/capture/validation scripts developed to separate ionic work from PDE/MPI while preserving recorded inputs and complete expected outputs. | Reproduce the diagnostic against its recorded library/source. The README contains chronological status paragraphs; dated completed run records take precedence over older "running/deferred" text. |
| [TWorldGroupedTransport/GroupedTransportSmoke.C](src/ionicModels/tests/TWorldGroupedTransport/GroupedTransportSmoke.C) and [prepare_transport_ids.py](src/ionicModels/tests/TWorldGroupedTransport/prepare_transport_ids.py) | Export real rank cell IDs and test grouped MPI gather/scatter with a synthetic owner calculation, state seeding and snapshots. | Ownership/mapping scaffold. No physiological ODE integration, real PDE solve or demonstrated production timing gain. |
| [IONIC_GPU_COMMON_BACKEND.md](IONIC_GPU_COMMON_BACKEND.md) | Shared backend refactor and CPU/CUDA dispatch, lifecycle, sanitizer and coupled checks. | Implementation structure and backend correctness evidence for all twelve models plus the manufactured wrapper. |
| [ALL_MODEL_FIXED_VOLTAGE_REUSE.md](ALL_MODEL_FIXED_VOLTAGE_REUSE.md) | Dependency audits, per-file rollout rationale, full/reused references and matched native measurements. | The main generalized optimization. Earlier Bueno smoothing descriptions are historical; sharp adoption supersedes them. |
| [IONIC_GPU_CORE_CUMULATIVE.md](IONIC_GPU_CORE_CUMULATIVE.md) | Direct comparison of a frozen correctness checkpoint with the TWorld/ToRORd reuse implementation. | The defensible measured cumulative code-only comparison. Its dated proposals are superseded by later completion reports. |
| [ALL_MODEL_NUMERICAL_REVIEW.md](ALL_MODEL_NUMERICAL_REVIEW.md) | Final twelve-model audit, independent rate-limit tests, corrected scalar/shared formulas, native checks and per-file justifications. | Current disposition of the identified numerical findings. |
| [BUENO_SHARP_IMPLEMENTATION.md](BUENO_SHARP_IMPLEMENTATION.md) and [BUENO_SWITCH_COMPARISON.md](BUENO_SWITCH_COMPARISON.md) | Controlled sharp/smooth experiment followed by authorized production adoption and repeat checks. | Distinguish a model-definition correction from an accuracy-preserving optimization; understand the cell-protocol evidence and recorded long-trace qualification. |

All original documents and diagnostic source files are retained. Their historical
claims are tied to their own source/library versions. This preservation commit
does not promote grouped transport or stream diagnostics into production.

## Methods and interpretation

- **Reference and ownership checks:** compare scalar/host/CUDA rates, support,
  states and current; exercise state replacement, imports, predictors, restart,
  empty/one/partial batches and tissue/sex configuration. Native comparisons also
  inspect saved voltage/current/activation and complete final ionic states.
- **Independent numerical references:** use analytic limits and long-double
  references near exact singularities, adjacent floating-point values and branch
  neighborhoods. Backend parity alone cannot detect a wrong equation shared by
  both backends. Retain original-code failures before accepting corrections.
- **Code-only timing:** freeze mesh, inputs, physical duration, timestep, substeps,
  integrator, precision, rank count and output policy. Compare isolated frozen
  libraries with the same solver; verify the library loaded by every rank. Later
  native campaigns discard warmups and use three alternating-order pairs.
- **Machine control:** OpenFOAM v2412, CUDA 11.5, float64, one RTX 4000 Ada, allocated
  and pinned CPUs, and a private MPS service for concurrent clients. The node is
  shared; repeated paired samples establish local results, not universal speedups.
- **Timing scope:** a resident measurement excludes PDE and some transfers. Replay
  service includes its voltage/current exchange but lacks the real global PDE/MPI
  feedback barrier. The ionic host scope includes preparation, submission and
  waits; it is not pure GPU kernel time. Whole-run wall includes the coupled solver.
- **Diagnostics versus performance:** keep traced/profiled runs separate from
  retained untraced timings. Compiler stack/spill declarations and omitted stores
  are useful evidence, not measurements of achieved occupancy or DRAM traffic.

Time reduction is `100 * (baseline - candidate) / baseline`; speedup is
`baseline / candidate`. Percentages from different baselines overlap and cannot
be added. A row below is a result of its cited experiment, not a reassignment of
that measurement to the final `afe65be4` library.

## What each implementation work item reduced

| Work / source | What was reduced | What was gained and what the measurement means |
| --- | --- | --- |
| [Uniform constant residency](IONIC_GPU_CONSTANT_RESIDENCY.md) | Constant uploads: 100 to 1 per 100-update trace; total H2D calls 200 to 101. | 49.5% fewer H2D calls, not 49.5% fewer bytes or wall time. Short runs did not establish a whole-solver gain. |
| [TNNP Euler fusion](EULER_GODUNOV_GPU_FUSION.md) | Five-substep launch count: 12 to 6 per outer update. | Single traced kernel totals fell 7.6%/4.3% on small/large meshes. Early whole-run medians increased 1.1893 to 1.2156 s and 11.5281 to 12.0991 s; no demonstrated whole-run benefit in that campaign. |
| [TWorld Euler support/store work](TWORLD_GPU_EULER_OPTIMIZATION.md) | Omit 88 unneeded intermediate support stores per cell/substep; shorten completed-rate lifetimes. | 440 omitted double stores per cell per five-substep update, nominally 184.8 MB at 52,500 cells. Resident RHS time fell 5.0–6.2%; omitted bytes are not measured DRAM savings. |
| [TWorld Euler fusion](TWORLD_GPU_EULER_FUSION.md) | Five-substep launch count: 12 to 6. | Sustained ionic phase fell about 5.4% at one rank and 4.2% at 24; 24-rank elapsed was about 0.8% slower. Short serial whole-run medians also increased. No universal solver gain. |
| [Bueno Euler fusion](GPU_IONIC_FOUR_MODEL_STUDY.md) | Separate RHS/advance and final-current launches. | At 52,500 resident cells, 1.1875 to 1.0159 ms/update versus separate CUDA, about 14.5% less. This excludes PDE and transfers; tiny batches can favor CPU execution. |
| [TWorld state-load scheduling](TWORLD_GPU_RHS_SCHEDULING.md) | Load old states at first use; compiler advancing-kernel stack 1,384 to 840 bytes. | Resident time fell 3.76% at 52,500 cells, about 0.4% at small per-client batches. Static stack reduction is not measured runtime spill traffic. |
| [Gaur fixed powers](GAUR_GPU_RHS_OPTIMIZATION.md) | Replace eight fixed eighth powers with multiplication; preserve fractional powers. | Resident 52,500-cell time fell 10.56%; larger-mesh 24/48-rank elapsed medians fell 8.03%/9.89%. Small/48 results were mixed across the original and repeat campaigns. |
| [TWorld fixed powers](TWORLD_GPU_INTEGER_POWERS.md) | Replace six cubes and six fourth powers with multiplication. | Resident 52,500-cell time fell 9.49%. Initial larger-mesh 24-rank elapsed fell 9.90%; 48-rank original results were mixed, while the independent repeat improved elapsed 6.29%. |
| [TWorld RL fusion](TWORLD_GPU_RUSH_LARSEN_FUSION.md) | Four-substep launch count: 10 to 5. | Whole-run median 41.6219 to 41.2774 s, 0.83% less; one pair regressed. Numerically checked and retained as opt-in, off by default. |
| [Static heterogeneous residency](IONIC_GPU_HETEROGENEITY_RESIDENCY.md) | Repeated packing/upload of unchanged per-cell constants; 40 to 1 table uploads in the diagnostic trace. | Heterogeneous TWorld whole-run median 49.360 to 40.243 s, 18.5% less. Trace payload 4.6032 to 0.11508 GB. Native heterogeneous support remains limited to its four original models. |
| [State ownership and common backend](IONIC_GPU_CORRECTNESS_VALIDATION.md), [refactor](IONIC_GPU_COMMON_BACKEND.md) | Incorrect state invalidation/ownership and duplicated backend lifecycle handling. | Correct state continuity, explicit dispatch/fallback behavior and consistent lifecycle across models. No isolated speedup is assigned to the refactor. |
| [Voltage-coefficient reuse](ALL_MODEL_FIXED_VOLTAGE_REUSE.md) | Recalculate invariant coefficients once per eligible outer solve rather than at every RHS; all changing terms and state advances remain. | Eleven eligible models implemented; per-model coupled gains are in the next table. Aliev retains full evaluation because its recovery tau changes with state. |
| [Intrinsic stimulus ordering](IONIC_STIMULUS_ORDERING.md) | Stale stimulus scratch in affected potassium derivatives. | Correct concentration derivatives; 144 host and 144 CUDA checks pass. Correctness gain, no timing claim. |
| [Removable-limit corrections](ALL_MODEL_NUMERICAL_REVIEW.md) | Nonfinite or inaccurate evaluations around mathematically removable ratios in affected scalar/shared equations. | Identified defects corrected; final pass adds 14,544 boundary configurations plus existing regressions/sanitizers/native checks. No acceleration percentage assigned. |
| [Bueno sharp adoption](BUENO_SHARP_IMPLEMENTATION.md) | Artificial switch smoothing inconsistent with the original scalar definition. | Restores the original sharp model. Historical sharp/smooth whole-run reductions were 6.09% uniform and 4.25% heterogeneous, but equations differ, so these are excluded from code-only savings. |
| [Frozen accuracy study](GPU_EP_ACCURACY_PERFORMANCE_REPORT.md) | Investigates excessive numerical work while imposing a propagation-error criterion. | Supplies measured accepted settings and records 25 nonfinite candidates. Its changes of timestep/method are not credited as code optimization. |

## Coupled gains from coefficient reuse, model by model

These are matched local 52,500-cell, 55-ms, 24-rank/private-MPS,
Godunov/Rush–Larsen measurements with 25-us outer steps and four ionic substeps,
float64, fusion off, discarded warmups and three retained pairs per fixture.
Each row's before/after pair has the same numerical settings. Each campaign
has its own baseline; rows are not successive pieces to add together.

| Model / fixture | Whole-run seconds before to after | Whole-run reduction | Source / qualification |
| --- | ---: | ---: | --- |
| TWorld, uniform | 42.1953 to 37.0291 | 12.24% | [TWorld reuse](TWORLD_FIXED_VOLTAGE_REUSE.md); ionic-phase reduction 17.76%. |
| TWorld, heterogeneous female | 42.3078 to 37.3435 | 11.73% | Same report; ionic-phase reduction 17.03%. Fused reuse comparisons are recorded separately there. |
| ToRORd, uniform | 30.636670 to 26.783556 | 12.58% | [ToRORd reuse](TORORD_FIXED_VOLTAGE_REUSE.md). |
| ToRORd, heterogeneous | 31.505281 to 27.798697 | 11.76% | Same report; earlier stalled/noisy attempts remain excluded from acceleration claims. |
| TNNP, uniform | 22.793212 to 19.251454 | 15.54% | [TNNP reuse](TNNP_FIXED_VOLTAGE_REUSE.md); ionic-phase reduction 29.21%. |
| TNNP, heterogeneous | 22.602784 to 19.142081 | 15.31% | Same report; ionic-phase reduction 29.14%. |
| Trovato, uniform | 33.155572 to 29.558991 | 10.85% | [Trovato reuse](TROVATO_FIXED_VOLTAGE_REUSE.md); ionic-phase reduction 18.43%. |
| Courtemanche, uniform | 21.937220 to 18.970450 | 13.52% | [All-model rollout](ALL_MODEL_FIXED_VOLTAGE_REUSE.md); ionic-phase reduction 30.53%. |
| Peris–Yague, uniform | 19.195145 to 18.055521 | 5.94% | Same rollout; ionic-phase reduction 29.37%. |
| Stewart, uniform | 26.125490 to 22.302240 | 14.63% | Same rollout; ionic-phase reduction 29.77%. |
| Gaur, uniform | 23.750842 to 21.727322 | 8.52% | Same rollout; ionic-phase reduction 19.51%. |
| Grandi, uniform | 31.002641 to 26.891757 | 13.26% | Same rollout; ionic-phase reduction 20.18%. |
| Fabbri, uniform | 24.762388 to 22.739508 | 8.17% | Same rollout; ionic-phase reduction 21.77%. Internal clamp disabled; this is a prescribed-voltage computation benchmark, not sinoatrial physiology validation. |
| Bueno, uniform, historical smoothed equations | 15.154096 to 15.085985 | 0.45% | Same rollout; effectively neutral, mixed pair directions. Does not establish acceleration for today's sharp model. |
| Bueno, heterogeneous, historical smoothed equations | 15.968320 to 14.700959 | 7.94% | Same rollout; retain the equation-version qualification. |
| Aliev–Panfilov | Not measured for reuse | Not applicable | Correct full-evaluation fallback; no eligible complete pair is omitted. |

The [direct cumulative campaign](IONIC_GPU_CORE_CUMULATIVE.md) supplies the
combined comparison that can actually be quantified: frozen checkpoint
`3c2cfc36` to `de0d7684`, including static heterogeneous residency, the common
backend and the two models' reuse. Earlier integer-power/uniform-residency
changes already exist in that baseline and are excluded from this total.

| Cumulative fixture | Whole-run seconds before to after | Whole-run reduction | Ionic-phase reduction |
| --- | ---: | ---: | ---: |
| TWorld, heterogeneous female | 42.944349 to 33.762673 | 21.38% | 27.50% |
| ToRORd, heterogeneous | 33.173869 to 27.941459 | 15.77% | 23.26% |
| One measured run of each, summed medians | 76.118218 to 61.704133 | 18.94% | 25.76% |

The last row is a defined two-case aggregate, not an all-model average or a
measurement from branch creation to the final numerical-correction library.

## What the diagnostic experiments gained

These results explain why the preserved untracked material matters. They do
not represent production grouped-execution features or extra whole-run savings.

| Experiment / evidence | Method | Result and supported conclusion |
| --- | --- | --- |
| Matched host/CUDA solver, job 10350 | Same 55-ms TWorld settings, source/library, inputs, ranks and allocation; compare saved fields/full final states. | Host 78.559 s versus unfused CUDA 41.622 s: measured 1.887x backend speedup, 47.0% less wall time. One host timing versus three GPU timings limits precision. This is a backend comparison, not an incremental code patch gain. |
| Representative harvest/replay, jobs 10406/10407 | Four 32-update windows at 0/2/25/50 ms; 52,500 cells; exact pre-ODE inputs and expected complete outputs. | Separate/fused GPU replay matches captured states/rates/support/current exactly; CPU replay passes its scaled criterion. Gain: reproducible representative ODE fixtures rather than a resting-cell proxy. |
| First organization screen, job 10408 | One large grid, four serial grids or four concurrent MPS clients; same global fixture, three cadences and rotating order. | Median paired MPS/large-grid time ratio 0.846, about 15.4% less replay time; serial-four/large ratio 1.591, about 59.1% more. 36 gates and 108 timed outputs pass. No real PDE feedback barrier. |
| Four-stream control, job 10488 | Same four stable-ID partitions in one process; compare serial/default stream and four nonblocking streams. | Resident ratio streams/large grid 0.84665, about 15.34% less; streams/four serial grids 0.53239, about 46.76% less. 36 gates/108 outputs pass. Compiled kernel machine words match the frozen production kernels; launch wrappers differ. Service-mode transfer methods differ, so use resident results for the strongest comparison. |
| Extended ODE-only matrix, 9 October | Four resident Euler models; TWorld RL Q=1/4/24/48 clients over four windows, three cadences and two cell counts. | Resident GPU about 23–41x one CPU core in that isolated scope; 42 parity checks pass. RL has 96 configurations/288 repetitions, all full-state contracts pass; Q=4 peaks near 4.44–4.47M cell-updates/s. The 210k fixture tiles the 52.5k data fourfold; it is not a new physiological trajectory. |
| Grouped transport scaffold | Use real rank cell IDs, synthetic owner arithmetic and mock global feedback; verify gathered states, voltage order, returned current and snapshots. | A concrete ownership/mapping test design. No ODE/PDE or demonstrated solver speedup; not integrated into production. |
| Final sharp-cell replay, job 11275 | Run the existing 52 Bueno protocols against final library `afe65be4` with unchanged inputs/dt, plus direct tests and production bridge. | Bit-identical accepted sharp voltage/current samples, final states and excitation brackets; 80 direct configurations and a 6,400-step bridge pass. Gain: final-build regression assurance, not a new timing result. |

The diagnostic experiment detail and raw evidence links are retained in the
[adversarial report](GPU_ODE_ADVERSARIAL_WORKFLOW.md). Its contemporaneous
next-step recommendations are historical proposals. They do not override the
later completed implementation or create an obligation to deploy a service.

## How the replay tools were built and how to reproduce their logic

The harness was developed in stages: synthetic smoke inputs, strict fixture
metadata/partition checks, real solver capture in an isolated source copy,
accepted-case validation, full-contract replay, then timing organization changes.
The first synthetic zero-voltage failure exposed a removable GHK singularity.
Avoiding zero in a smoke fixture did not fix it; later production numerical
corrections and independent boundary tests address the identified limits.

| Retained file under `src/ionicModels/tests/TWorldRLReplay/` | Role in that method |
| --- | --- |
| [README.md](src/ionicModels/tests/TWorldRLReplay/README.md) | Fixture layout, units, cadence meanings, build/run entry points, provenance and limitations. |
| [Make/files](src/ionicModels/tests/TWorldRLReplay/Make/files), [Make/options](src/ionicModels/tests/TWorldRLReplay/Make/options) | Build the standalone diagnostic against an explicitly selected ionic/CUDA library. |
| [TWorldRLReplay.C](src/ionicModels/tests/TWorldRLReplay/TWorldRLReplay.C) | Read fixtures, enforce the compiled contract, run host/separate/fused paths, reset/check outputs and time defined cadences. |
| [RLHostReference.H](src/ionicModels/tests/TWorldRLReplay/RLHostReference.H) | Host RL update reference copied from the established gate map; shared implementation reference rather than independent physiological validation. |
| [TWorldStreamDiagnostic.cu](src/ionicModels/tests/TWorldRLReplay/TWorldStreamDiagnostic.cu) | Diagnostic explicit-stream kernel wrappers. Reproduction requires the recorded source/binary checks; it is not a production launcher replacement. |
| [run_replay.py](src/ionicModels/tests/TWorldRLReplay/run_replay.py) | Generate synthetic fixtures, validate hashes/dimensions/units/contracts, partition by stable IDs and coordinate replay clients. |
| [test_fixture.py](src/ionicModels/tests/TWorldRLReplay/test_fixture.py) | CPU-only metadata rejection, malformed-size checks and complete-state partition/reassembly checks. |
| [smoke_clients.py](src/ionicModels/tests/TWorldRLReplay/smoke_clients.py) | Small client/coordination correctness check; not a production throughput result. |
| [prepare_harvest.py](src/ionicModels/tests/TWorldRLReplay/prepare_harvest.py) | Copy sources and add capture hooks only to that diagnostic copy of TWorldBatched. |
| [import_harvest.py](src/ionicModels/tests/TWorldRLReplay/import_harvest.py) | Reassemble captured rank arrays using the actual mesh cell addressing, time and stimulus contract. |
| [check_accepted.py](src/ionicModels/tests/TWorldRLReplay/check_accepted.py) | Require the captured solver run to match accepted inputs and saved outputs before interpreting replay. |
| [replay_windows.py](src/ionicModels/tests/TWorldRLReplay/replay_windows.py) | Compare every window's complete host/separate/fused output with its captured expectation. |
| [baseline.py](src/ionicModels/tests/TWorldRLReplay/baseline.py) | Run rotating-order large-grid/serial-partition/MPS-client comparisons; require parity before eligible timing. |
| [stream_control.py](src/ionicModels/tests/TWorldRLReplay/stream_control.py) | Compare explicit-stream organization on the same fixtures; preserve reset, ownership and complete-output checks. |

For reproduction, choose a cited experiment first. Locate its manifest, exact
source copy/patch, library hashes and job script under the report's run root;
restore the frozen dependencies if needed. Build diagnostic consumers against
that version. Do not silently substitute today's equations for a historical
baseline. Validate fixtures and accepted-case outputs before timing. Use fresh
result directories and save actual loaded-library/CPU/client evidence. The
diagnostic README and preserved plan contain the original execution recipes.

Raw run roots are under `/home/simao/cardiacFoam-runs/`; frozen evidence cited by
later reports is also under `/mnt/backup/simao/cardiacFoam-runs/`. These absolute
paths describe the originating machine, not portable dependencies bundled into
Git. On another checkout, copy the cited frozen evidence and adapt paths while
retaining hashes and numerical controls. Preserving the source does not imply
every earlier generated mesh or raw profiler database is still present; use
each experiment's manifest/cleanup record to identify what was retained.

## Current outcome and preservation

All twelve physiological models have the common backend; all eleven eligible
models have guarded fixed-voltage reuse. Heterogeneity remains native to Bueno,
TNNP, ToRORd and TWorld, with static residency and reconfiguration checks. The
other eight models intentionally have uniform parameters. The manufactured
wrapper is an additional regression model, not a thirteenth physiological model.

The final [numerical review](ALL_MODEL_NUMERICAL_REVIEW.md) records the tested
scope. The known long sharp Bueno endocardial state difference does not satisfy
a universal 1e-12 whole-trajectory criterion; its recorded maximum voltage/APD90
differences are 2.397e-6 mV/1.254e-6 ms. This qualification is retained alongside
the passing direct and final sharp-reference replay checks.

This documentation/preservation change retains the previously local report edit,
both ODE documents and all 17 diagnostic source/helper files in Git. Their
contents are preserved byte for byte; new explanation is in this parent guide.
No production source, equations, timesteps or solver defaults are changed.
The [branch guide](IONIC_GPU_IMPLEMENTATION_STATUS.md) and old handoff point here
so the historical plans are interpreted through the completed record.
