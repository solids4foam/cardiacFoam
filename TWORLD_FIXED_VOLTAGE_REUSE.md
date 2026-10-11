**TWorld voltage-gate reuse — 11 October 2026**

TWorld's prescribed-voltage Rush–Larsen CUDA path previously recomputed voltage-only gate coefficients on every substep and final-current evaluation, although voltage is fixed throughout that ionic update. The shared batch evaluator now offers a compile-time reuse variant for 32 coefficients already stored in its support array. The first RHS evaluation of every outer step remains full; subsequent evaluations and the endpoint current reuse those coefficients. With the four configured substeps, each coefficient is calculated once rather than five times, while all five RHS evaluations still refresh the changing terms.

The dependency audit follows each coefficient's original expression transitively: all 32 depend only on voltage, with no concentration, current, other state, time or constant input. Each reused support slot matches its original full-evaluation assignment. Calcium-dependent gates, CaMK, release, concentrations, currents, stimulus and their derivatives remain freshly evaluated. All 93 rates and 89 support outputs remain populated. No allocation, buffer layout, public backend interface or kernel count changes.

Reuse requires prescribed voltage without a voltage-rate predictor and Rush–Larsen integration. Solved-voltage, predicted-voltage and Euler paths retain full evaluation. Both the existing separate and optional fused Rush–Larsen paths use the same guard. No cache survives an outer step without refresh; state imports and heterogeneous configuration changes therefore do not require another invalidation mechanism. Host scalar reference behavior is unchanged.

The timestep and number of substeps are unchanged. These experiments use 52,500 cells (350 × 150 × 1), 55 ms, Godunov/Rush–Larsen, a 25 µs outer step with four 6.25 µs ionic substeps, 24 pinned MPI ranks, one private-MPS RTX 4000 Ada GPU and float64. The two fixtures are uniform neutral epicardial tissue and heterogeneous female tissue with blended endocardial/M/epicardial regions. Uniform constants and heterogeneous per-cell tables remain resident as before.

**Validation**

The direct CUDA suite compares full versus reused evaluation through 12 outer steps with four substeps, in separate and fused execution, with uniform/heterogeneous constants, varied initial states, partial blocks and voltages including 0 mV and either side of the sodium-gate branch. Every substep compares states, rates and support, and each endpoint compares current. Later outer steps change voltage and sodium conductance before refreshing the first RHS. Existing Euler scalar-reference and solved-voltage comparisons also pass. Compute Sanitizer memcheck and initcheck both report zero errors.

Production API suites pass 324 lifecycle cases and 48 heterogeneous-constant cases against the frozen candidate library. These include host/CUDA parity, solved and prescribed voltage, voltage-rate predictors, imports, I/O, zero/partial-block cell counts, tissue/sex configurations and reconfiguration. No new TWorld build warning is reported.

The retained native comparisons disable Nsight and detailed CUDA instrumentation; ordinary OpenFOAM phase profiling is enabled equally. Each fixture/path has three paired repeats after discarded 10 ms warmups, with candidate/baseline order alternated. All other frozen shared libraries are identical. Every rank's actual loaded ionic-library path is verified. An independent audit verifies provenance, export hashes, finite values and array bytes at 11, 22, 33, 44 and 55 ms, including all 93 final states.

**Unfused native results**

| Fixture | Baseline median (s) | Candidate median (s) | Total runtime change | Paired candidate/baseline ratios |
|---|---:|---:|---:|---|
| Uniform | 42.1953 | 37.0291 | −12.24% | 0.8954, 0.8674, 0.8765 |
| Heterogeneous female | 42.3078 | 37.3435 | −11.73% | 0.8685, 0.8873, 0.8905 |

All 30 snapshot pairs and six final-state pairs are byte-identical. Over the final 44 ms, the median rank's cumulative ionic phase falls from 21.4647 to 17.6524 s for uniform tissue (−17.76%) and from 21.7215 to 18.0227 s for heterogeneous female tissue (−17.03%). The corresponding diffusion phase changes from 6.2197 to 6.0586 s and 6.0445 to 5.8825 s. These are host counters including waits, using the median across runs of each run's median across ranks; they are not kernel timings. The smaller diffusion change helps locate the observed improvement but does not exclude all scheduling variation.

**Fused native results**

| Fixture | Baseline median (s) | Candidate median (s) | Total runtime change | Paired candidate/baseline ratios |
|---|---:|---:|---:|---|
| Uniform | 41.8119 | 36.8155 | −11.95% | 0.8842, 0.8789, 0.8805 |
| Heterogeneous female | 41.9922 | 37.5333 | −10.62% | 0.8941, 0.8891, 0.9013 |

The fused exports independently pass the same 30 snapshot-pair and six final-state byte comparisons. Across both paths, all 12 pairs are faster and all 60 snapshot pairs and 12 final-state pairs are byte-identical. Over the final 44 ms, the fused median-rank ionic phase falls from 20.5709 to 16.9642 s for uniform tissue and from 21.0069 to 17.6717 s for heterogeneous female tissue. Diffusion changes from 6.6638 to 6.4920 s and 6.4776 to 6.4111 s. These counters have the same host-wait and scheduling limitations as the unfused measurements.

The optional fused path is retained because reuse improves its matched native timings despite the larger stack. Fusion remains optional; these separately scheduled campaigns do not establish a reliable advantage of enabling fusion over the default separate path.

**Scope and evidence**

Compiled resource use increases: reused standalone RHS stack 288 versus 232 bytes/thread, reused fused RL stack 760 versus 424; both variants report 255 registers/thread. Full-evaluation variant resources match the baseline. These are compiler resource reports, not achieved occupancy or measured memory stalls. The matched native measurements support retaining both reuse paths. Three pairs per configuration and a 55 ms horizon do not establish universal performance or long-horizon physiological accuracy. No claim is made for other mesh sizes, rank counts, voltage modes, models or devices. This change removes a demonstrated repetition; it does not establish that TWorld has no remaining GPU optimization work. Further work should profile the candidate's remaining RHS/advance cost before changing more code.

Baseline source is `1c8d66d67158c9e34d0746c6d7cb08432ce1aa2f`; candidate source is that commit plus patch SHA256 `e771c51474dddea56c1e2dfc70d50b48ab3973b73a8b7249cdb6b62305ef5ece`. Frozen baseline ionic library SHA256: `81d4468999192483bb449c052ad05187f8b66f4c618b921ba0675ea8adc7a2c4`; candidate: `800fb5cf1f52582ea5bc14b39d354e0574380e29b9c537d6f1f114bd262083ba`.

Control scripts, logs, dependency audit and result summaries: `/home/simao/cardiacFoam-runs/tworld-rhs-reuse-20261011`. Frozen libraries, source archive and compressed exports: `/mnt/backup/simao/cardiacFoam-runs/tworld-rhs-reuse-20261011`. [Manifest](/home/simao/cardiacFoam-runs/tworld-rhs-reuse-20261011/manifest.json), [unfused independent audit](/home/simao/cardiacFoam-runs/tworld-rhs-reuse-20261011/independent-native-audit.json), [fused independent audit](/home/simao/cardiacFoam-runs/tworld-rhs-reuse-20261011/fused/independent-native-audit.json), [dependency audit](/home/simao/cardiacFoam-runs/tworld-rhs-reuse-20261011/voltage-dependency-audit.json). Slurm jobs 10851 (isolated build/direct parity/sanitizers), 10852 (unfused native), 10853 (fused native) and 10854 (lifecycle/reconfiguration) all completed with their required pass markers.
