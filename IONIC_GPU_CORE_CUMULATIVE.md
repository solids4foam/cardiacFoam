**Cumulative recent ionic-core gains and remaining work — 16 October 2026**

A direct comparison is possible because the correctness-validated 9 October library remains archived. Job 11147 compares that frozen library with implementation `de0d7684`, rather than adding percentages from separate optimization campaigns. Both models use their native heterogeneous constants; TWorld uses female parameters and ToRORd has no sex setting. Both arms use identical physical inputs, timestep, substep count, integrator, precision, output schedule, mesh and rank count.

The baseline corresponds to correctness checkpoint `3c2cfc36`, before static heterogeneous-constant residency, shared-backend consolidation and the two models' fixed-voltage coefficient reuse. The candidate is `de0d7684`. Older uniform-constant caching, integer-power and other optimizations already present in the baseline are excluded from this cumulative total. Correctness fixes are not treated as speedups obtained by relaxing accuracy.

**Matched cumulative measurements**

Ordinary 24-core Slurm allocation, one RTX 4000 Ada/private MPS, 52,500 cells, 55 ms physical duration, Godunov/Rush–Larsen, 25 µs outer steps and four 6.25 µs ionic substeps, float64. Each model has two discarded 10 ms warmups, including strict cross-build parity before retained timing, followed by three alternating-order pairs. All six retained pairs are faster and pass existing strict parity. Nsight/detailed CUDA instrumentation is disabled. The same solver executable is used; only `libionicModels.so` differs among eight shared libraries. Actual loaded library paths are checked in all 24 ranks.

| Model / heterogeneous fixture | Full solver baseline → current (s) | Full-run reduction | Ionic phase baseline → current (s) | Ionic-phase reduction |
|---|---:|---:|---:|---:|
| TWorld | 42.944349 → 33.762673 | 21.38% | 24.812572 → 17.988334 | 27.50% |
| ToRORd | 33.173869 → 27.941459 | 15.77% | 17.311990 → 13.285455 | 23.26% |

Ionic phase means the host `cardiac::ionic.advance` scope, including constant preparation, transfers, kernel submission and completion waits. It is not pure GPU arithmetic time. Each reported value is the median across runs of each run's median across ranks over the final 44 ms. It cannot be added to overlapping phase counters to reconstruct whole-solver wall time.

For a workload containing one run of each measured model, summing the reported whole-run medians gives **76.118218 → 61.704133 s**, or **18.94% less time**. Summing the reported ionic-phase medians gives **42.124562 → 31.273788 s**, or **25.76% less time**. This is a defined two-case aggregate, not an all-model or production-weighted average.

Independent audits pass all 30 saved snapshot pairs and six complete final-state pairs. TWorld saved arrays are bit-identical; ToRORd is within unchanged tolerances, with maximum final-state difference 3.2821e−14. These validate implementation parity on the measured trajectories, not every parameter/voltage condition or long-horizon model fidelity.

**What remains**

1. **Numerical-boundary follow-up completed after this campaign.** Jobs 11152/11156 independently reproduce and correct the TNNP/Trovato zero-voltage GHK defect on scalar, host-batched and CUDA paths, including nonfinite states after an original Rush–Larsen step. The separate correction passes 1,872 boundary configurations, sanitizers and existing regressions. See [IONIC_GHK_BOUNDARY.md](IONIC_GHK_BOUNDARY.md). These later correctness checks do not change this campaign's measured source or timing claims.
2. **Model-specific coefficient reuse.** TWorld and ToRORd are complete; the later [TNNP rollout](TNNP_FIXED_VOLTAGE_REUSE.md) and [Trovato rollout](TROVATO_FIXED_VOLTAGE_REUSE.md) also pass direct parity, sanitizers, regressions and matched native timing. The remaining eight physiological models have an audited eligibility inventory, not completed implementations. Keep fresh concentration/release/current terms, first-full-evaluation and solved/predicted-voltage/Euler bypass. Fabbri needs an additional internal-clamp guard. Cheap models may not benefit; a uniform optimization is not mandatory. Every candidate needs direct rates/support/states/current checks, regression/sanitizer checks and matched timing before promotion. The later TNNP/Trovato measurements do not alter this campaign's two-model aggregate.
3. **TWorld's remaining local kernel work.** Its profile still places the largest GPU activity in RHS evaluation. Source inspection also identifies 15 repeated RL decay calculations across shared tau groups. Test local decay reuse while preserving each gate's original steady state, finite/fallback behavior and update order. Compiler elimination and performance benefit remain unproven.
4. **Final regression and deployment measurements.** After selected rollouts, rerun the relevant all-model lifecycle, native-heterogeneity and coupled checks. Measure real-HPC behavior at fixed settings afterward as the user requested. Longer physiological trajectories and HPC scaling remain distinct validation scopes.

Common backend selection/ownership, synchronization, static constants and native heterogeneity support are already generalized and validated across all twelve physiological batched models plus the manufactured wrapper. Heterogeneity belongs to Bueno–Orovio, TNNP, ToRORd and TWorld; its absence in the other eight is intentional. Further client aggregation, GPU diffusion or solver-control changes would be separate projects justified by later measurements, rather than requirements for this implementation comparison.

**Provenance and limits**

Frozen baseline ionic SHA256 `193423dbc6be31dda1f766cf071988ccf8d911cf82b8fc0d48f9a8a51a60b5de`; current `77e8e2e7feabc8c1c7f7634ac2bbcdd069f382a4d3167262a056b4c1dc1afa76`. Seven dependent shared libraries are identical. The old release manifest matches 133 production C++ sources exactly; two headers differ only by formatting/comments and equivalent braces around a host-backend return. `baseline-token-audit.json` records this source audit. Full numerical/provenance checks are in each model's `independent-numerical-audit.json`.

Controls/raw summaries: `/home/simao/cardiacFoam-runs/ionic-core-cumulative-20261016`; durable compressed snapshots, logs and library references: `/mnt/backup/simao/cardiacFoam-runs/ionic-core-cumulative-20261016`. Three pairs, one local GPU, two models and this 55 ms fixture do not establish a universal speedup. This adds performance evidence and a remaining-work assessment; production code and numerical settings are unchanged.
