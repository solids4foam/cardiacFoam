**Static heterogeneous ionic constants — validated 9 October 2026**

Fixed heterogeneity and sex do not require per-step constant updates. The four
supported CUDA wrappers now flatten the per-cell table once and reuse its
resident device copy. Region and gradient configuration calls invalidate a
shared revision; CUDA storage reallocation and raw uploads invalidate device
residency. Ordinary solves do no per-cell comparisons or packing. Equations,
integrators, kernels and the cell-major constant layout are unchanged.

The uniform-constant snapshot remains separate. TWorld sex factors are
initialized from the configured sex; no new per-step sex update was introduced.
The flattened host table remains cached (115.08 MB total in this case, divided
across ranks), allowing a device reallocation to restore the same contents.

The review also found that the other eight batched wrappers accepted gradient
configuration while their evaluators used uniform constants. Both host and CUDA
now reject this unsupported configuration. Per-cell heterogeneity remains
part of Bueno–Orovio, TNNP, ToRORd_dynCl and TWorld only. The other eight models
have a uniform parameter contract; their absence of heterogeneity is a model
scope decision, not missing functionality. Scalar wrappers are unaffected.

Validated with OpenFOAM v2412, CUDA 11.5/sm_86 and one RTX 4000 Ada:

- 48 heterogeneous cases: all four wrappers, Euler/Rush–Larsen, prescribed/solved
  voltage, 2/257 cells and all TWorld sex presets. Explicit region/gradient
  reconfiguration, exact resident contents and allocation invalidation pass.
- 324 full lifecycle cases pass; CUDA memcheck and initcheck report zero errors.
- CPU-only build and host/auto selection pass. Unsupported gradients reject in
  16 CUDA-build host/device checks and 8 CPU-only checks. Previous Gaur gradient
  acceptance is reproduced against the frozen baseline library.
- Three paired 55 ms coupled runs pass strict numerical parity: all saved
  fields and final states are bitwise equal between baseline and cached CUDA.
  The heterogeneous CPU/CUDA pair also passes (maximum saved Vm difference
  8.83e-13 mV; maximum final-state difference 6.99e-14 in native units).

The performance case has 52,500 cells (350×150×1), three blended transmural
regions, female TWorld parameters, Godunov/Rush–Larsen, a 25 µs PDE step and four
ionic substeps. Both versions use 24 pinned ranks and private MPS on one GPU.
Ordinary OpenFOAM phase profiling is enabled equally; detailed CUDA profiling
and Nsight are disabled for the retained timings. Short warmups, the detailed
screen and separate traces are excluded.

| Pair | Order | Baseline CUDA (s) | Cached CUDA (s) | Speedup |
|---|---|---:|---:|---:|
| 1 | cached → baseline | 49.798 | 40.036 | 1.244× |
| 2 | baseline → cached | 48.549 | 40.386 | 1.202× |
| 3 | cached → baseline | 49.360 | 40.243 | 1.227× |
| Median | | 49.360 | 40.243 | 1.227× |

The median full solver time drops **18.5%**. This is
an incremental GPU gain for this heterogeneous workload, based on three paired
repeats; it does not establish gains for every model, mesh or allocation.
The single host validation run took 80.157 s and is not a repeated CPU timing
study. Propagation reached every probe; fitted bulk CV was 0.707605 m/s. No new
spatial/temporal convergence or APD study is claimed for this heterogeneous case.

A separate 40-step, single-rank Nsight trace confirms **40 → 1** uploads of the
115,080,000-byte per-cell table: 4.6032 GB → 0.11508 GB. Those profiled times are
excluded from the speedup. This verifies transfer elimination separately from
whole-solver timing.

[Validation, paired results, traces and reproduction scripts](/home/simao/cardiacFoam-runs/ionic-gpu-heterogeneity-20261009/)
contain source manifests, library hashes and the strict per-field/per-state
comparisons. The retained case directory links to the user's backup filesystem
because the home quota cannot hold all snapshots.

![Paired solver times and overlapping propagation traces](/home/simao/cardiacFoam-runs/ionic-gpu-heterogeneity-20261009/heterogeneous-results.png)
