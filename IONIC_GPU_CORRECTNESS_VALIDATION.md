**Validated ionic CUDA correctness checkpoint — 9 October 2026**

The changes fix shared host/device state ownership, finite zero-voltage GHK
evaluation for TWorld/ToRORd, Fabbri voltage prediction and initialized rate
diagnostics. CUDA dispatch is explicit through `batchedBackend auto|host|cuda`;
empty batches avoid zero-grid launches. Homogeneous models allocate per-cell
constant storage only when it is used. Model equations and fixed-step methods
otherwise retain the previous implementation.

Validation completed with OpenFOAM v2412, CUDA 11.5/sm_86 and one RTX 4000 Ada:

- 324 model-API cases: all twelve physiological models, native tissue/sex
  presets, Euler/Rush–Larsen, prescribed/integrated Vm, partial/empty batches,
  mutation/import/restart and the manufactured wrapper.
- Memory and uninitialized-access sanitizer gates: zero errors.
- 24 full-cycle model/integrator comparisons and 14 coupled 15 ms comparisons:
  pass at declared stable steps. Gaur/TNNP Euler at 2 µs failed numerically;
  their 0.4 µs regressions pass. Those trials are retained.
- Independent analytic-limit and existing RHS/fusion/cache tests pass.
- The accepted TWorld propagation gate remains satisfied: required activation
  0.324%, fitted CV 0.211%, central segments at most 0.283% against the existing
  finest reference.

Matched TWorld, 52,500 cells, 55 ms, Godunov/RL, outer 25 µs/four substeps,
24 ranks and one private-MPS GPU: median host/CUDA wall time 75.85/40.46 s
over three retained pairs (1.83–1.90× paired ratios). Ordinary OpenFOAM phase
profiling is enabled equally; no Nsight tracing is included. This is a
workload-specific backend comparison, not a before/after kernel speedup.

The measured library SHA256 is
`193423dbc6be31dda1f766cf071988ccf8d911cf82b8fc0d48f9a8a51a60b5de`.
Subsequent readability/license edits preserve its code tokens, apart from
redundant braces around a single return. The normal installation was preserved.

The complete [report and artifact ledger](/home/simao/cardiacFoam-runs/ionic-gpu-fixes-20261009/REPORT.md)
retain raw results, provenance, excluded build/setup/quota/timeout attempts,
the original state-loss reproducer, numerical summaries and waveform figures.
Portable model-API and numeric tests live under `src/ionicModels/tests`.

This checkpoint precedes heterogeneous constant-residency optimization. The
existing path still flattens and uploads the cell-constant table every update;
any replacement needs content/mutation and free/reallocation checks as well as
a measured coupled benefit. A CUDA backend is not universally the fastest
choice across CPU allocations, mesh sizes, models or hardware.
