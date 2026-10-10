**Common batched ionic backend — 10 October 2026**

All twelve physiological batched models and the manufactured monodomain wrapper
now inherit one backend lifecycle from `batchedIonicModel`: backend selection,
CUDA mirror ownership, uniform-constant residency, host-state invalidation,
allocation dimensions and state/support/rate IO synchronization. The shared CUDA
helper releases its buffers through RAII. Repeated model-level invalidation,
readback, import forwarding and explicit buffer cleanup have been removed.

Model classes keep their equations, CUDA launch routines, integrator behavior,
stimulus handling, units and execution options. TWorld retains its existing
readback profiling scope while delegating the actual synchronization. The
manufactured wrapper retains its specialized predictor buffers. No CUDA kernel,
model equation header or metadata definition changed.

Heterogeneity belongs to Bueno–Orovio, TNNP, ToRORd_dynCl and TWorld; their static
per-cell constants retain the validated residency mechanism. The other eight
models keep their uniform parameter contract. No new heterogeneity or tissue
presets have been introduced. Host/CUDA parity is the heterogeneous acceptance
gate for this work.

Completed validation uses isolated CPU-only and CUDA builds:

- 146 CUDA-build and 99 CPU-build dispatch checks across all thirteen wrappers:
  host/auto/CUDA selection as applicable, unavailable-device fallback/rejection,
  invalid backend/integrator rejection, and model-scope enforcement.
- 324 lifecycle cases pass, including empty/one/257-cell batches, all native
  tissue/sex presets, both integrators, solved/prescribed voltage, predictors,
  state replacement, imports, restart and malformed-state rejection.
- 48 heterogeneous cases pass for all four supported models, including all
  TWorld sex presets, region/gradient reconfiguration and storage invalidation.
- Memcheck and initcheck over both suites report zero errors. Full CUDA leak
  checking reports zero bytes leaked in zero allocations.
- Existing TWorld/Gaur RHS and Bueno/TNNP fusion/residency regressions pass.

The first cross-build coupled pair (Aliev–Panfilov, Godunov/RL, 1,500 cells,
4 ms, 2 µs outer step/five ionic substeps) has bitwise-identical Vm, current,
activation and all states at 2/4 ms. The remaining coupled follow-up is queued
as Slurm job **10826**, because the node's 192 CPU slots are fully reserved.
That follow-up compares the frozen pre-refactor and candidate CUDA libraries for
all eleven myocardial models in Godunov/SBDF2, plus the four models' native
heterogeneous cases: 30 pairs total, of which 1 is complete. Fabbri remains
covered by the model-API tests rather than a myocardial slab. The pending matrix
is not reported as passed. No new throughput gain is claimed for this refactor.

The refactor changes the layout of batched classes. Consumers that include
those model headers must be rebuilt with the new library. Restart formats and
the public ionic-model interface remain unchanged; the normal installation and
frozen prior libraries were preserved.

[Validation logs, source manifests, binary hashes and queued reproduction scripts](/home/simao/cardiacFoam-runs/ionic-gpu-common-backend-20261010/REPORT.md)
are retained durably on the user's backup filesystem. The queued job can restore
its frozen inputs if runtime scratch expires.
