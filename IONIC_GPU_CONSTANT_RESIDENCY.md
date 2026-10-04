# Shared ionic CUDA constant residency, 2026-10-04

After the Euler fusion baseline `837e6ac0`, the shared
`batchedIonicCoreCUDA` helper retains uniform constants on the device while
their exact host contents remain unchanged. Previously every model uploaded
them on every tissue step. Current input/state/output transfer ordering and
ionic kernels are unchanged.

The helper compares an exact host snapshot before skipping an upload. This
handles edits made in place, identical contents at another address and
bit-pattern changes such as signed zero. It validates the constant-buffer
size. Free/reallocation invalidates the snapshot and resets state dirty flags
so fresh device storage requires an initial state upload.

This shared change applies to all callers of uploadConstants, including the
physiological batched ionic models. Heterogeneous per-cell constants still
use their original flatten/upload path; they are not cached by this change.

## Verification

Isolated build/test job 9989 rebuilt the CUDA ionic library and passed
`CUDA_CONSTANT_RESIDENCY_PASS` and the existing full Euler fusion parity
test. Tests exercise initial/repeated uploads, address-independent matching,
in-place edits, signed zero, downloaded device values, and free/reallocation.

Jobs 9990 and 9992 compared previous/new libraries under Euler/Godunov:
TNNP at 1,500 and 52,500 cells; TWorld and Gaur at 1,500 cells. All used dt
2 us, five substeps, 100 tissue updates, a discarded initial repetition and
one measured repetition, plus a separate Nsight run and unprofiled control.
Gaur uses its required myocyte tissue; the initial inherited epicardial input
was rejected before solving and corrected for job 9992.

All host/CUDA field checks passed. All eight paired CUDA saved-state files
were byte-identical across old/new libraries. Profiled/control fields were
identical. Each 100-update trace reduced host-to-device copies from 200 to
101: one uniform constants upload instead of 100, with voltage/initial-state
copies retained. Device-to-host copy counts remained 103. This is a 49.5%
reduction in H2D call count, not in transferred bytes or whole-solver time.

The short shared-node wall measurements did not establish a solver speedup;
CPU load and diffusion time changed between runs. Keep the transfer-count
result separate from a throughput claim. Compact comparison, metadata and
CSV evidence are under
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`.

The benchmark harness now accepts TNNPcompactBatched, TWorldcompactBatched and
GaurcompactBatched with model-specific default tissues and an explicit
`--tissue` override. No broad all-model physiological validation is claimed.

## Single-GPU scaling follow-up

Several MPI ranks currently create independent CUDA contexts on the same
GPU. Keep total cells, model, timestep and substeps fixed when comparing
decomposition levels. Measure whole-GPU work and critical-rank phase time;
do not multiply per-rank throughput by the number of ranks.

The next measurements distinguish repeated transfer/launch costs, shrinking
cell batches, scheduling/context overhead and CPU diffusion scaling. They
also guide whether heterogeneous-constant residency, larger GPU batches,
reduced support/rate materialization or a coordinated GPU-owner strategy is
worth implementing. Euler/Godunov remains the current numerical method.
