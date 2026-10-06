> Scope update requested by the user: near-stimulus spatial convergence is
> diagnostic only. The 2% acceptance gate applies to downstream activation at
> 5.05–18.05 mm and fitted/central-segment CV. Keep both near-source probes and
> their measured discrepancies in the data, but do not block this study on them.
> Finish the existing half-step record, collect accuracy/runtime results, then
> return to GPU implementation development; no further near-source refinement.

# Activation/CV accuracy study using the optimized GPU solver

This study selects numerical settings for the existing optimized implementation.
It does not repeat fusion, block-size, constant-residency or MPS calibration.
Those results and the known diffusion/ionic bottleneck shift are linked from
[the handoff](GPU_EP_HANDOFF.md).

## What is new

Measure the largest useful outer timestep and cheapest ionic integration that
preserve activation and conduction velocity (CV) within the user's 2% criterion.
Compare Godunov with SBDF2, and batched CPU/GPU Euler and Rush–Larsen with scalar
CPU RKF45. The optimized kernel binary stays fixed. Increasing dt changes solver
work; such a speedup is not a new GPU kernel gain.

The 10 ms pilot already characterizes temporal convergence and local spatial
activation. Its far probes have not activated, so the remaining distinct
measurement is propagation/CV over a common 55 ms horizon. No APD cases are
included.

## Geometry, observables and acceptance

TWorld, 93 states; 20 × 3 × 1 mm slab; unchanged conductivity, source and initial
states. Candidate mesh: 350 × 150 × 1 = 52,500 cells. All cases use identical
physical conditions and float64.

Sample cellPoint-interpolated Vm every 20 µs at x = 2.05, 3.05, 5.05, 8.05,
10.05, 13.05, 16.05 and 18.05 mm, with y = 1.25 mm and z = 0.5 mm. All points
are outside the stimulus. Activation is the first zero-volt crossing, linearly
interpolated in time and measured from stimulus start at 0 s.

Record adjacent-segment apparent axial CV. Primary CV is the reciprocal slope
of a least-squares t(x) fit over 5.05–16.05 mm, with its time-fit residual.
Require the fitted CV and all four central segment CVs to pass 2%; source-near
and end-near segments are diagnostic. Resampling at 40/80 µs quantifies sampling
sensitivity separately.

Reference sequence on 24 reserved ranks, one thread per rank:

1. A focused CPU/GPU upstroke check establishes parity for the reference and
   Godunov/SBDF2 Euler/RL settings. Use the quicker measured reference backend.
2. 13,125 → 52,500 → 210,000 cells, Godunov/Rush–Larsen, outer/ionic dt = 0.5 µs.
3. Finest grid at dt = 0.25 µs, one substep.

Use the final spatial pair and timestep-halving pair. All eight activation
latencies, fitted CV and central segment CVs must change by ≤2%, using the finer
value as denominator. Missing events never pass. If this gate fails, review the
reference before launching candidates. If 55 ms misses an event, extend the
common horizon consistently. Source-box cell-centre discretization is part of
the measured spatial effect and is retained in the report.

## Small candidate matrix

Measure fixed-method accuracy on the GPU, then inherit that accuracy on CPU
only within validated parity. Do not repeat the complete long fixed-method
matrix on both backends.

| Work | Cases | Purpose |
|---|---:|---|
| CPU/GPU parity | 5 paired 4 ms checks on 24 ranks | Reference RL 0.5 µs; Godunov/SBDF2 Euler/RL at 20 µs / 10 substeps; includes stimulus switching and upstroke |
| Fixed-method GPU accuracy | 12 long cases | Euler/RL, both couplings, outer 2/10/20 µs with 1/5/10 substeps; fixed ionic dt = 2 µs |
| Adaptive CPU accuracy | 6 long cases | Scalar RKF45, both couplings, outer 2/10/20 µs, absTol 1e-8 / relTol 1e-6 |
| Selected CPU timings | At most 4 long cases | Cheapest accepted GPU setting per coupling/integrator; measure CPU cost and verify long backend parity |

This avoids the former full 18-CPU/12-GPU duplicate fixed-method product.
The reference selector uses an equal-allocation upstroke prefix, informed by
previous calibration; it is a practical scheduling choice, not a universal
hardware ranking. The optimized implementation remains fixed.

The older backup's 20 µs / 10-substep Rush–Larsen setting is reused as a starting
point, not as a current reference on this smaller mesh. Tighten controls or
bracket the accuracy boundary only if needed. Repeat/scale only accepted
competitive configurations to 1/24/48/96 ranks afterward.

Godunov uses implicit Euler diffusion; SBDF2 uses backward diffusion and current
refresh. Measure the combined scheme; first-order ionic updates do not guarantee
second-order global accuracy. Ionic phase cost includes advance and refresh.
GPU stages are sequential, use the existing private MPS setup and one GPU, and
retain allocation-aware CPU binding.

## Numerical observations that guide selection

Completed 10 ms GPU runs at outer dt = 2 µs:

| Method | Substeps | Wall (s) | Ionic phase (s) | Diffusion (s) | Max activation difference (µs) |
|---|---:|---:|---:|---:|---:|
| Euler | 1 | 221.057 | 27.040 | 185.594 | 40.119 |
| Euler | 5 | 274.679 | 79.858 | 186.121 | 15.038 |
| Euler | 10 | 335.902 | 141.388 | 185.771 | 11.937 |
| Rush–Larsen | 1 | 223.263 | 28.965 | 185.855 | 8.929 |
| Rush–Larsen | 5 | 284.495 | 89.510 | 186.112 | 8.857 |

These are differences from the fine Euler solution, not exact errors. Rush–Larsen
with one substep has 4.49× less activation difference than Euler with one, for
about 1% more runtime. Five Rush–Larsen substeps cost 27% more walltime for only
about 0.81% less activation difference. This is new numerical-setting evidence
supporting a cheaper ionic control; it is not a new fusion or MPS result.
Confirm it over the longer horizon and with CV before selecting a winner.

Serial GPU diffusion dominance was known from prior calibrated studies. The new
phase profiles explain dt/substep cost and help choose numerical settings; they
do not motivate another generic MPI/GPU benchmark. At higher decomposition the
previous work already showed ionic advancement becoming dominant. Keep those
results and their mesh/model/settings qualifications.

## Evidence and active jobs

[Current status](GPU_EP_ACCURACY_STUDY_STATUS.md) is the job authority.
[Live propagation ledger](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/PROPAGATION_RESULTS.md).

The former pending CPU-reference/full-duplicate plan (10171–10176) was cancelled
and replaced with parity-guided reference generation and GPU-only fixed-method
accuracy. Job 10161 remains the already requested CPU serial control. GPU serial
10163 finished all 20 attempts: 16 completed, four coarse one-substep cases
produced nonfinite Vm. Its launcher later failed after a shared-file edit;
exported evidence is retained and MPS shutdown was verified. All new jobs use
frozen source/templates/launcher copies. Current job IDs are in the status file.

Preserve activation/CV errors, incomplete/failed propagation, normalized Vm and
state diagnostics, total/phase cost, source/input/library hashes, bindings and
compact exports. Compress finished logs and prune generated fields afterward.
Single-run screening does not replace paired repetitions for paper speedups.

Targeted supplement from pilot evidence:GPU job10241 adds onlyEuler/RL
Godunov20µs/n5 after the main12cases. Their10ms walltimes35.114/36.524s and
activation differences1.496%/0.867% are promising, but55msCV remains untested.
Append both records before selectedCPUtiming10239;its dependency now points
to10241. This is an accuracy-frontier refinement,not newkernel calibration.
