# Electrophysiology accuracy study — checked results

Checked 2026-10-05, approximately 16:10 UTC. This replaces the earlier partial
status snapshot. The objective remains CPU/single-GPU runtime at matched
numerical accuracy, with outer deltaT, ionic substeps/tolerances and MPI count
reported together. No matched-accuracy performance winner is declared yet.

## Completed temporal references

All 16 cases exported successfully: two meshes (1,500 and 52,500 cells), each
with Euler at 0.5/0.25/0.125/0.0625/0.03125 µs, Rush–Larsen at 0.125 µs,
and scalar RKF45 at outer 0.125 µs with two tolerance pairs. Each covers
10 ms, using TWorld's 93-state equations, Godunov coupling, implicit Euler
diffusion and CPU execution. Fixed methods use one ionic substep; RKF45 adapts
internally. These reference jobs did not use the GPU.

| Euler timestep halving (µs) | 52,500-cell max field Vm change (mV) | 52,500-cell max activation change (µs) | 1,500-cell max field Vm change (mV) | 1,500-cell max activation change (µs) |
|---|---:|---:|---:|---:|
| 0.5 → 0.25 | 1.94113 | 5.08051 | 1.89375 | 4.71996 |
| 0.25 → 0.125 | 0.973343 | 2.53725 | 0.931145 | 2.35878 |
| 0.125 → 0.0625 | 0.486747 | 1.26821 | 0.461263 | 1.17948 |
| 0.0625 → 0.03125 | 0.243232 | 0.633929 | 0.230092 | 0.589560 |

Voltage changes approach first-order scaling. These are successive-solution
changes at saved physical times, not exact-solution errors or a demonstrated
floor. The finest large-mesh pair still differs by one activated-cell mask at
10 ms; activation differences above compare cells activated in both runs.

At outer 0.125 µs, Rush–Larsen versus tighter RKF45 differs by only
0.0022065/0.00201374 mV in maximum saved-field voltage and
0.005899/0.005207 µs in activation on large/small meshes. Tightening RKF45 from
absTol/relTol 1e-10/1e-8 to 1e-12/1e-10 produces identical exported Vm,
ionic-current and activation results. That characterizes ODE-tolerance
sensitivity at this tiny outer step; it does not establish outer-step
convergence or tell us how RKF45 performs with a larger outer step. Accepted
and rejected adaptive-step traces remain unavailable.

## Spatial activation pilot and decomposition check

All three grids completed on 24 CPU ranks at outer/ionic dt 0.125 µs.
Activation uses fixed physical probes, cellPoint-interpolated Vm sampled every
5 µs and a linearly interpolated first zero-volt crossing.

| Grid | Cells | Activation at x=3.05 mm (ms) | Change from previous grid (µs) |
|---|---:|---:|---:|
| 175×75×1 | 13,125 | 3.773255 | — |
| 350×150×1 | 52,500 | 3.700630 | 72.6246 |
| 700×300×1 | 210,000 | 3.642305 | 58.3255 |

There is no spatial floor yet at that propagated probe. Near-stimulus probe
changes are nonuniform: the second probe changes 2.19 then 19.39 µs. The two
far probes at 10.05/18.05 mm do not activate within this 10 ms pilot.
Resampling 5 µs traces at 10/20 µs changes the propagated-probe event by at
most 0.411 µs across these grids, much less than the measured mesh changes;
this is a sensitivity check rather than a rigorous sampling error bound.

The full 10 ms medium-grid 24-versus-48-rank comparison passes the existing
field parity tolerances at all five saved times. Maximum differences are
1.209e-12 V for Vm, 2.451e-8 in stored ionic-current units, and 4.544e-15 s
for activation. Final per-state differences are retained in the JSON in model
units; no new aggregate state accuracy criterion is imposed. Different probe
sampling intervals are deliberately omitted from this decomposition comparison.

The stimulus implementation selects cells by their centres. From the actual
uniform geometry and box, the effective stimulated volumes are inferred as
2.258286, 2.228571 and 2.271429 mm³, respectively, even though the physical box
is unchanged. Its effective x extent also changes on the finest grid. Thus the
observed mesh trend includes stimulus discretization and cannot establish the
order of propagation discretization alone. This is a confounding factor, not
proof that stimulus selection explains all the measured changes. The derivation
is saved as stimulus-discretization.json; source is myocardiumDomain.C:448.

## Running, waiting and next

Earlier jobs 10109/10111/10113/10114/10116/10117/10118/10119 have left the queue;
completed exports and successful analysis logs are present. Slurm accounting is
disabled, so historical scheduler exit codes are unavailable.

- **10120 running:** finest 210,000-cell grid at 0.0625 µs on 48 CPU ranks,
  same physical setup, 10 ms and 5 µs probe sampling. This isolates timestep
  sensitivity on the finest mesh before assigning its activation shift to mesh
  refinement. No GPU allocation.
- **10121 waiting afterok:10120:** export full-field/state differences and fixed
  interpolated-probe activation changes into fine-dt-comparison.json and
  FINE_DT_RESULTS.md. Failure of the run will retain the success dependency.

Next assess that check, then choose an observable-specific reference/error
budget for CPU/GPU comparisons. A separate spatial sequence aligned to the
1.5 mm stimulus boundary, such as 280×120 → 560×240 → 1120×480, preserves the
current cell aspect ratio and nominal stimulus while removing this box-selection
confound. It is a proposed follow-up, not launched. Extend the physical horizon
if arrival at the far probes is required. GPU/CPU efficiency sweeps at
1/24/48/96 ranks follow on the selected fixed mesh; the larger mesh study need
not replace those comparisons. No production solver or ionic equations changed
in this results review.

## Evidence

- [Temporal ledger](/home/simao/cardiacFoam-runs/electrophysiology-gpu-accuracy-reference-20261005/STUDY_RESULTS.md), with JSON/CSV and physical-time comparisons.
- [Temporal activation plot](/home/simao/cardiacFoam-runs/electrophysiology-gpu-accuracy-reference-20261005/activation-convergence.png).
- [Spatial ledger](/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005/SPATIAL_RESULTS.md).
- [Spatial activation plot](/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005/spatial-activation-convergence.png).
- [Full 24-versus-48-rank check](/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005/decomposition-24-vs-48.json).
- [Study plan](GPU_EP_MATCHED_ACCURACY_PLAN.md).

Each case retains input/library hashes, finite validated compact exports, probe
traces, CPU-binding evidence and profiles. Generated large fields were pruned
only after validated exports; completed solver logs were compressed. The normal
install and /home/simao/cardiacFoam checkout remain untouched.
