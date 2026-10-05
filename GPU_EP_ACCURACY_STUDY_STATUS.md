# Electrophysiology accuracy study — checked results

Checked 2026-10-05 after completion of jobs 10120/10121. This replaces the earlier partial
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

## Finest-grid timestep check: completed

Jobs **10120 and 10121 completed**: the 210,000-cell Euler case at 0.0625 µs
on 48 CPU ranks exported all five snapshots and its analysis succeeded.
CPU bindings were verified. Neither job remains in the queue. The solver run
took 4003.894 s; this single walltime is not a paired performance comparison.

Halving outer/ionic dt from 0.125 to 0.0625 µs changes interpolated activation
at the three activated probes by **0.053069, 0.063913 and 0.404062 µs**.
At the propagated x=3.05 mm probe, the last mesh change (58.3255 µs) is about
144 times the timestep-halving change. This supports a substantially larger
spatial/stimulus-discretization effect at that location in this pilot. It does
not separate source discretization from propagation error or prove a universal
spatial/temporal floor. The two far probes still have no activation event.

The maximum Vm change across saved full fields is **0.472076 mV**, with maximum
saved-field RMS **0.0343601 mV**. At 10 ms, the maximum activation-time change
among cells activated in both runs is **1.268183 µs**, and six cells disagree
on whether activation has occurred. Local-probe convergence must therefore not
be substituted for full-field accuracy. These are differences between two
numerical solutions, not exact-solution error estimates.

Evidence: [finest-grid timestep report](/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005/FINE_DT_RESULTS.md)
and [full comparison JSON](/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005/fine-dt-comparison.json).
The original reference and analysis jobs have also left the queue, with
completed exports and successful analysis logs. Slurm accounting is disabled,
so historical scheduler exit codes are unavailable. No study jobs remain
running or waiting at this check.

The user accepts the measured microsecond activation sensitivity for proceeding.
Use the completed 0.03125 µs Euler output as the practical fixed-mesh reference
for measured accuracy-versus-runtime curves. Additional spatial refinement and
an acceptance-threshold question are not gates to running the sweep.
The primary objective remains efficiency at matched accuracy, including outer
deltaT, ionic substeps/tolerances and 1/24/48/96 ranks. A reference is not yet
formally accepted. Further spatial work can remain a separate study.

A separate spatial sequence aligned to the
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

## Core accuracy/runtime/stability campaign

The primary mesh remains 350×150×1 (52,500 cells), 20×3×1 mm, TWorld 93 states.
[Actual CPU accuracy-versus-runtime results](/home/simao/cardiacFoam-runs/electrophysiology-work-precision-reference-summary-20261005/WORK_PRECISION_RESULTS.md)
now compare all completed CPU methods to the fine Euler reference, rather than
only listing successive timestep differences. At 48 ranks, Euler 0.5 µs costs
420.053 s with activation difference 0.00951859 ms; RL 0.125 µs costs 744.604 s
with 0.000133079 ms; tight RKF45 costs 1769.517 s with 0.000138973 ms. These are
single runs with shared-node load and finite-reference uncertainty.

The fresh work/precision campaign adds larger outer timesteps, ionic substeps,
CPU/GPU comparisons and explicit failure tracking. See the final section of the
study plan and the campaign Slurm wrappers/manifests for exact configurations.
Source runner: setup/benchmark_work_precision.py under the GPU parity tutorial.
A 48-rank screening phase precedes shortlisted repeated 1/24/48/96-rank timings.
Full serial Euler/RL 0.5 µs cases are separate jobs so screening need not wait.

Submitted campaign jobs:
- 10160 GPU/private-MPS scout completed; real CUDA dispatch, finite exports.
- 10161 one-CPU Euler/RL 0.5 µs baselines, running at the launch check.
- 10163 one-rank GPU Euler/RL sweep, 20 configurations; submitted after the scout.
- 10162 48-rank CPU/GPU/RKF45 screen, 52 configurations; waits afterok:10167
  and for node capacity, serializing use of the one GPU.

[Live campaign](/home/simao/cardiacFoam-runs/electrophysiology-work-precision-20261005/README.md).
These new sweeps have not completed at this status checkpoint. No new GPU
accuracy/runtime winner is claimed from the short scout.

## Bounded SBDF2 and spatial follow-up

The user requests joint spatial/temporal convergence with a stopping decision,
and SBDF2 checks including adaptive RKF45. The existing Euler activation pilot
supports stopping further temporal refinement: temporal/spatial change ratios
at the three activated probes are 0.0457, 0.00330 and 0.00693. This is an
observable-specific effort decision, not proof of a spatial plateau.

[Stopping rule and exact cases](GPU_EP_CONVERGENCE_STOPPING.md).
[New evidence root](/home/simao/cardiacFoam-runs/electrophysiology-sbdf2-accuracy-20261005/README.md).

Submitted jobs (awaiting execution/results at this launch checkpoint):
- 10165: one-CPU SBDF2 batched Euler/scalar RKF45 setup scouts.
- 10166: 24-rank, 17-case SBDF2/Godunov/RKF45 fixed-mesh study after 10165.
- 10168: two additional SBDF2/RKF45 spatial grids after 10166, reusing medium.
- 10167: one-GPU six-case SBDF2 Euler/RL study after 10165 and GPU serial 10163.
- Original 48-rank screen 10162 now waits for 10167, preserving sequential GPU use.

Run time limits bound the new work. Both schemes remain explicit in reports;
SBDF2 uses backward diffusion. Comparisons retain physical-input guards and
include current refresh in ionic cost. Numerical source/equation code is unchanged.

## User-defined 2% convergence acceptance

The user now sets ≤2% spatial change at small dt, followed by ≤2% change on
halving dt. Existing Euler spatial/temporal data pass at the three activated
pilot probes (maximum 1.601334% spatial and 0.011092% temporal). This supersedes
previous statements requiring an unspecified threshold or a ten-to-one effort
rule. Accept the 52,500-cell mesh for these 10 ms activation observables and
stop extra Euler reference refinement. Missing far-probe events remain unaccepted.

[Acceptance report](/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005/ACTIVATION_2PCT_CONVERGENCE.md).
[Paper design and next tests](GPU_EP_PAPER_STUDY_DESIGN.md).
SBDF2 setup scouts passed on both batched Euler and scalar RKF45; CPU/GPU
sweeps await their dependencies/resources. Spatial job 10168 will now also run
the finest grid at half dt (1 µs) after its 2 µs spatial comparison. No existing
run is cancelled. Reference-summary plots now include relative activation
error against walltime with a 2% guide, and normalized Vm RMS is retained in JSON.

## Activation/CV55ms study launched

User selected activation andCV, and requests interpretation of results. New
protocol uses eight interpolated probes outside the stimulus, a bulk t(x) CV
fit over5.05–16.05mm and the four central segment speeds. Apply≤2% spatial
change then≤2% finest-grid timestep-halving change to all required quantities.

-10170 propagation setup/geometry/export scout passed (CPU1,RL0.5µs,20µs duration).
-10171/10172/10173: sequential CPU48 reference meshes13,125/52,500/210,000,
 Godunov/RL0.5µs,55ms; the first awaits scheduler capacity at launch.
-10174: finest-grid0.25µs verification after10173.
-10175: CPU24 twenty-two candidate configurations after reference exports.
-10176: GPU24 sixteen candidate configurations after reference exports and
 existingGPU screen10162 exits, preserving sequential one-GPU use.

Candidates refuse to start if the reference does not pass the activation/CV2%
gate. [Live propagation report](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/PROPAGATION_RESULTS.md).
[Protocol and actual timing interpretation](GPU_EP_ACTIVATION_CV_STUDY.md).

Seven completed10ms GPU cases now support a more specific inference: at2µs,
RL/n1 costs223s versus221s Euler/n1 and has4.49× lower activation difference.
RL/n5 costs284s with only0.81% less activation difference thanRL/n1. Include
RL/n1 in the55ms study. Current serial-GPU diffusion accounts for82–84% of
walltime; larger acceptable outer steps and MPI diffusion scaling are priorities.
These pilot conclusions do not certify CV or the longer horizon. CPU/GPU pilot
jobs continue; no source equations or normal installation were changed.
