> Scope update requested by the user: near-stimulus spatial convergence is
> diagnostic only. The 2% acceptance gate applies to downstream activation at
> 5.05–18.05 mm and fitted/central-segment CV. Keep both near-source probes and
> their measured discrepancies in the data, but do not block this study on them.
> Finish the existing half-step record, collect accuracy/runtime results, then
> return to GPU implementation development; no further near-source refinement.

# Bounded temporal/spatial convergence and SBDF2 checks

The core study remains TWorld (93 states), 350×150×1 = 52,500 cells,
20×3×1 mm, with the same source, initial conditions and 10 ms horizon.
The user accepts microsecond activation differences for this study. Measure
accuracy versus runtime and finite-completion status; do not keep refining
references while postponing the CPU/GPU comparison.

## User-defined stopping rule: 2%

This supersedes the earlier ten-to-one effort heuristic. For each chosen
observable Q, define change as 100·|Q_coarse−Q_fine|/|Q_fine|. For activation,
use latency from the common stimulus start, rather than a shifted clock value.
Missing activation or a zero denominator is unavailable, never a zero error.

1. Refine space at a sufficiently small outer/ionic timestep.
2. Require successive spatial change ≤2% at every required activated probe.
3. Halve timestep on the finer grid and require change ≤2% for the same probes.
4. Accept practical convergence for those observables and stop refinement.

| Probe x (mm) | Spatial change (%) | Timestep-halving change (%) |
|---|---:|---:|
| 0.65 | 0.105166 | 0.004809 |
| 1.25 | 1.560667 | 0.005144 |
| 3.05 | 1.601334 | 0.011092 |

These compare 52,500→210,000 cells at 0.125 µs and finest-grid
0.125→0.0625 µs, using fixed physical cellPoint-interpolated probes. All three
activated pilot probes pass. Use **52,500 cells for the current activation
benchmark**. The existing even finer Euler solution on that mesh remains the
practical reference for time/accuracy sweeps. Stop further Euler reference
refinement. This is convergence to the user's tolerance for these quantities,
not proof of a universal error floor or asymptotic spatial order.

The 10.05/18.05 mm probes have not activated in 10 ms. They and conduction
velocity/APD need a longer horizon before acceptance. The effective stimulus
region changes with cell-centre box selection and is included in the spatial
effect. Voltage/state quantities require their own declared, meaningful norms.

[Measured 2% decision](/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005/ACTIVATION_2PCT_CONVERGENCE.md).

## Current execution

The separate 10 ms SBDF2 extension was superseded and its pending jobs cancelled
because it overlapped the 55 ms activation/CV study. Do not relaunch its broad
matrix or spatial sequence. Setup scouts remain valid evidence that the selected
models support SBDF2/current refresh, not accuracy or performance conclusions.

[Current propagation protocol](GPU_EP_ACTIVATION_CV_STUDY.md) applies the same
2% gate to activation and CV, with a low-step Rush–Larsen mesh sequence and
finest-grid timestep halving. Godunov/SBDF2 candidate settings use the existing
optimized implementation. Tighten RKF45 tolerances, ionic steps or the outer
timestep only when the accepted-accuracy comparison requires it. Additional
fixed-work GPU, fusion or MPS calibration is not part of this convergence study.
