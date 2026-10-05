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

## SBDF2 and adaptive RKF45 extension

Use the existing SBDF2 coupling with `backward` diffusion ddt. Scalar TWorld
supports the supplied voltage rate and ionic-current reevaluation required by
this coupling; verify the actual path with a scout. Batched Euler/Rush–Larsen
also support the path. Measure the combined scheme's empirical convergence;
do not infer global second order from the coupling's name. Include both ionic
advance and ionic-current refresh in ionic cost.

Bounded additional campaign:
1. CPU one-rank scouts: batched Euler and scalar RKF45, SBDF2, 20 µs physical
   duration, outer 2 µs. Require finite fields/states and one ionic refresh per
   outer step.
2. CPU 24-rank fixed-mesh study, 17 cases: RKF45 with Godunov and SBDF2 at outer
   0.5/1/2/10/20 µs and absTol/relTol 1e-8/1e-6; SBDF2 batched Euler/RL at
   2/10/20 µs with 10 substeps; tighter SBDF2/RKF45 tolerance check at 2 µs,
   1e-10/1e-8. Compare 2→1→0.5 µs for the same method and coupling, alongside
   differences from the existing fine Euler reference.
3. CPU 24-rank selected spatial check: two additional SBDF2/RKF45 spatial runs at
   13,125 and 210,000 cells, outer 2 µs, reusing the medium-grid result. This
   Then halve the finest-grid dt to 1 µs as required by the acceptance rule. This
   checks whether the spatial effect remains the main driver for the adaptive
   higher-order configuration. Fixed cellPoint probes use 20 µs sampling.
4. One-GPU SBDF2 Euler/RL at 2/10/20 µs and 10 substeps, six cases, after the
   currently running GPU serial campaign. GPU use stays sequential; the
   original 48-rank screen then follows.

Every new job has a 12-hour limit (scouts 15 minutes). Review convergence and
cost before adding more levels. If the required SBDF2/RKF45 spatial and temporal
changes pass 2%, stop reference refinement and use
that budget on shortlisted CPU/GPU 1/24/48/96-rank timing repetitions. If ODE
error dominates, adjust ODE tolerances/substeps; if coupling error dominates,
reduce outer dt. A limited pilot cannot certify full-action-potential stability.

Source: setup/benchmark_sbdf2_accuracy.py under the GPU backend parity tutorial.
Cross-coupling comparisons explicitly allow only Godunov/Euler and
SBDF2/backward while preserving model, mesh, forcing, diffusion algorithm and
library guards. Ordinary parity/reference comparisons keep strict scheme guards.
