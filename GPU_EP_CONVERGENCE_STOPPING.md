# Bounded temporal/spatial convergence and SBDF2 checks

The core study remains TWorld (93 states), 350×150×1 = 52,500 cells,
20×3×1 mm, with the same source, initial conditions and 10 ms horizon.
The user accepts microsecond activation differences for this study. Measure
accuracy versus runtime and finite-completion status; do not keep refining
references while postponing the CPU/GPU comparison.

## Stopping rule

Use the same observable at fixed physical locations. Compare successive
outer-timestep changes with successive spatial-grid changes, including source
box discretization. As a practical allocation-of-effort rule, stop further
temporal refinement when its change is at least ten times smaller than the
measured spatial change at the relevant activated probes, with a decreasing
refinement trend and no new numerical failure. This is an engineering heuristic,
not an exact-error bound or a declaration of a spatial plateau. Missing
activation remains separate. Voltage/state accuracy can have different limits.

Existing Euler data at the finest spatial grid support stopping:

| Probe x (mm) | Last mesh change (µs) | Timestep-halving change (µs) | Temporal/spatial ratio |
|---|---:|---:|---:|
| 0.65 | 1.16055 | 0.053069 | 0.0457 |
| 1.25 | 19.3914 | 0.063913 | 0.00330 |
| 3.05 | 58.3255 | 0.404062 | 0.00693 |

All activated pilot probes meet the effort rule. Stop additional Euler
reference refinement now. The 10.05/18.05 mm probes have not activated; they
cannot support a convergence conclusion. Cell-centre selection of the source
box changes its effective forced volume across grids, so the spatial effect
includes that discretization. Pure propagation order is not established.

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
3. CPU 24-rank selected spatial check: two additional SBDF2/RKF45 runs at
   13,125 and 210,000 cells, outer 2 µs, reusing the medium-grid result. This
   checks whether the spatial effect remains the main driver for the adaptive
   higher-order configuration. Fixed cellPoint probes use 20 µs sampling.
4. One-GPU SBDF2 Euler/RL at 2/10/20 µs and 10 substeps, six cases, after the
   currently running GPU serial campaign. GPU use stays sequential; the
   original 48-rank screen then follows.

Every new job has a 12-hour limit (scouts 15 minutes). Review convergence and
cost before adding more levels. If SBDF2/RKF45 temporal changes are already
small compared with its spatial changes, stop reference refinement and use
that budget on shortlisted CPU/GPU 1/24/48/96-rank timing repetitions. If ODE
error dominates, adjust ODE tolerances/substeps; if coupling error dominates,
reduce outer dt. A limited pilot cannot certify full-action-potential stability.

Source: setup/benchmark_sbdf2_accuracy.py under the GPU backend parity tutorial.
Cross-coupling comparisons explicitly allow only Godunov/Euler and
SBDF2/backward while preserving model, mesh, forcing, diffusion algorithm and
library guards. Ordinary parity/reference comparisons keep strict scheme guards.
