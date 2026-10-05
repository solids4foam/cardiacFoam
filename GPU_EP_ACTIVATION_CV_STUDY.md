# Activation/CV propagation study and interpretation

Scope authorized by the user: activation time and conduction velocity (CV).
No APD work is launched. Use TWorld, identical initial/source/conductivity
settings, 20×3×1 mm domain and a common **55 ms** horizon. If any required probe
has no activation by 55 ms, record it as missing and extend every comparison
consistently before claiming acceptance.

## Measurements and the 2% gate

CellPoint-interpolated Vm, sampled every 20 µs, at x=2.05/3.05/5.05/8.05/
10.05/13.05/16.05/18.05 mm, y=1.25 mm, z=0.5 mm. Every point is outside the
x≤1.5 mm stimulus. Activation is the first zero-volt crossing, linearly
interpolated in time, measured from stimulus start at 0 s.

CV is apparent axial propagation speed. Record all adjacent-segment speeds.
Primary CV is the reciprocal slope of a least-squares t(x) fit over 5.05–16.05
mm, with its time-fit residual. Require the fitted CV and the four segments
within that interval to pass 2%; near-stimulus and near-end segments remain
diagnostics. This avoids inferring bulk CV from initial excitation delay or
from one probe. Record 40/80 µs resampling sensitivity separately.

Reference sequence on 48 reserved CPU ranks, one thread/rank:
- 13,125, 52,500 and 210,000 cells at Godunov/Rush–Larsen outer/ionic dt0.5µs.
- Finest grid at dt0.25µs, one substep, for timestep-halving verification.

The low-step RL reference is motivated by the completed 10 ms pilot: GPU RL
at0.5µs differs from fine CPU Euler by only0.001775ms in maximum saved-field
activation, versus0.009519ms for Euler at0.5µs. Its convergence over55ms and CV
must still be measured; these pilot differences are not substituted for that
check. The .5µs start and .25µs verification reduce reference cost compared
with blindly carrying the extremely small Euler step into longer runs.

Accept the medium52,500-cell mesh only if medium→fine spatial changes AND
fine-grid timestep-halving changes are≤2% for all eight activation latencies,
the bulk CV and all four central segment CVs, with monotone complete
propagation. If this fails, label refinement required. Do not label candidates
accepted against an unconverged or incomplete reference. Spatial changes
include the existing cell-centre source-box discretization.

## CPU/GPU comparisons

After reference exports, run CPU24 and GPU24 screening over the same55ms,
medium mesh and probe geometry. Godunov/Euler diffusion and SBDF2/backward
diffusion, batched Euler/RL at outer2/10/20µs with10substeps; add Euler/RL2µs with
one substep for both couplings. CPU also has scalar RKF45 at2/10/20µs with
absTol/relTol1e-8/1e-6. This is22CPU and16GPU cases, fresh outputs, each job
bounded by12hours. Include ionic advance+refresh, diffusion and total walltime.

The first screen measures practical configurations. Add fixed-ionic-dt controls
and refine the accuracy boundary only after the first results. Then repeat
competitive configurations and scale selected cases to1/24/48/96ranks. The
single physical GPU/privateMPS and benchmark lock remain unchanged. GPU stages
are sequenced behind existing GPU work. CPU reference cases run in sequence
rather than occupying four allocations concurrently.

Reports preserve CV/activation errors, missing events, failed cases, finite
outputs, normalized Vm errors, final state differences, phase profiles,
source/input/library hashes and CPU-binding evidence. Full fields/meshes are
pruned after validated compact exports; finished solver logs are compressed.

## Reasoning from the first GPU timings

10ms pilot, oneCPU rank plus oneGPU, float64, Godunov, one ionic substep:

| Integrator / dt | Wall(s) | Ionic phase(s) | Diffusion(s) | Maximum activation difference(ms) | Maximum relative field activation difference(%) |
|---|---:|---:|---:|---:|---:|
| Euler0.5µs |722.487|107.742|595.735|0.009519|0.095565|
| RL0.5µs |789.734|115.392|653.750|0.001775|0.017850|
| Euler2µs |221.057|27.040|185.594|0.040119|0.402771|

- Diffusion is82–84% of these serial-GPU walltimes. These are cumulative host
  phase times, not isolated CUDA kernel durations.
- Euler outer dt0.5→2µs reduces outer steps20,000→5,000. Ionic time improves
  3.98×; diffusion3.21×; total3.27×. Larger dt reduces PDE work as well as ODE
  calls, so this is algorithmic timestep gain, not a faster GPU kernel.
- RL has about5.4× less absolute activation difference at the same0.5µs outer
  dt, but about9.3% more walltime in these single runs. Of the67.247s walltime
  difference,58.015s is in diffusion and7.650s in ionic advance. Shared-node
  load and solver workload can affect the diffusion phase; the pair does not
  isolate an RL overhead of9.3%.
- All three have relative activation differences below2% among cells activated
  in both runs. Missing activation/mask differences and CV still prevent a
  full propagation acceptance claim.
- Prioritize larger acceptable outer steps and MPI diffusion scaling. As MPI
  reduces diffusion cost, measure whether ionic execution/transfers on oneGPU
  become dominant; do not extrapolate the serial phase split to24/48/96ranks.

Single-run walltimes are screening evidence. Paired repetitions and matching
resources are required for paper speedup claims. Same-method CPU/GPU parity
and fastest accuracy-constrained method comparisons answer different questions.

## Substep interpretation as more results complete

At outer2µs onGPU1, all of these10ms cases completed with finite saved outputs:

| Method | Substeps | Wall(s) | Ionic(s) | Diffusion(s) | Max activation difference(µs) |
|---|---:|---:|---:|---:|---:|
| Euler |1|221.057|27.040|185.594|40.119|
| Euler |5|274.679|79.858|186.121|15.038|
| Euler |10|335.902|141.388|185.771|11.937|
| RL |1|223.263|28.965|185.855|8.929|
| RL |5|284.495|89.510|186.112|8.857|

Here diffusion times are nearly equal, making the substep-cost attribution
clearer than the0.5µs pair. Euler5→10 costs22% more total time but only reduces
this activation difference21%; Euler1→10 costs52% more for a3.36× reduction.
RL1 has4.49× less activation difference thanEuler1 for~1% more walltime, and
has lower error and lower runtime thanEuler5/Euler10 in the completed pilot.
RL1→5 costs27% more walltime for only~0.81% reduction in the activation
difference (0.0723µs). Extra ionic substeps are therefore a poor use of runtime
for this RL/outer-step/observable combination. This suggests outer/PDE/coupling
or another discretization effect sets most of the residual; it is an inference,
not a proof of a universal error source. CV and55ms outcomes remain required.

IncludeRL2µs/n1 for both Godunov andSBDF2 in the longer campaign, rather than
using ten substeps everywhere. Snapshot of completed evidence:
`electrophysiology-work-precision-20261005/completed-gpu-pilot-interpretation.json`.
