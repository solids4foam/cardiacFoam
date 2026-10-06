> Scope update requested by the user: near-stimulus spatial convergence is
> diagnostic only. The 2% acceptance gate applies to downstream activation at
> 5.05–18.05 mm and fitted/central-segment CV. Keep both near-source probes and
> their measured discrepancies in the data, but do not block this study on them.
> Finish the existing half-step record, collect accuracy/runtime results, then
> return to GPU implementation development; no further near-source refinement.

# Accuracy and runtime of the existing optimized GPU solver

## Two distinct objectives

1. **Implementation acceleration:** compare CPU and GPU with identical mesh,
   method/coupling, outer timestep, ionic substeps, float64 precision and physical
   duration. Keep CPU rank allocation explicit and matched where comparing
   backend speed. With verified parity, report CPU/GPU total and ionic-phase
   time ratios. Reuse existing optimization/calibration evidence; new timings
   only cover the selected numerical operating points.
2. **Accuracy versus runtime:** change outer dt, ionic controls and integrator;
   track activation/CV differences against the accepted reference, their
   evolution as propagation proceeds, and cumulative cost over physical time.
   Retain only settings satisfying the user's 2% criterion and stability checks.
   Compare measured CPU/GPU time to that common accuracy target, including
   independent CPU RKF45. This ratio includes numerical-work changes and must
   not be called an isolated GPU implementation speedup.

Report both separately. Same-method parity shares accuracy across backends;
it does not establish accuracy relative to the converged reference. A speed
increase from larger dt is useful only when activation and CV remain accepted.
CPU timings selected from GPU winners measure those matched configurations;
they do not prove an untested global CPU optimum. Extend CPU timing only when
another accepted configuration could materially change the comparison.

## Starting point and scope

GPU fusion, constant residency, MPS/MPI calibration, block-size selection,
load scheduling and RHS power optimizations are completed. Start from
[the handoff](GPU_EP_HANDOFF.md) and its evidence links. Do not reopen those
fixed-work studies to rediscover diffusion dominance or the single-GPU MPI
plateau. Freeze `lib-integer-powers` for this study. Older calibration used
backward diffusion; the current Godunov reference explicitly uses Euler
implicit diffusion, so old fixed-work timings are not new accuracy speedups.

The user's current question is the fastest numerical operating point at2%
activation/CV accuracy, using the already optimized implementation. This adds
numerical convergence and adaptive-vs-fixed integration comparisons. It is
not a new kernel optimization or a fresh generic GPU benchmarking campaign.
Electromechanics,active tension,APD and physiological model-fidelity validation
remain outside the current execution.

## Reference acceptance

For each chosen quantity,require≤2% successive spatial change at small dt,
then≤2% change after halving dt on the finer grid. Divide by the finer
activation latency/CV; stimulus origin is0s. Missing events are unaccepted.
The10ms pilot already passes three activated local probes, with maximum
spatial1.601% and time0.0111% changes. Reuse it; do not refine its Euler
reference further. It lacks far activation and CV, requiring the new55ms
propagation window rather than another10ms accuracy campaign.

[Propagation protocol](GPU_EP_ACTIVATION_CV_STUDY.md): identical TWorld93-state
model,initial conditions,conductivity and source;20×3×1mm slab; candidate mesh
350×150×1=52,500cells. Reference sequence13,125/52,500/210,000cells on the parity-validated faster backend with24ranks,
Godunov/RL0.5µs,then finest-grid0.25µs. New physical probes are outside the
stimulus. Require all eight activation latencies, fitted central CV and four
central segment CVs to pass2%. Keep source-box discretization, sampling
sensitivity and fit residuals explicit. If reference fails,review/refine it;
do not spend a full candidate matrix against an unaccepted reference.

## Parity-guided accuracy matrix

Accuracy is a property of the numerical scheme/settings, not a different
quantity on CPU and GPU when their execution has validated parity. Evaluate
fixed-method convergence/accuracy once on the quicker backend. Validate new
coupling settings with focused paired checks; do not rerun all long numerical
cases for each backend.

Use five paired 4 ms upstroke checks: reference Godunov/RL 0.5 µs, plus
Godunov/SBDF2 Euler/RL 20 µs with 10 substeps. Require full saved field/state
parity at established tolerances. Compare equal-24-rank reference prefix cost
and select the quicker backend for the spatial/time reference sequence.
These checks establish the new parity scope; existing fusion/MPS/resource
studies remain reused.

Then run:
- Twelve GPU fixed-method accuracy cases: Godunov/SBDF2, Euler/RL,
  outer 2/10/20 µs, 1/5/10 substeps (fixed ionic dt = 2 µs).
- Six independent CPU scalar RKF45 cases at those outer timesteps, explicit
  absTol 1e-8 / relTol 1e-6. RKF45 is a different method and needs its own accuracy.
- At most four CPU fixed-method timing cases: the fastest accepted GPU setting
  per coupling/integrator, also providing long backend parity spot checks.

The reference is 55 ms on 13k/52k/210k with RL 0.5 µs and finest 0.25 µs;
24 ranks/private MPS if CUDA is selected. This replaces pending jobs 10171–10176
and the earlier duplicate 10 ms screens. Reference and fixed-method GPU
stages remain sequential on the one GPU. CPU RKF45 runs can execute separately.

Existing useful settings and the new substep plateau guide the small matrix.
Only add boundary/tolerance refinements justified by results, then repeat/scale
competitive accepted settings including 96 ranks. GPU binary, source equations
and parity thresholds stay unchanged.

## Evidence, selection and interpretation

Record activation andCV relative error,missing/failed propagation,numerical
failures separately from launch errors,finite saved states,Vm/state diagnostics,
total andionic advance+refresh/diffusion cost,actual ranks/one physicalGPU,
MPS mode,source/input/library hashes and CPU binding. Preserve compact exports
and traces;prune large generated meshes/fields afterward. Finished logs compress.

Two comparisons answer different questions: same dt/integrator for implementation
speed;fastest accepted dt/integrator for practical time-to-accuracy. State which
one a number represents. Single-run walltime differences do not justify a new
GPU optimization claim. The diffusion-to-ionic bottleneck shift withMPI was
already documented;phase profiles now explain changed workload and numerical
settings. Report critical-rank costs without adding maxima from different ranks.

GPU stages remain sequential. Source equations/kernel binaries remain fixed.
[Current jobs](GPU_EP_ACCURACY_STUDY_STATUS.md) and the evidence ledgers are
current authorities. [Paper design](GPU_EP_PAPER_STUDY_DESIGN.md) describes
possible extensions; it is not permission to launch every proposed experiment.
Historical chronological plan/status snapshots remain in git history.

## Outer-timestep boundary: required completion, not optional

[The complete timestep protocol](GPU_EP_TIMESTEP_PROTOCOL.md) supersedes treating
20 µs as the upper limit. The initial screen is followed by 40/100/200/500/1000 µs
until first rejection and a compatible intermediate check. Fixed ionic dt is
≤2 µs; RKF45 tolerances stay explicit. Automated GPU and CPU-RKF boundary stages
reuse measured points, and CPU selected timings wait for the enlarged GPU set.
The final answer is fastest measured accepted configuration plus tested dt
limits, not the fastest point in an incomplete ≤20 µs screen.
