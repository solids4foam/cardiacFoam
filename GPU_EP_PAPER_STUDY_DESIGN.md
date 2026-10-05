# Accuracy-constrained CPU / single-GPU electrophysiology study

Question: on a spatially characterized mesh, which solver configuration gives
the lowest walltime while keeping the selected electrophysiology quantities
within 2% of a refined numerical reference, and why does that configuration win?
Separate implementation parity, numerical accuracy and physiological-model
fidelity. The present study addresses the first two.

## 1. Reference and convergence acceptance

At small dt, refine space and require ≤2% successive change in every required
quantity. Then halve dt on the finer grid and require ≤2% change again. Use
the finer solution as the relative-change denominator. For activation, use
latency from the common stimulus start. Missing events are not accepted.

Current 10 ms TWorld pilot passes at three activated fixed physical probes:
52,500→210,000 cells at 0.125 µs changes activation by 0.105/1.561/1.601%;
finest-grid timestep halving changes it by 0.0048/0.0051/0.0111%.
Choose 350×150×1=52,500 cells on the 20×3×1 mm slab for current timing sweeps.
The CPU Euler .03125 µs solution on this mesh is the existing finer temporal
reference. Its last-halving sensitivity is recorded separately.

For publication-level propagation results, extend the common horizon until
all required probes activate. A 55 ms pilot is a candidate based on the old
benchmark duration, not a guarantee of activation. Repeat the same spatial/
temporal acceptance test over that common horizon. Add at least two probes
outside the stimulated region for conduction velocity. APD90 needs a separate
run long enough to include repolarization. The present 10 ms pilot cannot
supply these claims. Keep initial/prepaced states identical across methods.

The stimulus box selects cell centres; its effective volume changes on current
grids. Report that discretization explicitly. A source-aligned grid control
can distinguish source discretization from propagation error if the paper
claims spatial order. It is not needed to reopen the already accepted local
activation pilot.

## 2. Numerical comparisons with two independent controls

Compare Godunov/Euler diffusion against SBDF2/backward diffusion, with identical
geometry, conductivity, source, initial conditions and solver tolerances.
For each coupling compare batched CPU/GPU Euler and Rush–Larsen, and scalar CPU
RKF45. RKF45 is the adaptive ODE integrator; it does not set the outer PDE dt.
SBDF2 with first-order ionic updates is not automatically globally second order.
Measure order from timestep halving and examine stimulus/startup effects.

Use two complementary sweeps:

| Sweep | Outer dt | Ionic control | Purpose |
|---|---|---|---|
| Practical settings | .5, 1, 2, 5, 10, 20 µs, then refine near the acceptance boundary | fixed substep counts, initially 1/5/10 | Find the useful accuracy/runtime/stability range |
| Coupling isolation | same outer ladder | fixed ionic dt, initially .5 µs; n=1/2/4/10/20/40 | Attribute changes to the outer/coupling step rather than coarsening both steps together |
| Ionic isolation | selected outer dt | increase substeps; tighten RKF45 absTol/relTol | Establish whether ionic integration is limiting accuracy |

The .5 µs fixed ionic dt is a working control supported by the completed CPU
Euler run, not an assertion that it is sufficient at every outer step.
Confirm against tighter ionic settings at shortlisted configurations.
For RKF45 use explicit tolerance pairs (initially 1e-8/1e-6, checked against
1e-10/1e-8) and check outer dt convergence independently. Actual accepted/rejected
step counts and RHS-call distributions require instrumentation; currently the
runner records tolerances, not those internal counts.

The already submitted coarse screening is an initial sample of this design,
not the complete matrix. Add 1/5 µs and fixed-ionic-dt controls adaptively near
observed transitions, rather than launching every combination blindly.

## 3. Observables and stability

Primary: maximum/mean activation-latency change at declared probes, with 2%
acceptance and missing events tracked separately. For propagation extensions,
add conduction velocity from arrival differences outside the stimulus and
APD90; test their 2% convergence independently. Activation acceptance alone
does not certify a full waveform or all state variables.

Secondary: Vm trace/field RMS and maximum error, normalized to a documented
reference voltage excursion. Do not divide by instantaneous Vm near zero.
Retain final per-state errors with model-appropriate units/scales.

Record completed duration, finite outputs, missing activation and growing
voltage/state excursions. Classify numerical failures separately from launch,
backend or export failures. Report the largest *tested* timestep satisfying
accuracy and stability criteria, alongside failed/too-inaccurate points.
Do not infer unconditional stability from a short completed case. Thresholds
and checks for waveform/state criteria must be stated separately from the
user's activation criterion.

## 4. Hardware and algorithmic comparisons

First use identical coupling/dt/substeps/precision to establish CPU/GPU parity
and isolate implementation speed. Then let each backend choose its fastest
settings under the same declared accuracy criteria. This answers whether an
adaptive CPU method can outperform fixed-step GPU execution at useful accuracy.
Include batched CPU as well as scalar RKF45, so batching is not confused with
GPU acceleration.

Use 1/24/48/96 MPI ranks, one thread per rank, and exactly one physical GPU for
all GPU rows. Report CPU slots and MPS configuration, never interpret MPI rank
count as GPU count. Profile total walltime, ionic advance plus refresh,
diffusion, and GPU transfers/kernel execution where the available profiler
supports them. Preserve separate resident-ionic and full-solver measurements
so a faster kernel is not automatically claimed as an equal end-to-end gain.

Screen cheaply, then repeat only competitive configurations (warm-up plus
at least three measured paired runs, alternating order) with reserved CPU
bindings. Report median and observed spread; shared-node load is recorded.
Freeze source/build/input hashes. Use fresh outputs, avoiding the stale copied
case problem identified in the old benchmark report.

## 5. Figures and paper contribution

1. Mesh-refinement and timestep-halving plots with the 2% threshold and explicit
   missing-event markers.
2. Work/precision curves: walltime versus activation/CV/APD error, showing valid,
   inaccurate and failed cases; mark the fastest measured acceptable setting.
3. Runtime breakdown and speedup versus 1/24/48/96 ranks on one GPU.
4. Accuracy and cumulative ionic/diffusion cost versus physical time.
5. Model-complexity and batch-size comparisons: Bueno–Orovio, TNNP, Gaur and
   TWorld, each with its own reference and acceptance checks. Repeat on at
   least one larger mesh before generalizing beyond the current batch size.
6. Optimization ablations using identical numerical settings: original versus
   optimized RHS/kernels, and MPS on/off where measured.

The paper's contribution would be the validated batched optimizations and
measured choice of CPU/GPU integration/coupling settings under a common accuracy
constraint, with an explanation of single-GPU MPI limits. Quantify gains and
crossovers after measurements; a speedup number alone is not the study result.

## Immediate execution: use the completed GPU work

The validated kernel, fusion, MPS, model/batch and MPI studies are already
complete. They supply implementation evidence and the qualified hardware
conclusions for the paper; do not repeat them as part of numerical screening.

[Current protocol](GPU_EP_ACTIVATION_CV_STUDY.md) is the sole new propagation
campaign. The 55 ms reference establishes activation/CV acceptance. A parity-guided
matrix measures fixed-method accuracy once on GPU (12 cases), scalar RKF45
independently on CPU (6 cases), and CPU timings only for selected competitive
fixed settings. The numerical control uses fixed ionic dt = 2 µs. Add only accuracy-boundary or ODE-tolerance checks justified
by these results. Earlier overlapping pending 10 ms matrices were cancelled.

The broader ladders/model/mesh/ablation figures above are possible paper
extensions, not a current launch list. User-selected primary quantities are
activation and CV; no APD work is launched. Evaluate the optimized implementation's
numerical operating point first, then repeat/scale only competitive settings.
