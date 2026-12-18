# Cellular ODE follow-up work

The [implementation plan](cellular-ode-plan.md) describes the CPU assembly
and its numerical acceptance criteria. This document records open work and
possible extensions for review. Keep the existing component interfaces until
a specific model or measurement demonstrates a need to change them.

## 1. Complete CPU verification

The nested solver migration passed 213 configuration checks and 14 selected
tutorial regressions. Native and prescribed-voltage traces matched the
previous build byte for byte. These comparisons establish migration parity
and can preserve earlier numerical errors.

- Run the remaining tutorial regressions on the final build. Record any
  missing build dependencies and distinguish skipped cases from failures.
- Repeat the long single-cell and 250 ms slab comparisons with feedback
  off and on. Use the [slab checks](../tutorials/electromechanicsProtocols/springSupportedSlab/README.md#optional-local-cell-parity-checks)
  and the [numerical acceptance criteria](cellular-ode-plan.md#numerical-acceptance-checks).
  Run `check_shared_reaction.py --long` with a fresh output directory to
  check Euler and Rush–Larsen refinement against RKF45. Compare voltage,
  calcium and tension at matched times and inputs.
- Add the dedicated cellular parity checks to automated regression runs.
  Keep short checks suitable for routine builds and schedule the longer
  refinement and slab cases separately. Include standalone and coupled
  solves, partial batches, composite regions, parallel execution, restart,
  pacing and invalid solver combinations.

## 2. Measure CPU cost before optimising

Compare the assembly branch with the development baseline on the same
machine, compiler, optimisation flags, mesh, time interval, output schedule
and thread count. Match the effective solver settings across dictionary
formats and check numerical agreement before comparing timings.

Measure ionic-only single cells and tissue first, including scalar adaptive
and fixed batched runs. Then measure coupled workloads with comparable
physics. Report feedback overhead separately where the baseline has no
equivalent feedback path. Record repeated wall times, reaction time where
available, batch width and peak memory. Profile reproducible regressions
before changing storage, dispatch or state transfers.

## 3. Resolve numerical questions independently

- **Aliev–Panfilov voltage ramp.** The scalar prescribed ramp advances by
  `rate * dt / 12.9` and the batched ramp by `rate * dt`. The discrepancy
  remains deliberately unresolved. Derive the expected change from the
  external voltage and time units. Test a known ramp and held voltage on
  both paths before correcting the conversion or updating references.
  Preserve the external PDE scaling.
- **Land stretch rate.** Compare standalone and assembled scalar and
  batched behaviour just below, at and just above both limits of ±20 s⁻¹.
  Check the conversion to ms⁻¹, the resulting tension and the previous
  accepted stretch after rejected trials and restart. Establish whether
  any discrepancy exists before changing the limiter.

## 4. Review pacing and local-cell extensions

- **Composite pre-pacing** is the first candidate. Define how each member
  selects its pacing protocol and initial state. Compare mapped states
  against separately paced populations and verify that restart skips
  pacing. Keep the existing rejection until these semantics are tested.
- **Local eikonal pre-pacing** needs a decision on the initial stretch,
  pacing history and state at activation. Keep it separate from composite
  pre-pacing. Consider named state access for inspecting local cell states.
- **Multiple local stimuli** can wait for a protocol that requires them.
  Specify pulse timing relative to activation and test stimulus edges
  across batch boundaries and restarts.

## 5. Resume CUDA work on suitable hardware

Review the GPU integration branch before changing device code. Check
allocation, device signal exchange, kernel ordering and handling of partial
batches. Verify actual device execution against CPU single-cell and slab
references with feedback off and on, including restart. Retain specialised
paths until their replacements pass parity checks, then review redundant
integration code for removal.

## 6. Extend only when a model requires it

- Document how a new component declares states, units, inputs, outputs,
  gate support and restart mapping. Include one standalone example and
  one same-stage exchange. T-World and LandNiedererTWorld provide the
  current bidirectional troponin example.
- For implicit assembled solvers, define and test the coupled Jacobian,
  including derivatives across component boundaries.
- For multirate coupling, specify how trial signals, error control and
  rejected steps stay consistent across different internal timesteps.
  Demonstrate convergence without a one-step feedback lag.
- For growth or other ODE models, first try the existing component
  interface. Keep model equations independent of the coupling and avoid
  dependencies between model families.
