# CUDA Euler fusion parity

### Model lifecycle and backend selection

`IonicLifecycle` exercises the actual runtime model APIs for all twelve
physiological models and the manufactured monodomain wrapper. It covers Euler
and Rush–Larsen, prescribed/integrated voltage, empty/one/257-cell batches,
all native tissue presets and TWorld sex presets, voltage prediction/current
refresh, state replacement after device use, shape rejection, checkpoint
restore, partial field imports and native heterogeneous initialization.
TWorld/ToRORd zero-voltage checks also require finite scalar rates.

Build `src/ionicModels/tests/IonicLifecycle` with a CUDA library. Run
`testIonicLifecycle -case <257-cell mesh case>` in a GPU allocation; the case
needs ordinary `controlDict`, `fvSchemes`, `fvSolution`, a blockMesh-generated
257-cell mesh, and its initial time directory. Success prints
`IONIC_LIFECYCLE_PASS cases=324`. This target requires actual CUDA execution.
The checked-in fixture and `IonicLifecycle/Allrun` provide that mesh.

`BackendSelection` builds against either a CPU or CUDA library. Run
`testIonicBackendSelection host|auto|cuda [integrator]` to verify dispatch.
Unavailable explicit CUDA, invalid backend names and invalid integrators must
fail. An automatic CPU fallback must not print a CUDA execution marker.

`IonicProtocol` compares host and CUDA state/current evolution over two applied
S1 stimuli (two seconds of spontaneous activity for Fabbri). For example,
`testIonicProtocol TWorld rushLarsen 2e-6`. This is a backend correctness test;
the timestep must be stable for the model/integrator, and the run is not a
throughput benchmark or a numerical-convergence certificate. `TRACE` voltage
columns use the model signal's mV units.

`IonicNumerics/IonicNumerics.C` checks the shared GHK removable limit against
an independent long-double reference, including zero, tiny signed arguments,
the series switch and equal concentrations. It can be compiled with a standard
C++ compiler and include paths to `ionicModel/` and `genericWriter/`.

`GrandiBoundary` reproduces and checks the late-sodium, calcium activation
and zero-voltage GHK removable limits across scalar, host-batched and CUDA
evaluation, including actual Rush–Larsen updates. See its README and the
separate baseline correction report.

`IonicGhkBoundary` checks TNNP and Trovato scalar, host-batched and CUDA
equations at zero/near-zero voltage against independent finite GHK limits,
plus full rates/support and actual Rush–Larsen state updates. See its README
for fixtures, tolerances and baseline reproduction instructions.

`TnnpFixedVoltageReuse` compares full and reused TNNP voltage-gate support
through repeated CUDA Rush–Larsen updates, including native/blended tissue,
zero-voltage and branch-boundary cells, fresh first evaluations and changed
inputs between outer steps. See its README for the direct parity contract.

`TrovatoFixedVoltageReuse` compares full and selectively reused Trovato
coefficients while retaining fresh RyR release, calcium/CaMK and `nca` terms.
Its README describes the 46-state/61-support contract and uniform parameter
fixtures; Trovato has no native heterogeneity fixture.

### Kernel fusion

`TNNPEulerFusionParity.C` compares the original separate TNNP GPU RHS/Euler
kernels with the fused execution. It checks every state, rate and compact
support value at each update, then current extraction. Cases include 257
cells (a partial block), heterogeneous constants, internal/external voltage
integration and a host-state roundtrip.

It also tests the shared uniform-constant residency cache: initial/repeated
uploads, identical contents at a different address, in-place edits, signed
zero changes, device contents, and invalidation on free/reallocation.

After building CUDA-enabled libionicModels, select its library path and a
matching CUDA_HOME, then run:

```bash
wmake src/ionicModels/tests
"$FOAM_USER_APPBIN/testTNNPEulerFusion"
```

Run in a GPU-visible allocation. Success prints
`CUDA_CONSTANT_RESIDENCY_PASS` and `TNNP_EULER_FUSION_PARITY_PASS`; failure exits
nonzero. This target requires
CUDA and is not part of the ordinary CPU library build.

`TWorldEulerRhs/TWorldEulerRhsParity.C` checks TWorld's intermediate Euler
RHS specialization against full-support GPU evaluation and the independent
scalar evaluator over 100 updates. It covers 257 cells, all three tissue
and sex settings through heterogeneous constants, internal/external voltage,
stimulus onset/offset and a host-state roundtrip. A second input set varies
voltage from -90 to 40 mV, activated sodium gates and junctional/subsarcolemmal
calcium/sodium to exercise the fixed integer powers. Every state, rate and
current is checked. Unused intermediate gate support stays untouched; the
final full-support evaluation is checked separately.

```bash
wmake src/ionicModels/tests/TWorldEulerRhs
"$FOAM_USER_APPBIN/testTWorldEulerRhs"
```

Success prints `TWORLD_EULER_RHS_PARITY_PASS`. Select the candidate CUDA
library in both `FOAM_USER_LIBBIN` and `LD_LIBRARY_PATH` when building and
running these tests.

### Resident TWorld Euler timing

`TWorldEulerPerformance` measures the existing fused Euler kernels with resident
data and prescribed voltage, excluding diffusion, initialization and final host
downloads. Build it with `wmake tests/TWorldEulerPerformance` from `src/ionicModels`
in a configured CUDA environment. For example:

```bash
testTWorldEulerPerformance 52500 50 3 1 final-states.bin
```

Arguments are cells, tissue updates, retained repeats, warmups and a raw final
state file. Five ionic substeps are used. Run on a reserved Slurm CPU and retain
library hashes with timing. CUDA-event and host times are printed as CSV. This
isolated workload does not establish MPI/PDE performance; see
[the paired results](../../../TWORLD_GPU_RHS_SCHEDULING.md).

### Four-model resident calibration

The common `IonicEulerPerformance.C` runner now supports Bueno–Orovio (4 states),
TNNP (17), Gaur (29) and TWorld (93). Build the following targets against the
selected CUDA library:

```bash
wmake src/ionicModels/tests/BuenoEulerPerformance
wmake src/ionicModels/tests/TNNPEulerPerformance
wmake src/ionicModels/tests/GaurEulerPerformance
wmake src/ionicModels/tests/TWorldEulerCalibration
```

Their command arguments are cells, updates, retained repeats, warmups, raw
output file and `cpu|separate|fused`. Gaur accepts only `cpu|separate` because
its existing implementation has no fused Euler kernel. TWorld uses compact
intermediate support and full final support in every execution mode. The older
`testTWorldEulerPerformance` command keeps its original interface.

Use `benchmark_ionic_execution.py` in the parity tutorial's `setup` directory
to run rotating pairs, validate states/rates/support/current and retain machine
metadata. `summarize_ionic_scaling.py results.json --output /fresh/path` exports
a timing table, plot and descriptive fits on state count. These four models
have different equations and kernel implementations; the fits cannot establish
a universal performance law. See
[the calibration study](../../../GPU_IONIC_EXECUTION_PIPELINE.md).

### Gaur RHS arithmetic parity

`GaurEulerRhs/GaurEulerRhsParity.C` checks every CPU-batched and CUDA state,
rate, compact support slot and extracted current against the original scalar
equation evaluator, using the same Euler update. It covers 257 cells, prescribed
and solved voltage, 100 steps, stimulus switching, a state roundtrip, the
-47.13/-40/0 mV branch boundaries and calcium-release branch conditions.
CUDA null-support evaluation must produce the same rates as full support.
The independent scalar evaluator retains general `pow` for the fixed eighth
powers specialized in the batched RHS. This is an equation/Euler parity check,
not an RKF45 or physiological-accuracy study.

```bash
wmake src/ionicModels/tests/GaurEulerRhs
"$FOAM_USER_APPBIN/testGaurEulerRhs"
```

Select the candidate library in `FOAM_USER_LIBBIN` and `LD_LIBRARY_PATH`.
Success prints `GAUR_EULER_RHS_PARITY_PASS`. See
[the RHS optimization](../../../GAUR_GPU_RHS_OPTIMIZATION.md) for measurements.

### Static heterogeneous constant residency

`HeterogeneousConstants` covers the four batched wrappers with per-cell
constants: Bueno–Orovio, TNNP, ToRORd_dynCl and TWorld. It checks Euler and
Rush–Larsen, prescribed and solved voltage, 2 and 257 cells, and all three
TWorld sex presets (48 cases). Region reconfiguration, composed gradients,
CUDA storage reallocation and raw/cached upload interoperation must preserve
exact resident constants and host/CUDA state/current parity. Static solves
must report no repeated upload through the shared cache helper.

```bash
wmake src/ionicModels/tests/HeterogeneousConstants
"$FOAM_USER_APPBIN/testHeterogeneousConstants" -case src/ionicModels/tests/IonicLifecycle/case
```

Run `blockMesh` on the shared lifecycle fixture first, or use the new test's
`Allrun`. Select the CUDA-enabled library in `FOAM_USER_LIBBIN` and
`LD_LIBRARY_PATH`, and run inside a reserved GPU allocation. Success prints
`HETEROGENEOUS_PASS cases=48`.

The other eight batched wrappers reject region and gradient heterogeneity in
both backends. `IONIC_BACKEND_MODEL=<unsupported compact wrapper>` and
`IONIC_TEST_GRADIENT=1` let `testIonicBackendSelection host|cuda` check that
rejection without changing a case. Their scalar counterparts are unaffected.

`AllModelVoltageReuse/` covers the seven remaining fixed-voltage reuse evaluators and the justified Aliev–Panfilov full-evaluation fallback; see its README for fixtures and validation limits.

`RemainingIonicBoundaries/` independently reproduces and checks Stewart shifted-GHK and Gaur near-zero limits across scalar/host/CUDA; its README records the finite-limit and full/reused regression coverage.

`BuenoSwitchStudy/` compares sharp and smoothed Bueno–Orovio switches with independent scalar rate references, real production CUDA advancement, paced-cell protocols and timestep refinement. The production default is unchanged; see [the controlled study](../../../BUENO_SWITCH_COMPARISON.md) for the repeated-pacing counterexample and native tissue measurements.

`PerisYagueBoundary/` checks independent analytic gate limits and complete scalar/host/CUDA RHS and RL advancement around Peris–Yague singular voltages; see [the correction evidence](../../../PERISYAGUE_NUMERICAL_BOUNDARIES.md).

`RemainingGateLimits/` independently checks Courtemanche, Fabbri and Gaur singular gate neighborhoods and Fabbri GHK limits; see [the all-model numerical review](../../../ALL_MODEL_NUMERICAL_REVIEW.md).
