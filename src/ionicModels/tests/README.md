# CUDA Euler fusion parity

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
