# Local spring boundary and active-tension validation

The subsequent optional Land-2017 coupling correction passes the 30 ms strict
host/CUDA gate, capped and effectively uncapped. See `LAND_COUPLING_PARITY_FIX.md`.
The single-pass results below are retained as the diagnostic baseline. The
separate total-Lagrangian spring-bar failure remains unresolved here.

## Revisions and build

This campaign uses cardiacFoam `c331185b`, including the default Land-2017
stretch-rate cap from `f2d8ca5c`, and solids4foam PR #528 at `753e9ebc`.
The cardiacFoam characterization branch was fast-forwarded to its pushed tip;
neither repository's main branch was changed. The original solids4foam
checkout remains on `electromechanical-changes`.

The full build, including both solver executables and CUDA libraries, passed
against the PR's complete development base. OpenFOAM v2412, CUDA 11.5,
`g++-10` as nvcc's host compiler, and `sm_86` were used. PETSc and RBF support
were disabled for this segregated mechanics validation. Libraries and
executables are isolated under `/tmp/cardiac-pr-audit-20261003/{lib,bin}`.

The physical device is an NVIDIA RTX 4000 Ada Generation (20,475 MiB),
driver 575.57.08.

## Case compatibility with the PR

The isolated copies of `springSupportedSlab` use `solidSpringDashpot` rather
than `solidRobin`. The PR's newer constitutive-law framework additionally
requires these entries in the `electroMechanicalLaw` dictionary:

```foam
activeTension activeTension [1 -1 -2 0 0 0 0] 0;
rampTime 0;
activeTensionFromField true;
```

An initial `0/solid/Ta` field, with pressure dimensions, zero internal value,
and zero-gradient patches, supplies construction-time input. The live coupled
`Ta` field takes precedence after the electromechanical model is constructed.
The manager's input-gatherer source explicitly documents this lookup order.
Without these additions, the PR head fails during construction, first on the
missing `activeTension` dictionary entry and then on the missing `Ta` field.

These changes are confined to generated validation cases. The tracked tutorial
and its reference are unchanged, pending the coordinated submodule bump and
the reference update described in `fix/spring-slab-reference` (`b765b88a`),
which is not available in this local repository.

## CUDA input correction

Both Land device wrappers previously converted `AV_lambda_rate` from s^-1 to
ms^-1 during each RHS evaluation, then stored the converted value back in
the persistent algebraics. A second evaluation converted it again. Inputs
are uploaded only once per coupled update, so this affected substeps and
final exported rates. The host executor supplies the original rate for every
evaluation.

The correction converts the rate in `prepareCUDAInputs`, exactly once, and
keeps the device RHS and persistent algebraics in model units. It does not
change the cap, ODE equations, integrator or coupling order.

The standalone regression at `src/activeTensionModels/tests` exercises three
repeated evaluations at -20, 0 and +20 s^-1. Both original kernels fail on
the second negative-rate evaluation: the distortion rate is -0.0002 instead
of -0.2. Both corrected kernels pass the absolute-plus-relative tolerance
`1e-11 + 1e-11*abs(host)`.

## Coupled results

All seven 3,360-cell slab runs completed 30 ms at the original 10 us step,
with no explicit `maxLambdaRate` entry. Runs used one MPI rank, one host
thread, 15-digit output and 3,000 tension/Vm samples. The kernel fix is included
in all CUDA rows below.

| Comparison | Maximum Ta error [Pa] | Maximum end displacement error [m] | Vm |
|---|---:|---:|---|
| Land-2017 host/CUDA, one substep | 17.16383195 | 7.81638643e-8 | identical |
| Land-2017 host/CUDA, ten substeps | 2.80536789 | 1.42717293e-8 | identical |
| TWorld host/CUDA, one substep | 5.30235411e-10 | 2.00577402e-18 | identical |

Scalar Land-2017 also completed, passing the previously reported 18 ms
failure point. This establishes local completion with the default cap and
updated spring boundary; it is not evidence that the uncapped model is stable.

The host/CUDA acceptance thresholds were chosen before examining the results:
Ta `1e-5 Pa + 1e-7*abs(host)`, displacement `1e-10 m + 1e-8*abs(host)`, and
Vm `1e-10 V + 1e-8*abs(host)`. TWorld passes. Land-2017 fails strict coupled
parity at both substep counts. Early agreement followed by later divergence
is consistent with feedback amplifying arithmetic differences, but that
interpretation is not a demonstrated root cause. The default cap resolves
completion, not this strict parity gate.

A separate CUDA build with `--fmad=false` also completes 30 ms, but retains
an `8.23485863 Pa` maximum Land-2017 tension difference. Disabling fused
arithmetic alone does not resolve the strict coupled parity failure. The
production compiler settings were not changed.

Spring-force balance against `-kEnds*A0*mean(Dx)` passes the existing `1e-4 N`
threshold for scalar Land and the four default-substep host/CUDA runs.
Maximum discrepancies range from `2.48e-7` to `4.64e-6 N`.

The cases ran concurrently to validate correctness. Their wall times are
not controlled performance measurements and must not be used as GPU speedups.
No 250 ms twitch or updated tutorial reference has been validated in this
campaign.

## PR spring-bar regression

The unmodified `springSupportedBar` regression passes both linear-geometry
displacement checks at its `1e-6` relative tolerance. Its total-Lagrangian
variant aborts on the first step with an invalid determinant
`J = -111.582359`. The regression therefore fails locally. A separate rerun
retains the solver log because the regression script cleans its run outputs
even after a failed check. This failure has not been fixed or attributed to
the new boundary condition.

## First transfer optimization

For the validated TWorld model, `AV_Cai`, `AV_lambda` and `AV_lambda_rate`
occupy three consecutive SoA rows. The wrapper now uploads those rows with
one `cudaMemcpy` instead of three, preserving their size and contents. A
compile-time assertion guards the row layout. Land-2017 retains its three
separate uploads while its coupled acceptance remains unresolved.

A fresh optimized active-tension library was built in
`/tmp/cardiac-pr-audit-20261003/lib-optimized`. Its confirmed CUDA 30 ms run
has byte-identical tension probe output (all 3,000 samples) and byte-identical
restart files at 10, 20 and 30 ms against the pre-optimization CUDA run.

Sequential, matched 5 ms runs with CUDA event profiling enabled measured:

| Component, 500 updates | Three uploads [ms] | One upload [ms] |
|---|---:|---:|
| H2D inputs | 24.414528 | 20.579296 |
| ODE kernels | 35.963457 | 36.292416 |
| D2H tension | 8.769888 | 7.493952 |
| Wrapper total | 215.671466 | 211.356791 |

H2D time decreased 15.7% in this single pair. It is an initial component
measurement, not a statistically established throughput improvement or
whole-solver speedup. The tissue PDE and mechanics remain CPU-resident.
The optimization does not close Land-2017's strict coupled parity gate or
the upstream bar-regression failure.

## Reproduction and evidence

The generated cases, preparation and comparison scripts, build submissions,
compiler logs and solver logs are in `/tmp/cardiac-pr-audit-20261003`:

- `build.slurm`, `build.log`, `build-*.log`: isolated stack build.
- `prepare.py`, `matrix.slurm`, `matrix/`: generated matched cases.
- `compare.py`, `matrix/comparison.json`: finite-value, time-grid, strict
  host/CUDA parity and spring-force checks. The comparison exits nonzero for
  the recorded Land-2017 parity failures.
- `spring-bar-regression.log`, `bar-audit.log`: regression failure evidence.
- `nofma.slurm`, `nofma-src/`, `nofma-case/`: separate arithmetic sensitivity
  check; it does not modify the production compiler flags.
- `optimize.slurm`, `optimized-src/`, `profile-baseline/`, `profile-optimized/`,
  `tworld-optimized/`: the transfer A/B profile and optimized coupled run.
- `compare_optimization.py`, `optimization-comparison.json`: byte parity
  of tension and restart state, and the recorded event measurements.

```bash
python3 /tmp/cardiac-pr-audit-20261003/compare.py \
    /tmp/cardiac-pr-audit-20261003/matrix
```

The retained total-Lagrangian bar log is under
`/home/simao/solids4foam-pr528-validation/tutorials/solids/linearElasticity/`
`springSupportedBar/regressionTests/totalLagrangian/log.solids4Foam`.
