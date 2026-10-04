# Land-2017 coupling correction

This change is local to `GPU-ionicModels-activeTension-characterization` on
top of `c331185b`. It targets the Land-2017 coupled host/CUDA parity failure.
The separate solids4foam PR #528 total-Lagrangian spring-bar failure is not
addressed here. The default, single-pass coupling remains unchanged.

## Isolating the failure

After the persistent CUDA stretch-rate unit correction described in
`PR528_LOCAL_VALIDATION.md`, a prescribed-input replay exercises the actual
host and CUDA Land wrappers for 3,000 updates at 10 us. The 64 cells receive
matched calcium and stretch histories, including alternating stretch-rate
clipping. With one and ten Euler substeps, maximum tension disagreements are
`1.42e-14` and `2.49e-14` kPa; maximum state disagreements are `3.33e-16`
and `4.44e-16`. Rate disagreements are below `1.56e-16`.

This isolates the remaining discrepancy to the deforming-tissue feedback
path rather than the fixed-input ODE update. The weak coupled slab previously
produced maximum tension disagreements of 17.16 Pa and 2.81 Pa at one and
ten substeps. Disabling CUDA fused arithmetic did not resolve that gate.

## New-time coupling and rollback

An optional loop evaluates active tension against the trial new-time stretch,
solves mechanics, and corrects the trial stretch until its maximum absolute
residual meets `activeTensionCouplingTolerance`. Electrophysiology advances
once per time step. Every tension trial starts from the same checkpoint of
the previously accepted ODE states and stretch history. Mechanics commits its
total fields and constitutive history only after coupling convergence.

The segregated solids4foam solver assembles its first mechanical residual
using cached stress, then updates constitutive stress after solving for
displacement. A changed active-tension field can therefore produce a small
old-load residual and an early return. The coupling loop re-enters the solid
solve with refreshed stress before measuring its stretch residual. This
extra solve is confined to the optional iterative path. Without it, even
Anderson acceleration was correcting a map with lagged stress history.

Scalar `LandNiederer` and `LandNiedererBatched` implement checkpoint/restore.
CUDA checkpoints and restores resident states using device-to-device copies;
trial iterations do not export the complete state to the CPU. The first
checkpoint, before device allocation, uses the host state. Unsupported models
reject a request for multiple coupling correctors at construction time.

The loop supports fixed relaxation, global Aitken relaxation, and Anderson
acceleration. Anderson uses a short history of changes in trial stretch and
residual, with MPI-global dot products and a regularized small least-squares
system. The validated configuration uses Anderson depth five together with
the refreshed stress solve. Failure to meet the coupling tolerance aborts
explicitly.

The repository regression in `src/activeTensionModels/tests/prescribedLandParity`
rejects three trial advances at each of the first two updates and checks the
accepted advance against an untouched reference. It covers scalar rollback,
host-batched rollback, the initial CUDA upload, and resident CUDA rollback.
Scalar rollback passes; the host/CUDA replay passes tension `1e-12 kPa` and
state/rate `1e-13` absolute thresholds.

## Configuration under validation

In `constant/electroMechanicalProperties`, inside
`sequentialElectroMechanicalCoeffs`:

```foam
maxActiveTensionCorrectors 80;
activeTensionCouplingTolerance 1e-10;
activeTensionCouplingRelaxation 0.5;
activeTensionCouplingAndersonDepth 5;
```

`maxActiveTensionCorrectors` defaults to one. Anderson depth defaults to zero;
with depth zero, `activeTensionCouplingAitken` defaults to true and can be
disabled to use fixed relaxation. Valid Anderson depths are zero through 20.

The generated slab cases also tighten `system/solid/fvSolution` to linear
`tolerance 1e-12; relTol 1e-6;`, and the solid-model coefficients to
`rTol 0.001; aTol 1e-12; sTol 1e-10;`. These inner tolerances matter when
requiring an absolute stretch residual of `1e-10`.
For uncapped controls, `divTol 1e12;` prevents a false relative-growth
alarm when the newly refreshed load is compared with a nearly zero cached
old-load residual. The absolute/relative convergence tolerances and the
1,000-iteration mechanical ceiling remain unchanged by this control.

Capped cases use the existing default `maxLambdaRate 20` s^-1. Uncapped
controls use the numeric dictionary entry `maxLambdaRate 1e15;`.
`GREAT` is a C++ constant, not a valid scalar token in these dictionaries.
The new loop changes the coupling discretization when enabled; it does not
change the Land equations, material parameters, ODE integrator or cap.

## Validation artifacts

The isolated build and cases are under `/tmp/cardiac-land-parity-20261003`.
They use OpenFOAM v2412, CUDA 11.5, GCC 10 for nvcc, `sm_86`, and solids4foam
PR #528 at `753e9ebc`. The coupled cases use 3,360 cells and six MPI ranks.
The unchanged acceptance limits are tension `1e-5 Pa + 1e-7*abs(host)`,
end displacement `1e-10 m + 1e-8*abs(host)`, and Vm
`1e-10 V + 1e-8*abs(host)`.

The 30 ms Anderson-coupled runs pass the original acceptance thresholds:

| Configuration | Maximum Ta error [Pa] | Maximum end displacement error [m] | Vm | Samples |
|---|---:|---:|---|---:|
| Default cap, 10 us, one substep | 2.3011e-10 | 7.5895e-19 | identical | 3,000 |
| Effectively uncapped, 10 us, one substep | 2.3011e-10 | 8.8092e-19 | identical | 3,000 |
| Effectively uncapped, 5 us, one substep | 3.5016e-10 | 3.5915e-18 | identical | 6,000 |
| Default cap, 10 us, ten substeps | 2.3011e-10 | 1.0097e-18 | identical | 3,000 |

Both host and CUDA reach `End`. Coupling takes at most 13 correctors, with
every accepted maximum stretch residual at or below `1e-10`. Across the six
rank-local model-state files at 10, 20 and 30 ms, state/stretch-history
disagreement stays below `3.56e-14` across all four configurations. Results are recorded in
`final-comparison.json`, `extended-comparison.json` and
`saved-state-comparison.json` in the artifact root.
The capped and uncapped host traces differ by at most `0.760` Pa over this
interval; they are separate model-control cases, not an assertion that the
cap has no effect.

Scalar strong coupling also completes a 2 ms smoke test. A CUDA continuation
from 1 to 2 ms passes the same tension, displacement and voltage thresholds
against its uninterrupted 2 ms run: maxima are `1.03e-12` Pa, `4.07e-20` m
and `1.95e-12` V. This test sets `restart yes;` in the solid-model coefficients
before the initial run so that displacement/gradient history is written.
The non-writing static fibre fields (`electro/t`, `solid/f0` and `solid/f0f`)
are supplied at the continuation time. Attempting to restart the tutorial's
ordinary output without those preparations is not a consistent restart test.

The unchanged single-pass TWorld CUDA run completes 30 ms with byte-identical
tension, voltage, end displacement and model-state files at all three saved
times versus the previous validated CUDA stack. See
`weak-regression-comparison.json`.

The uncapped 5 us timestep and capped ten-substep checks both complete 30 ms
and pass the unchanged acceptance thresholds. The refinement test establishes
stability and backend agreement at the smaller step; it is not a physiological
accuracy or full-twitch validation.
Earlier single-solve Aitken/Anderson diagnostics stopped or were cancelled;
their partial agreement is not counted as a passed long-run gate. A filesystem
quota also interrupted some diagnostic output. Only complete probe histories
and saved states are included in the accepted comparisons; stopped diagnostic
logs are retained compressed, with generated mesh/time data removed.

Concurrent validation wall times are not performance comparisons. Full-twitch
physiological validation and the separate spring-bar issue remain outside
this parity correction.
