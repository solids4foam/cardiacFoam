# Bueno–Orovio sharp/smooth switch study (2026-10-16)

This is the historical experiment at `f76df4c9`. The subsequently authorized
[sharp adoption](BUENO_SHARP_IMPLEMENTATION.md) changes the production default;
statements below about an unchanged default describe the experiment itself.

## Decision

A sharp Heaviside works in the actual CUDA backend. GPU execution does not
require the smoothed formulation. Smoothing cannot be justified as merely a
small delay: the current width produces a large repeated-pacing counterexample.
This study adds tests and records evidence; **the production default is unchanged**.
The experimental sharp library lives outside the worktree.

The scalar model already uses `x > 0` with H(0) = 0. The host-batched and CUDA
implementations currently share `0.5*(1+tanh(x/1e-4))`, including H(0) = 0.5.
Backend parity within that shared formulation does not establish parity with
the original scalar model. Sharp and smooth are different model formulations.
For fidelity to the original model, the evidence supports a consistent sharp
implementation across scalar, host-batched and CUDA. A smoothed variant would
need an explicit name and a physiological validation target of its own.

## Controlled change and provenance

Source baseline: `72aa77365f5484b469d00b802efb6c54541bd5ba`.
The frozen sharp source differs only in the body of `bo_smoothHeaviside` in
`src/ionicModels/BuenoOrovioBatched/BuenoOrovio_2008Batch.H`:

```cpp
(void)width;
return static_cast<double>(x > 0.0);
```

This changes all five switch evaluations. It leaves the model's intrinsic tanh
terms, tissue constants, integration, state layout, fixed-voltage reuse guard,
stimulus, mesh and number of substeps unchanged. No production source file in
the live worktree is edited by this study.

| Artifact | SHA256 |
| --- | --- |
| Smooth ionic library | `12e4fdd35828956e265637fc3465baef498584d91fec37c66f0017d3c62cedc6` |
| Sharp ionic library | `236e08cfe4d8918263372f2131ba6d1bd366bc176a0c668ee7732a085a90ba6c` |
| Exact experimental patch | `ea5e5a18c001a7e01ca436bdaa6a751e8ad42439f299580c1f25baade3b95c95` |

Controls, logs, analysis scripts and cell data:
`/home/simao/cardiacFoam-runs/bueno-sharp-smooth-20261016`.
Durable library, source and native-case archive:
`/mnt/backup/simao/cardiacFoam-runs/bueno-sharp-smooth-20261016`.
The manifest records individual test/header hashes. Both variants' current
source and libraries are checked before/after the native campaign. A historical
hash bookkeeping correction, with the untouched prior manifests, is recorded
in `source-history-correction.json`; it affects no current source selection,
library hash or numerical output.

## Backend and numerical checks

All builds and GPU execution use Slurm on xenosim, CUDA 11.5, sm_86,
g++-10 for nvcc, double precision and RTX 4000 Ada. The native solver uses
24 explicitly bound ranks, its own MPS service and the existing benchmark lock;
other users' work continues. Loaded ionic library paths are checked in all
24 rank processes, and concurrent MPS client evidence is retained.

A separate compiled switch probe (job 11200) emits `setp.gt.f64` plus
`selp.f64` for the exact comparison, with no branches in that isolated
function. This compiler observation is not a full-kernel performance result;
the actual CUDA and native solver checks below establish executable support.
See `/home/simao/cardiacFoam-runs/bueno-switch-review-20261016/REVIEW.md`.

Each formulation passes **80 direct configurations**: 1/257 cells,
Euler/Rush–Larsen, prescribed/solved voltage, two common timesteps, all three
native tissue presets, a fixed constant blend and mixed per-cell constants.
Coverage includes exact thresholds, adjacent doubles, signed zero, tiny signed
voltages, rates, support pairs, current, null support, actual production CUDA
advancement, and the actual fixed-voltage reused RHS after its initial full
call. The existing 1e-12 absolute-plus-relative backend tolerance is unchanged.
The reference preserves the original scalar rate equations independently of
the effective Rush–Larsen pairs. For sharp, the original scalar evaluator is
also called directly. Maximum scalar rate discrepancy is 2.22e-16 (smooth)
and 2.78e-17 (sharp).

Both formulations pass memcheck and initcheck with zero errors for the direct
matrix and 40-ms production/persistent-kernel bridge. Long cell protocols are
checked for finite states, rates and support; they are not all sanitizer runs.
The bridge compares the test-only long integration kernel to the actual
production RHS plus advancement launchers, for all four tissue fixtures.

The long-cell experiment runs **52 protocols per formulation on each of two
grids**: eight beats at BCL 1000/500/300/200 ms; six 500-ms S1 beats followed by
S2 coupling 200/225/250/275/300/350/400/500 ms; and an Euler sentinel. Each set
covers epicardial, midmyocardial, endocardial and a 50/50 endo/epi constant blend.
Pulse start is 20 ms, duration 2 ms and normalized amplitude 0.5 u/ms.
Both forms use the same dt: 0.00625 ms on the primary grid, 0.003125 ms for
cell-only refinement, with 0.05-ms output sampling. Refinement is accuracy
evidence; it is not part of any performance improvement claim.

APD90 uses each beat's preceding local rest and its own peak, linearly
interpolating the 10% upstroke and repolarization crossings. Beat capture uses
upward crossing u = 0.5 and peak u > 0.8, matched by stimulus index. Missing
repolarization is retained as incomplete. These are finite conditioning
protocols, not a certified steady-state restitution curve.

## Repeated-pacing counterexample

Epicardial BCL 300 ms, second stimulus (at 320 ms):

| ODE dt (ms) | Smooth APD90 (ms) | Sharp APD90 (ms) | Sharp minus smooth (ms) |
| --- | ---: | ---: | ---: |
| 0.00625 | 85.9350 | 168.4903 | 82.5553 |
| 0.003125 | 85.5336 | 168.5393 | 83.0057 |

At the refined step, the second peak is -3.6089 mV (smooth) versus +12.1626 mV
(sharp). At t = 400 ms, Vm is -66.8603 versus -11.6245 mV. The largest difference
across this entire eight-beat waveform is about 67.57 mV. Thus the effect is
present in the waveform itself, not only in APD extraction. The first beat is
nearly identical. At BCL 1000 ms, the largest epicardial APD90 difference is only
0.00126 ms on the refined grid: a long cycle alone would miss the problem.

Across all matched cell events, the maximum within-formulation APD90 change
when halving dt is 0.4014 ms (smooth) and 0.4396 ms (sharp). Both grids retain
the large between-formulation effect. Two grids do not prove full convergence,
but the observed discrepancy is far larger than this refinement difference.
Capture sequences agree between forms for every tested protocol on both grids;
this does not mean every stimulus is captured or prove identical refractory
limits. Other tissue presets show smaller APD differences in this sample.

The targeted confirmation executes the **actual production CUDA RHS and
Rush–Larsen launchers** for all four tissue fixtures, eight 300-ms beats,
387,200 steps at dt = 0.00625 ms. Every 0.05-ms voltage sample is identical
(maximum difference zero) to the corresponding persistent-kernel trace in
each formulation. This validates the large primary-grid waveform difference
on the real production path, independently of the long test kernel.
Just before the second pulse, production gate v is 0.0148880 (smooth) versus
0.1181464 (sharp), despite a voltage difference below 0.001 mV.

An additional host-batched replay records maximum absolute four-state errors
of 3.775e-13 (smooth) and 5.691e-8 (sharp) over the long trajectory. The sharp
result is **not** a 1e-12 whole-trajectory host/CUDA parity pass; the unchanged
strict 80-configuration short-step tests pass separately. The long GPU-to-GPU
voltage comparison above is exact. The recorded host discrepancy is much too
small to explain the observed between-formulation waveform difference. A follow-up
replay (job 11207) saves both host and CUDA trajectories: the maximum occurs
in the endocardial w gate late in beat eight. Its maximum voltage discrepancy
is 2.397e-6 mV and APD90 discrepancy 1.254e-6 ms; capture sequences agree.
The blend also exceeds the strict state threshold (maximum 3.331e-10).
The epicardial counterexample itself agrees between host and CUDA to
6.201e-14 in normalized voltage and 2.956e-12 ms in APD90 for sharp.
These additional diagnostics do not relax the direct-test tolerance or certify
1e-12 full-trajectory state parity for sharp endocardial/blended pacing.

## Why a narrow switch can matter

The reduced-voltage relation is Vm = 85.7*u - 84 mV. Width 1e-4 therefore
corresponds to a scale of 0.00857 mV (10–90% span about 0.01883 mV), but it does
not define a fixed time delay. The epicardial recovery switch is at
`thetaVMinus = 0.006`, or -83.4858 mV. Just before the second pulse, voltage is
near this threshold on the slowly decaying recovery tail.

The switch blends tauVMinus between 60 and 1150 ms, and also changes vInfty.
Smoothing therefore changes the actual recovery equation, not just the time of
a current turning on. Slow voltage motion through this narrow interval can
last several milliseconds. The resulting difference in fast inward-current
gate recovery can amplify the next beat's response. The trajectory and model
equations support this mechanism; the experiment does not separately ablate
each of the five switches to prove exclusive attribution to one switch.

At t = 320 ms on the refined smooth trajectory, u = 0.00589255. The
smooth recovery switch is 0.104428, making tauVMinus = 173.827 ms and
vInfty = 0.895572. At that same voltage, the original sharp equations give
60 ms and 1. The smooth trajectory spends approximately 312.70–319.95 ms
inside the 10–90% switch band before the second pulse. This supplies a
concrete recovery-timescale explanation for why the voltage width alone
cannot bound the next beat's APD error.

Rush–Larsen integrates the chosen frozen gate coefficients exponentially.
It does not make the coefficients of the sharp and smoothed models equal,
or integrate a voltage-dependent threshold event exactly within a step.

## Native tissue checks and performance

Native controls: 52,500 cells, 24 ranks, Godunov/Rush–Larsen, 25-us outer step,
four ionic substeps, fusion off, identical mesh, input hashes and output
schedule per matched pair. Uniform and fixed heterogeneous three-tissue
fixtures are both used. No sex or heterogeneity updates are introduced.
Two warmups per fixture are discarded. Three pairs alternate formulation
order; there is no Nsight or detailed CUDA instrumentation in these runs.

| Fixture | Smooth wall median (s) | Sharp wall median (s) | Wall reduction | Ionic advance reduction |
| --- | ---: | ---: | ---: | ---: |
| Uniform | 14.1218 | 13.2623 | 6.09% | 27.56% |
| Heterogeneous | 14.3008 | 13.6924 | 4.25% | 26.66% |

Wall time covers each 55-ms solver invocation including startup/output.
The ionic result is the median of rank medians over the final 44 ms, after
subtracting the first 11-ms cumulative profile. It includes host-side ionic
advance work and waiting; it is not isolated GPU kernel time. Paired wall
reductions range 1.66–6.99% (uniform) and 2.11–4.49% (heterogeneous).
These are small shared-node samples, not an exclusive HPC speedup guarantee.
They compare formulations and cannot be counted as accuracy-preserving
code-only acceleration. The longer physiology runs are single pairs and
must not be promoted to a replicated timing result.

Four native physiology runs extend the standard single wave to 600 ms:
uniform and heterogeneous tissue, both formulations. All eight reference
probes activate and complete APD90. Probe activation uses -30 mV, and APD90
uses each probe's preceding rest and own peak with linear interpolation.

| Single-wave fixture | Maximum probe Vm difference (mV) | Maximum activation difference (ms) | Maximum APD90 difference (ms) | Apparent speed change |
| --- | ---: | ---: | ---: | ---: |
| Uniform | 0.02148 | 0.0001118 | 0.0001273 | -0.000336% |
| Heterogeneous | 0.63386 | 0.0022661 | 0.0012089 | -0.010744% |

Apparent speed is a linear arrival-time fit across all eight fixed x locations,
not an absolute conduction validation in this finite-source geometry. These
single-wave results are close, but do not invalidate the repeated-pacing
counterexample. Whole-mesh snapshot differences and per-state differences
are retained separately in `native/long-results.json`.

The unreplicated 600-ms wall times are 112.06 s smooth / 113.03 s sharp
(uniform) and 113.01 s / 109.82 s (heterogeneous). The uniform reversal is a
useful caution against presenting the short-run median as a universal speedup.

Six additional 150-ms native runs test uniform tissue at 15,000, 25,000 and
35,000 A/m³ stimulus intensity. Both forms fail to activate the eight sampled
locations at 15,000 and activate all eight at 25,000 and 35,000. This is a
coarse propagation susceptibility scan, **not** a converged tissue block
threshold or a near-refractory pacing study. APD90 is incomplete at that end
time and is not assigned a value.

Resting-cell bisection uses a two-ms pulse, post-pulse u > 0.8 at t > 27 ms,
22 iterations and bracket width 1.1921e-7 u/ms. Between-formulation midpoint
changes are at most 0.00159% across the two grids, with some signs changing
under refinement. Numerical bisection resolution is not the full uncertainty;
these results establish neither a physiological equivalence budget nor equal
refractory thresholds. They show why a resting threshold alone is insufficient.

Slurm jobs: 11201 sharp library build; 11202 direct/sanitizer/cell validation;
11204 cell refinement; 11205 native campaign (26 completed runs); 11206 full
production replay. Completion logs, submitted controls and available final
scheduler states are archived. The diagnostic replay 11207 also completes; no study jobs remain.

Standalone figures and their plotting source are archived under the study
root: `figures/bueno-epicardial-pacing.{png,pdf}` and
`figures/bueno-recovery-production.{png,pdf}`. The first compares the refined
waveform/APD sequence; the second shows recovery from actual production kernels.

## Per-file justification

| Repository file | Purpose and justification |
| --- | --- |
| `src/ionicModels/tests/BuenoSwitchStudy/BuenoSwitchStudy.C` | Direct reference/backend matrix, production integration bridge, paced protocols and raw output; keeps experiment orchestration out of production code. |
| `src/ionicModels/tests/BuenoSwitchStudy/BuenoSwitchReference.H` | Independent original scalar rate form, with explicit test-only switch choice; avoids validating effective gate pairs against themselves. |
| `src/ionicModels/tests/BuenoSwitchStudy/BuenoSwitchStudy_cuda.cu` | Long-cell and threshold experiment kernels calling the actual model RHS; avoids millions of host launches in the broad cell sweep. These kernels provide no production timing evidence. |
| `src/ionicModels/tests/BuenoSwitchStudy/BuenoSwitchStudyKernels.H` | Minimal protocol POD and test launcher declarations shared by host/CUDA experiment code. |
| `src/ionicModels/tests/BuenoSwitchStudy/Make/files` | Registers only this test executable and its CUDA experiment translation unit. |
| `src/ionicModels/tests/BuenoSwitchStudy/Make/options` | Selects frozen model library/includes and CUDA build flags, with explicit formulation macro. |
| `src/ionicModels/tests/BuenoSwitchStudy/README.md` | Documents reproducible invocation, reference requirements, coverage and limitations. |
| `src/ionicModels/tests/README.md` | Makes the new study discoverable alongside the existing backend tests. |
| `BUENO_SWITCH_COMPARISON.md` | Records controls, individual conclusions, counterexample, limitations, source identities and this file ledger. |

The external one-off production replay driver, native campaign runner,
Slurm controls and analysis scripts are archived with the experiment. They
validate this comparison without adding deployment switches or benchmark-only
controls to the solver. Existing unrelated worktree changes are preserved.

## What remains

Do not claim smooth/fast equivalence or a GPU requirement for smoothing.
If adopting original-model fidelity, change the shared scalar/batched/CUDA
switch policy deliberately and rerun the complete existing Bueno regressions;
keep any smooth formulation explicit. The present study intentionally stops
before that production behavior change. Broader pacing, long conditioning,
near-refractory propagation and the user's intended physiological acceptance
criteria remain necessary to certify a smoothed variant for a target workload.
The long sharp endocardial/blended host/CUDA state discrepancy should also be
investigated before claiming 1e-12 state parity over whole pacing trajectories;
local RHS/step parity alone does not establish that stronger property.
