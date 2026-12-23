# activeTensionModels

Cell-level models of the mechanical response: the same kind of model as the ionic ones, turning voltage or calcium into an active tension `Ta` for the solid. The electromechanics part of the core runs them, and single-cell runs can compute tension too.

## What's available

| Model | What it is | Reference |
|---|---|---|
| `NashPanfilov` / `NashPanfilovBatched` | phenomenological tension, driven by `Vm` | Nash and Panfilov (2004), Progress in Biophysics and Molecular Biology, [doi:10.1016/j.pbiomolbio.2004.01.016](https://doi.org/10.1016/j.pbiomolbio.2004.01.016) |
| `LandNiederer` / `LandNiedererBatched` | the seven-state intact-human model, driven by `Cai` | Land et al. (2017), Journal of Molecular and Cellular Cardiology, [doi:10.1016/j.yjmcc.2017.03.008](https://doi.org/10.1016/j.yjmcc.2017.03.008) |
| `LandNiedererTWorld` / `LandNiedererTWorldBatched` | the six-state contraction subsystem of T-World, driven by `Cai` | Tomek et al. (2025), bioRxiv, [doi:10.1101/2025.03.24.645031](https://doi.org/10.1101/2025.03.24.645031) |
| [`RDQ20MF`](RDQ20MF/README.md) / `RDQ20MFBatched` | the mean-field RDQ20 model of cooperative regulatory units and crossbridges, 20 states, driven by `Cai` | Regazzoni et al. (2020), PLOS Computational Biology, [doi:10.1371/journal.pcbi.1008294](https://doi.org/10.1371/journal.pcbi.1008294) |
| `ManufacturedElectromechanics` | manufactured-solution model for verification, driven by `Vm` | — |

In an assembled reaction, tension reads trial voltage or calcium at each
stage. For prescribed signals, the model reads its drive through
`ElectromechanicalSignalProvider` in [couplingModels](../couplingModels/README.md).
Batched tension models integrate with fixed `euler` substeps; the scalar ones with an OpenFOAM ODE solver. See [model settings](../cellOdeModels/README.md#model-settings).
The tension model owns the native clock, rate evaluations and tension output.

`LandNiedererTWorld` takes `Cai` in mM and converts it to uM itself. Its six
states per point are the Ca-troponin occupancy (`Ca_TRPN`), the blocked
tropomyosin fraction (`TmBlocked`), the weak and strong crossbridge fractions
(`XW`, `XS`) and their velocity distortions (`ZETAS`, `ZETAW`); `Ta` (kPa) is
an algebraic output. It is the contraction subsystem of the T-World ionic
model, not the seven-state model of `LandNiederer`.

## Initial states in tissue

A restart restores the saved tension states. On a fresh start, regions
selected for single-cell pre-pacing use the final paced states. All other
cells start from the model defaults with any `initialStates` overrides.

`batchedBackend` selects the execution, as for the batched ionic models:
`auto` (default) uses a CUDA device when the build has one visible, `host`
keeps the host-batched path, `cuda` stops when no device is available.
`substeps` in the model's `ODESolver` block controls explicit-Euler substeps
in model time. A batched tension model integrated together with an ionic
model runs on the device with it, with `euler`
(see [`cellOdeModels`](../cellOdeModels/README.md#device)); otherwise on the
host, where `auto` selects the host and `cuda` stops.
`maxLambdaRate` bounds the fibre stretch rate supplied to the Land models
and `RDQ20MF` in s^-1. It defaults to `20`: the rate is computed explicitly from the previous
step, and without the cap the coupled solve can become unstable. Set
`maxLambdaRate 1e15` for the uncapped model.
After the first CUDA update, batched state/rate/algebraic arrays remain on the
device; each coupled update transfers only its current inputs and `Ta`.
Restart and exported-state requests deliberately synchronize the complete
arrays back to the host.
After a batched step, the output rates and algebraics are those of the
advanced state.

Set `batchedCUDAProfile true` for an aggregate diagnostic at solver shutdown.
It reports steady-state H2D input, ODE-kernel, D2H `Ta`, and total wrapper
time; the one-time allocation/initial-state upload is excluded from the H2D
subtotal but remains in total time. It is for characterization, not a normal
production setting.

## Clamps and guards

The tension models keep a clamp only where a run can reach it. Those that remain:

| Where | What | Why it stays |
| --- | --- | --- |
| `NashPanfilov` | `u = (Vm - Vr)/(Vp - Vr)` clamped to [0, 1] | reached every beat: the resting `Vm` of TNNP, ToRORd and Grandi is below `Vr = -80 mV` (negative tension without the clamp) and the upstroke overshoots `Vp = +20 mV` |
| `LandNiederer`, `LandNiedererTWorld` (scalar and batched) | `TRPN` (`Ca_TRPN`) floored at 1e-15 (1e-12) before `TRPN^(-nperm/2)` | reached at the start: `TRPN` starts at 0, where the power is undefined; the published `min(100, ...)` then gives the same factor |
| the same four models and `RDQ20MF` | stretch rate limited to `+-maxLambdaRate` (`activeTensionModel/landStretchRate.H`) | the mechanics predictor can produce unphysical stretch rates that destabilise the coupled solve |
| `RDQ20MF` | a conditional rate is 0 when its state has a probability below 1e-12 | published; reached at the start, where all units are in one state |
| `RDQ20MF` | the run stops at a stretch above 1.28 | the calcium dissociation constant is not positive there; the published law has no meaning |
| `LandNiederer` | `XS`, `XW`, `TRPN >= 0`, `lambda <= 1.2`, `Lfac >= 0`, `dl <= 0.2` | published (Land 2017) |

## Device functor of a mounted model

A batched tension model mounted in a cell system supplies a `__device__`
functor

```cpp
double operator()
(
    double t, double* states, double* rates, double* algebraics,
    double cai, double vm, double stretch, double stretchRate
) const
```

It evaluates the rates in model units from the coupling signals and returns
the active tension. A static `int troponinState` gives the troponin state
index, -1 for none; a static `int troponinAlgebraic` gives, for a model
whose binding rate is not the rate of one state, the algebraic that holds it
in model units, -1 for none (`RDQ20MFBatched`: `AV_boundTroponin_rate`).
Lane k writes its rates times `scale` (per ms), the algebraics, the active
tension and, with either, the binding rate (per ms).

A tension model that is not mounted supplies the functor

```cpp
void operator()
(
    int cellI, double* states, double* rates, double* algebraics
) const
```

declared `__device__`, which calls its scalar rates function; one thread per
cell gathers and scatters the state-major device buffers around it.

## Folders

```text
src/activeTensionModels/
├── activeTensionModel/   # base classes and shared helpers
├── verificationModels/   # ManufacturedElectromechanics
├── NashPanfilov/
├── LandNiederer/
├── LandNiedererTWorld/
├── RDQ20MF/
└── <Name>Batched/        # the batched version of each model
```

**Deep dive:** [ARCHITECTURE.md](ARCHITECTURE.md) explains how this library is built inside.

## What this does not own

- The passive mechanical response: the solid owns it. `LandNiederer`'s passive branch is diagnostic output only.
- The signals it reads: [couplingModels](../couplingModels/README.md).
- When tension is computed: [electroMechanicalModels](../electroMechanicalModels/README.md).
