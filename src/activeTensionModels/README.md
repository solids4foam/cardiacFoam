# activeTensionModels

Cell-level models of the mechanical response: the same kind of model as the ionic ones, turning voltage or calcium into an active tension `Ta` for the solid. The electromechanics part of the core runs them, and single-cell runs can compute tension too.

## What's available

| Model | What it is | Reference |
|---|---|---|
| `NashPanfilov` / `NashPanfilovBatched` | phenomenological tension, driven by `Vm` | Nash and Panfilov (2004), Progress in Biophysics and Molecular Biology, [doi:10.1016/j.pbiomolbio.2004.01.016](https://doi.org/10.1016/j.pbiomolbio.2004.01.016) |
| `LandNiederer` / `LandNiedererBatched` | the seven-state intact-human model, driven by `Cai`; the scalar model runs one state set per calcium region with `calciumRegions 2` | Land et al. (2017), Journal of Molecular and Cellular Cardiology, [doi:10.1016/j.yjmcc.2017.03.008](https://doi.org/10.1016/j.yjmcc.2017.03.008) |
| `LandNiedererTWorld` / `LandNiedererTWorldBatched` | the six-state contraction subsystem of T-World, driven by `Cai` | Tomek et al. (2025), bioRxiv, [doi:10.1101/2025.03.24.645031](https://doi.org/10.1101/2025.03.24.645031) |
| `ManufacturedElectromechanics` | manufactured-solution model for verification, driven by `Vm` | — |

In an assembled reaction, tension reads trial voltage or calcium at each
stage. For prescribed signals, the model reads its drive through
`ElectromechanicalSignalProvider` in [couplingModels](../couplingModels/README.md).
Standalone CPU batches support fixed `euler` substeps and per-point adaptive integration. See [model settings](../cellOdeModels/README.md#model-settings).
The tension model owns the native clock, rate evaluations and tension output.

## Initial states in tissue

A restart restores the saved tension states. On a fresh start, regions
selected for single-cell pre-pacing use the final paced states. All other
cells start from the model defaults with any `initialStates` overrides.

Scalar and batched Land-2017 also support checkpoint/restore of their state
(`checkpointCouplingState`, `restoreCouplingState`), for a coupling scheme that
repeats a tension update within a time step. CUDA rollback keeps the checkpoint
on the device.

`batchedBackend` selects the execution, as for the batched ionic models:
`auto` (default) uses a CUDA device when the build has one visible, `host`
keeps the host-batched path, `cuda` stops when no device is available.
`substeps` in the model's `ODESolver` block controls explicit-Euler substeps
in model time. A batched tension model integrated together with an ionic
model runs on the host: `auto` selects the host there and `cuda` stops.
`maxLambdaRate` bounds the fibre stretch rate supplied to the Land-2017 models
in s^-1. It defaults to `20`, the same ±20 s^-1 safeguard the TWorld models
apply: the rate is computed explicitly from the previous step, and without the
cap the coupled solve can become unstable. Set `maxLambdaRate 1e15` for the uncapped
model.
After the first CUDA update, batched state/rate/algebraic arrays remain on the
device; each coupled update transfers only its current inputs and `Ta`.
Restart and exported-state requests deliberately synchronize the complete
arrays back to the host.

Set `batchedCUDAProfile true` for an aggregate diagnostic at solver shutdown.
It reports steady-state H2D input, ODE-kernel, D2H `Ta`, and total wrapper
time; the one-time allocation/initial-state upload is excluded from the H2D
subtotal but remains in total time. It is for characterization, not a normal
production setting.

## Folders

```text
src/activeTensionModels/
├── activeTensionModel/   # base classes and shared helpers
├── verificationModels/   # ManufacturedElectromechanics
├── NashPanfilov/
├── LandNiederer/
├── LandNiedererTWorld/
└── <Name>Batched/        # the batched version of each model
```

**Deep dive:** [ARCHITECTURE.md](ARCHITECTURE.md) explains how this library is built inside.

## What this does not own

- The passive mechanical response: the solid owns it. `LandNiederer`'s passive branch is diagnostic output only.
- The signals it reads: [couplingModels](../couplingModels/README.md).
- When tension is computed: [electroMechanicalModels](../electroMechanicalModels/README.md).
