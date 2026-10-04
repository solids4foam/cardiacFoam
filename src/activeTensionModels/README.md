# activeTensionModels

Cell-level models of the mechanical response: the same kind of model as the ionic ones, turning voltage or calcium into an active tension `Ta` for the solid. The electromechanics part of the core runs them, and single-cell runs can compute tension too.

## What's available

| Model | What it is | Reference |
|---|---|---|
| `NashPanfilov` / `NashPanfilovBatched` | phenomenological tension, driven by `Vm` | Nash and Panfilov (2004), Progress in Biophysics and Molecular Biology, [doi:10.1016/j.pbiomolbio.2004.01.016](https://doi.org/10.1016/j.pbiomolbio.2004.01.016) |
| `LandNiederer` / `LandNiedererBatched` | the seven-state intact-human model, driven by `Cai` | Land et al. (2017), Journal of Molecular and Cellular Cardiology, [doi:10.1016/j.yjmcc.2017.03.008](https://doi.org/10.1016/j.yjmcc.2017.03.008) |
| `LandNiedererTWorld` / `LandNiedererTWorldBatched` | the six-state contraction subsystem of T-World, driven by `Cai` | Tomek et al. (2025), bioRxiv, [doi:10.1101/2025.03.24.645031](https://doi.org/10.1101/2025.03.24.645031) |
| `ManufacturedElectromechanics` | manufactured-solution model for verification, driven by `Vm` | — |

Each model reads its one signal through `ElectromechanicalSignalProvider` in [couplingModels](../couplingModels/README.md). The batched versions run on the CPU, with an optional CUDA path.

Scalar and batched Land-2017 also support checkpoint/restore for iterative
new-time tension/mechanics coupling. CUDA rollback keeps the checkpoint on
the device. Configuration and coupled parity validation are described in
[LAND_COUPLING_PARITY_FIX.md](../../LAND_COUPLING_PARITY_FIX.md).

`batchedUseCUDA` defaults to `true` when a CUDA-enabled build sees a device;
set it to `false` to force the host-batched path for parity checks.
`batchedSubsteps` controls explicit-Euler substeps in model time. Land-based
batched models precondition at the coupled resting calcium; use the positive
`batchedPreconditioningMaxStep` (default `0.1` ms) to bound that Euler step.
`maxLambdaRate` bounds the fibre stretch rate supplied to the Land-2017 models
in s^-1. It defaults to `20`, the same ±20 s^-1 safeguard the TWorld models
apply: the rate is computed explicitly from the previous step, and without the
cap the coupled solve can become unstable (see
`LAND_TOLERANCE_FAILURE_REPORT.md`). Set `maxLambdaRate 1e15` for the uncapped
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
