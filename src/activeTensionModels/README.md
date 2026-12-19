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
