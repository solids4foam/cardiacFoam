# ionicModels

The cell models: published cardiac ionic models that give the electrical response of a cell. The myocardium and Purkinje domains each run one, and single-cell runs use them directly. Every model is converted from its CellML description by [cellML2foam](../../applications/scripts/cellML2foam/README.md).

## What's available

Grouped by the tissue each model represents. "Biophysical" models describe the individual ionic currents; "phenomenological" models reproduce the action potential with a few variables.

### Ventricular

| Model | Species | Type | Reference |
|---|---|---|---|
| `TNNP` | human | biophysical | ten Tusscher, Noble, Noble and Panfilov (2004), American Journal of Physiology-Heart and Circulatory Physiology, [doi:10.1152/ajpheart.00794.2003](https://doi.org/10.1152/ajpheart.00794.2003) |
| `BuenoOrovio` | human | phenomenological, four variables | Bueno-Orovio, Cherry and Fenton (2008), Journal of Theoretical Biology, [doi:10.1016/j.jtbi.2008.03.029](https://doi.org/10.1016/j.jtbi.2008.03.029) |
| `ToRORd_dynCl` | human | biophysical, with dynamic intracellular chloride | Tomek et al. (2020), bioRxiv, [doi:10.1101/2020.06.01.127043](https://doi.org/10.1101/2020.06.01.127043) |
| `TWorld` | human | biophysical, with calcium handling, contraction and β-adrenergic signalling | Tomek et al. (2025), bioRxiv, [doi:10.1101/2025.03.24.645031](https://doi.org/10.1101/2025.03.24.645031) |
| `Gaur` | pig | biophysical | Gaur et al. (2021), PLOS Computational Biology, [doi:10.1371/journal.pcbi.1009137](https://doi.org/10.1371/journal.pcbi.1009137) |
| `AlievPanfilov` | dog | phenomenological, two variables | Aliev and Panfilov (1996), Chaos, Solitons & Fractals, [doi:10.1016/0960-0779(95)00089-5](https://doi.org/10.1016/0960-0779(95)00089-5) |

### Atrial

| Model | Species | Type | Reference |
|---|---|---|---|
| `Courtemanche` | human | biophysical | Courtemanche, Ramirez and Nattel (1998), American Journal of Physiology-Heart and Circulatory Physiology, [doi:10.1152/ajpheart.1998.275.1.H301](https://doi.org/10.1152/ajpheart.1998.275.1.H301) |
| `Grandi` | human | biophysical, sinus rhythm and chronic atrial fibrillation | Grandi et al. (2011), Circulation Research, [doi:10.1161/CIRCRESAHA.111.253955](https://doi.org/10.1161/CIRCRESAHA.111.253955) |
| `PerisYague` | pig | biophysical, extends Courtemanche with chloride currents | Peris-Yagüe et al. (2022), Frontiers in Physiology, [doi:10.3389/fphys.2022.812535](https://doi.org/10.3389/fphys.2022.812535) |

### Sinoatrial node

| Model | Species | Type | Reference |
|---|---|---|---|
| `Fabbri` | human | biophysical, pacemaking | Fabbri et al. (2017), The Journal of Physiology, [doi:10.1113/JP273259](https://doi.org/10.1113/JP273259) |

### Purkinje

| Model | Species | Type | Reference |
|---|---|---|---|
| `Stewart` | human | biophysical | Stewart et al. (2009), Philosophical Transactions of the Royal Society A, [doi:10.1098/rsta.2008.0283](https://doi.org/10.1098/rsta.2008.0283) |
| `Trovato` | human | biophysical, automaticity | Trovato et al. (2020), Journal of Molecular and Cellular Cardiology, [doi:10.1016/j.yjmcc.2020.04.001](https://doi.org/10.1016/j.yjmcc.2020.04.001) |

### Batched and CUDA implementations

Each of the 12 physiological models has a batched implementation in addition
to its scalar implementation. Select the registered `<Model>compactBatched`
runtime name, for example `TWorldcompactBatched`. The `<Model>Batched` classes
provide internal implementation support and are not registered runtime choices.

The batched implementation stores cell variables in Structure-of-Arrays (SoA)
layout. Each model's `.Batch.H` contains the host/device equation evaluator,
shared by the batched CPU loop and CUDA kernels. The model's `.cu` file defines
CUDA launches and device updates. Shared allocation, integration dispatch,
transfers, and current coupling live in `ionicModel/` and the batched model
support layer. This keeps the CPU-batched and CUDA paths on the same batched
equations; scalar generated CellML equations remain in the scalar model folder
as the independent reference.

Build with `CARDIAC_ENABLE_CUDA=1` to include the model CUDA sources from
`Make/files-gpu` and link them into `libionicModels`. A batched runtime model
can then use CUDA when a device is visible, or its host implementation when no
device is available. The case chooses the scalar or batched model through
`ionicModel`. Set `batchedBackend auto` (default), `host`, or `cuda` in the ionic
dictionary. `host` selects CPU execution even in a CUDA build. `cuda` requires
a CUDA build and visible device and fails instead of falling back. The
`using CUDA device` log is emitted when a nonempty device solve is dispatched.

The batched integrator is configured separately from the scalar ODE solver.
Rush--Larsen is applied only to states with a mapped gate form; remaining
states use Euler. `batchedSubsteps` subdivides the ionic update interval within
each tissue advance. See the [ionic-model GPU backend parity tutorial](../../tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/README.md)
for the 2-D case and its scalar/batched backend comparison inputs.

GPU execution should be calibrated for the selected model, mesh and machine.
See the [ionic execution pipeline](../../GPU_IONIC_EXECUTION_PIPELINE.md) for
resident screening, multi-mesh MPI confirmation and parity-gated recommendations.

### Cell types

`TNNP`, `BuenoOrovio`, `ToRORd_dynCl` and `TWorld` carry endocardial,
mid-myocardial and epicardial presets and support region-based heterogeneity
through `namedRegions` or `cellZoneRegions`. The other eight expose `myocyte`
and uniform constant overrides; region-based heterogeneity is outside those
wrappers' model contract. Per-cell gradient configurations also require one
of the four supported wrappers; unsupported configurations fail explicitly.
An optional gradient can compose with supported heterogeneous configurations.
All twelve wrappers share the batched base's backend selection, CUDA mirror,
constant residency, state invalidation and IO synchronization. Model classes
retain their equations, kernel launches and execution options. The manufactured
batched verification wrapper uses the same lifecycle. Heterogeneity exists only
for the four models listed above; the others keep their uniform parameter
contract.

Heterogeneity and sex are fixed during a run. CUDA flattens and uploads per-cell
constants once, then reuses them until an explicit region or gradient
configuration call invalidates the table. Ordinary solves do no per-cell
constant packing or comparison.

### Verification models

Three manufactured-solution models, used by [verificationModels](../verificationModels/README.md): `monodomainFDAManufactured`, `bidomainFDAManufactured` and `bathBidomainFDAManufactured`.

## Folders

```text
src/ionicModels/
├── ionicModel/          # base classes, batched base, heterogeneity support
├── verificationModels/  # the three manufactured-solution models
├── <Name>/              # one folder per model, with its generated equations
└── <Name>Batched/       # one folder per batched model
```

**Deep dive:** [ARCHITECTURE.md](ARCHITECTURE.md) explains how this library is built inside.

## What this does not own

- The domains that run these models: [electroModels](../electroModels/README.md).
- Active tension: [activeTensionModels](../activeTensionModels/README.md), which reads `Vm` or `Cai` through `ElectromechanicalSignalProvider`, implemented by `ionicModel`.
- The verifiers: [verificationModels](../verificationModels/README.md).

## TWorld CUDA execution controls

`TWorldcompactBatched` uses fused Euler execution. Rush–Larsen also has an
opt-in fused path that retains the established gate exponential updates and
Euler fallbacks. Set these entries inside the ionic-model dictionary:

```foam
batchedRushLarsenFusion true;       // Default false: validate the workload benefit.
batchedCudaDetailedProfiling true;  // Default false: diagnostic runs only.
```

For four Godunov ionic substeps, RL fusion reduces ten launches to five.
OpenFOAM profiling records detailed `cardiac::ionic.cuda.*` host scopes when
the diagnostic switch is enabled. Submission time excludes asynchronous kernel
execution; `waitAndCurrentDownload` includes waiting for GPU work. Nested
profile sections are not additive. Keep instrumented runs separate from
unprofiled benchmarks. See [the fusion report](../../TWORLD_GPU_RUSH_LARSEN_FUSION.md)
for validation and workload-specific results.
