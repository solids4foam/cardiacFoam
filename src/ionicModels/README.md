# ionicModels

The cell models: published cardiac ionic models that give the electrical response of a cell. A Purkinje domain runs one; a myocardium runs one, or one per region with `ionicModels`; single-cell runs use them directly. Every model is converted from its CellML description by [cellML2foam](../../applications/scripts/cellML2foam/README.md).

## What's available

Grouped by the tissue each model represents. "Biophysical" models describe the individual ionic currents; "phenomenological" models reproduce the action potential with a few variables.

### Ventricular

| Model | Species | Type | Reference |
|---|---|---|---|
| `TNNP` | human | biophysical | ten Tusscher, Noble, Noble and Panfilov (2004), American Journal of Physiology-Heart and Circulatory Physiology, [doi:10.1152/ajpheart.00794.2003](https://doi.org/10.1152/ajpheart.00794.2003) |
| `BuenoOrovio` | human | phenomenological, four variables | Bueno-Orovio, Cherry and Fenton (2008), Journal of Theoretical Biology, [doi:10.1016/j.jtbi.2008.03.029](https://doi.org/10.1016/j.jtbi.2008.03.029) |
| `ToRORd_dynCl` | human | biophysical, with dynamic intracellular chloride | Tomek et al. (2020), bioRxiv, [doi:10.1101/2020.06.01.127043](https://doi.org/10.1101/2020.06.01.127043) |
| `TWorld` | human | biophysical, with calcium handling, contraction and β-adrenergic signalling | Tomek et al. (2025), bioRxiv, [doi:10.1101/2025.03.24.645031](https://doi.org/10.1101/2025.03.24.645031) |
| `Gaur` | pig | biophysical, two cytosolic calcium regions ([differences from the publication](Gaur/README.md)) | Gaur et al. (2021), PLOS Computational Biology, [doi:10.1371/journal.pcbi.1009137](https://doi.org/10.1371/journal.pcbi.1009137) |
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

### Batched versions

Every model also comes as a GPU-ready batched version: `AlievPanfilovcompactBatched`, `BuenoOroviocompactBatched`, `CourtemanchecompactBatched`, `FabbricompactBatched`, `GaurcompactBatched`, `GrandicompactBatched`, `PerisYaguecompactBatched`, `StewartcompactBatched`, `TNNPcompactBatched`, `TWorldcompactBatched`, `ToRORd_dynClcompactBatched` and `TrovatocompactBatched`. Batched models run on the CPU; building with `CARDIAC_ENABLE_CUDA` set adds a CUDA path.

### Cell types

`TNNP`, `BuenoOrovio`, `ToRORd_dynCl` and `TWorld` carry their own endocardial, mid-myocardial and epicardial constants. The other eight hold one cell type and support only `myocyte`, scalar and batched alike: heterogeneity there means regions with `baseline myocyte;` plus per-region `ionicConstantOverrides`, since without overrides every region gets identical cells. Cell types can vary across the tissue by named regions (`namedRegions`, from a scalar field) or mesh cell zones (`cellZoneRegions`), with an optional gradient on top.

### Starting state

Scalar and batched T-World use each region's tissue type for both the
initial state and the constants. The configured transition weights
apply to both. The initial voltage is read after this mapping.

Each myocardium cell and Purkinje node starts from its ionic model's initial state, `Vm` included; with `ionicModels`, each block from its own model. A `Vm` file at the start time replaces that `Vm`, a restart state replaces the states (and `Vm`, without a `Vm` file), and pre-pacing seeds the paced states. A `restitutionEikonalSolver1D` network starts at its template's resting potential. An eikonal myocardium and an `eikonalSolver1D` network solve activation times only: exporting or coupling their `Vm` stops with an error.

### Several models in one myocardium

An `ionicModels` block in `ionicProperties`, in place of a top-level `ionicModel`, gives each region its own model, for example atrial and ventricular cells on one mesh. Each block selects its cells by a `cellZone`, or by a `field` and a `range (min max)`; every myocardium cell belongs to exactly one block. A block holds the same keys as a single-model `ionicProperties` (`ionicModel`, `tissue`, `ionicHeterogeneity`, `ionicConstantOverrides`, `outputVariables`), read by that block's model. Keys set outside `ionicModels`, such as the [ODE solver settings](../cellOdeModels/README.md#model-settings), apply to every block. A regional `ODESolver` replaces the entire inherited solver block.

```text
ODESolver { solver RKF45; }
ionicModels
{
    atria      { cellZone atria;      ionicModel Courtemanche; tissue myocyte; }
    ventricles { cellZone ventricles; ionicModel BuenoOrovio;  tissue epicardialCells; }
}
```

Each block writes its restart state to `<Model>State.<block>`, and beside it `ionicModelCells.<block>`, the cell of each of its rows; `redistributeRestartState` moves both, and a restart stops if the two do not match the block's cells. With a myocardium `cellZone`, `redistributeRestartState` does not yet move block states and warns that a restart from that time lacks them. Exported variables are written per cell from that cell's model, and are zero where the model has no such variable. Pre-pacing, verification models and `eikonalMonodomainPvjCoupler` stop with an error when `ionicModels` is set. [purkinjeRestitution2D](../../tutorials/electrophysiologyProtocols/purkinjeRestitution2D/README.md) (`monodomain` variant) runs a Courtemanche half and a BuenoOrovio half.

### Differences from the published models

Every equation, constant or signal that differs from a model's publication
is listed here, with the reason in the model's own README.

| Model | Difference | Why |
| --- | --- | --- |
| `Gaur` | the gap flux enters `cai2` scaled by `vmyo1/vmyo2` (published: `vmyo2/vmyo1`) | the published scaling creates calcium whenever `cai` exceeds `cai2`; see [Gaur](Gaur/README.md#gap-flux-into-cai2) |
| `Gaur` | the calcium signal `Cai` is the volume average of `cai` and `cai2` | `cai` alone is the t-tubular region only; see [Gaur](Gaur/README.md#calcium-signal) |
| `Gaur` | with `troponinFeedback yes`, troponin leaves `Bcai` and `Bcai2` and each region binds `trpnmax` times the rate of its own Land region | dynamic, stretch-dependent troponin binding per region in place of the rapid buffer; without feedback the buffers are the published ones; see [Gaur](Gaur/README.md#troponin-feedback) |
| `TNNP` | added constant `Tn_c_max` (0.07 mM), the troponin share of `Buf_c` | used only with `troponinFeedback yes`, where the troponin binding rate of a tension model replaces that share of the rapid buffer (Radišić et al., MOX Report 16/2025, eq. 25); without feedback the equations are the published ones. The value is the troponin capacity of the O'Hara–Rudy family, not a value from that report |

### Extreme potentials

Under a shock `Vm` can reach volts and `Cai` far exceeds its physiological range, where a gate expression such as `1/(1 + exp(x))` would overflow and `FOAM_SIGFPE` would stop the run. The models evaluate these forms through `ionicModel/safeSigmoid.H`: the original expression wherever it does not overflow, the same value written with `exp(-x)` beyond. Other exponentials still bound the range; in `TNNP`, `alpha_h` overflows below about -4.9 V and the L-type calcium term above about +9.5 V.

### Verification models

Three manufactured-solution models, used by [verificationModels](../verificationModels/README.md): `monodomainFDAManufactured`, `bidomainFDAManufactured` and `bathBidomainFDAManufactured`.

## Folders

```text
src/ionicModels/
├── ionicModel/          # base classes, batched base, heterogeneity support
├── ionicTemplates/      # per-region Vm and Cai templates from single cells
├── verificationModels/  # the three manufactured-solution models
├── <Name>/              # one folder per model, with its generated equations
└── <Name>Batched/       # one folder per batched model
```

**Deep dive:** [ARCHITECTURE.md](ARCHITECTURE.md) explains how this library is built inside.

## What this does not own

- The domains that run these models: [electroModels](../electroModels/README.md).
- Active tension: [activeTensionModels](../activeTensionModels/README.md), which reads `Vm` or `Cai` through `ElectromechanicalSignalProvider`, implemented by `ionicModel`.
- The verifiers: [verificationModels](../verificationModels/README.md).

## Shared cellular reaction

`configuredIonicModel` and `configuredBatchedIonicModel` expose the same
`ionicReactionBlock` interface to the cellular integrator. Each family
retains its native equations, constants and state layout. The adapter
converts trial times and rates between the native clock and milliseconds,
publishes voltage in mV and exposes cytosolic calcium in mM when present.
The PDE still supplies prescribed voltage in volts. T-World specializes
the block for its active state subset and optional binding feedback.

Each model names its calcium state in its family information, next to
the voltage state (`Ca_i`, `Cai`, `cai` or `calcium_Cai`, depending on the
model). A model that names none provides no `Cai`. A model with two
cytosolic calcium regions also names the second state and the constant
holding the volume fraction of the first; its `Cai` is the volume average
of the two (`Gaur`).

A model takes a signal from another model only where its own equations
have the switch for it. The troponin binding rate of a tension model is
one: with `troponinFeedback` on, that rate replaces the model's own
troponin buffering in the calcium balance. A model with the switch names
its troponin capacity (mM) in its family information
(`troponinCapacityI`); the calcium balance subtracts the capacity times
the binding rate and leaves troponin out of its rapid buffer. A model with
two calcium regions takes one rate per region, from a tension model with
one state set per region (`LandNiederer` with `calciumRegions 2`). `TWorld`
specializes its block instead, because it carries its own contraction
states and drops them when a tension model supplies the rate. For an
ionic model without the switch `troponinFeedback` stops at set-up,
because no model consumes the rate.

For example, pair `TNNP` with `LandNiederer` for calcium drive or with
`NashPanfilov` for voltage drive. The CPU batch equivalents use
`TNNPcompactBatched` with `LandNiedererBatched` or `NashPanfilovBatched`.
See [shared reaction settings](../electroMechanicalModels/README.md#shared-reaction-in-monodomain-and-bidomain).
