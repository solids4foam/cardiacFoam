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

### Batched versions

Every model also comes as a GPU-ready batched version: `AlievPanfilovcompactBatched`, `BuenoOroviocompactBatched`, `CourtemanchecompactBatched`, `FabbricompactBatched`, `GaurcompactBatched`, `GrandicompactBatched`, `PerisYaguecompactBatched`, `StewartcompactBatched`, `TNNPcompactBatched`, `TWorldcompactBatched`, `ToRORd_dynClcompactBatched` and `TrovatocompactBatched`. Batched models run on the CPU; building with `CARDIAC_ENABLE_CUDA` set adds a CUDA path.

`batchedIntegrator` selects the fixed-step update, with `batchedSubsteps`
steps per time step (default 1):

- `euler` (default): forward Euler for every state.
- `RL1`: first-order Rush–Larsen, the exact exponential update for the
  gates each model marks as Rush–Larsen, forward Euler for the other states.
- `RL2`: second-order Rush–Larsen. A half step gives the midpoint state;
  the full step then uses the rates, gate steady states and time constants
  evaluated there: the exact exponential update for the marked gates, the
  explicit midpoint rule for the other states. Two model evaluations per
  step. Host path only; with a CUDA device it stops with an error.

In `RL1` and `RL2`, fast states that are not gates take an exponential
update from their rate and self-derivative (∂rate/∂state, computed with the
model's equations) instead of the explicit one: the calcium and buffer states
of `GrandicompactBatched`, `TWorldcompactBatched` and `FabbricompactBatched`,
and the IKr Markov chain of `TWorldcompactBatched` and
`ToRORd_dynClcompactBatched`. Forward Euler limits these states to steps of
about 12–35 µs; with the exponential update `RL2` runs these models at
0.1 ms per step (`TWorldcompactBatched` at 0.05 ms). Host path only; the CUDA
kernels still use forward Euler for them.

Second order carries through to the coupled solution when the ionic step sees
`Vm` varying within the step (the `sbdf2` scheme with its `Vm` rate); with
`Vm` held over the step the splitting stays first order.

### Cell types

`TNNP`, `BuenoOrovio`, `ToRORd_dynCl` and `TWorld` carry their own endocardial, mid-myocardial and epicardial constants. The other eight hold one cell type and support only `myocyte`, scalar and batched alike: heterogeneity there means regions with `baseline myocyte;` plus per-region `ionicConstantOverrides`, since without overrides every region gets identical cells. Cell types can vary across the tissue by named regions (`namedRegions`, from a scalar field) or mesh cell zones (`cellZoneRegions`), with an optional gradient on top.

### Starting state

Each myocardium cell and Purkinje node starts from its ionic model's initial state, `Vm` included; with `ionicModels`, each block from its own model. A `Vm` file at the start time replaces that `Vm`, a restart state replaces the states (and `Vm`, without a `Vm` file), and pre-pacing seeds the paced states. A `restitutionEikonalSolver1D` network starts at its template's resting potential. An eikonal myocardium and an `eikonalSolver1D` network solve activation times only: exporting or coupling their `Vm` stops with an error.

### Several models in one myocardium

An `ionicModels` block in `ionicProperties`, in place of a top-level `ionicModel`, gives each region its own model, for example atrial and ventricular cells on one mesh. Each block selects its cells by a `cellZone`, or by a `field` and a `range (min max)`; every myocardium cell belongs to exactly one block. A block holds the same keys as a single-model `ionicProperties` (`ionicModel`, `tissue`, `ionicHeterogeneity`, `ionicConstantOverrides`, `outputVariables`), read by that block's model. Keys set outside `ionicModels`, such as the ODE solver settings, apply to every block.

```text
ionicModels
{
    atria      { cellZone atria;      ionicModel Courtemanche; tissue myocyte; }
    ventricles { cellZone ventricles; ionicModel BuenoOrovio;  tissue epicardialCells; }
}
```

Each block writes its restart state to `<Model>State.<block>`, and beside it `ionicModelCells.<block>`, the cell of each of its rows; `redistributeRestartState` moves both, and a restart stops if the two do not match the block's cells. With a myocardium `cellZone`, `redistributeRestartState` does not yet move block states and warns that a restart from that time lacks them. Exported variables are written per cell from that cell's model, and are zero where the model has no such variable. Pre-pacing, verification models and `eikonalMonodomainPvjCoupler` stop with an error when `ionicModels` is set. [purkinjeRestitution2D](../../tutorials/electrophysiologyProtocols/purkinjeRestitution2D/README.md) (`monodomain` variant) runs a Courtemanche half and a BuenoOrovio half.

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
