# ionicModels

The cell models: published cardiac ionic models that give the electrical response of a cell. A Purkinje domain runs one; a myocardium runs one, or one per region with `ionicModels`; single-cell runs use them directly. Every model is converted from its CellML description by [cellML2foam](../../applications/scripts/cellML2foam/README.md).

## What's available

Grouped by the tissue each model represents. "Biophysical" models describe the individual ionic currents; "phenomenological" models reproduce the action potential with a few variables.

### Ventricular

| Model | Species | Type | Reference |
|---|---|---|---|
| `TNNP` | human | biophysical | ten Tusscher, Noble, Noble and Panfilov (2004), American Journal of Physiology-Heart and Circulatory Physiology, [doi:10.1152/ajpheart.00794.2003](https://doi.org/10.1152/ajpheart.00794.2003) |
| `TTP06` | human | biophysical, with a calcium subspace ([comparison with its sources](TTP06/README.md)) | ten Tusscher and Panfilov (2006), American Journal of Physiology-Heart and Circulatory Physiology, [doi:10.1152/ajpheart.00109.2006](https://doi.org/10.1152/ajpheart.00109.2006) |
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

### Batched and CUDA implementations

Each physiological model has a batched implementation in
addition to its scalar implementation. Select the registered `<Model>compactBatched`
runtime name, for example `TWorldcompactBatched`; the class implementing it
is `<Model>Batched`.

The batched implementation stores cell variables in Structure-of-Arrays (SoA)
layout. Each model's `.Batch.H` contains the host/device equation evaluator,
shared by the batched CPU loop and CUDA kernels. Its `<Model>StateTables.H`
lists the gates, fast states and coupled pairs, read by the host update and
compiled into the device Rush-Larsen step. The model's `.cu` file gives the
device kernels its equations. Shared allocation, integration dispatch, the
device step, transfers, and current coupling live in `ionicModel/` and the
batched model support layer. This keeps the CPU-batched and CUDA paths on the same batched
equations; scalar generated CellML equations remain in the scalar model folder
as the independent reference. `TTP06_2006Batch.H` instead evaluates the
scalar equations (`TTP06computeRates` in `TTP06/TTP06_2006.H`) cell by cell,
so that the scalar and the batched `TTP06` share one set of equations.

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
states use Euler. `substeps` in `ODESolver` subdivides the ionic update
interval within each tissue advance.

Build, keywords, limits and a reference measurement are in
[docs/gpu-ionic-models.md](../../docs/gpu-ionic-models.md). The scalar, host
and CUDA forms are compared by the batched checks of
`tutorials/configurationChecks` and by the `batchedBackends` tutorial.

`solver` in the `ODESolver` block selects the fixed-step update, with
`substeps` steps per time step (default 1):

- `euler`: forward Euler for every state.
- `RL1`: first-order Rush–Larsen, the exact exponential update for the
  gates each model marks as Rush–Larsen, forward Euler for the other states.
- `RL2`: second-order Rush–Larsen. A half step gives the midpoint state;
  the full step then uses the rates, gate steady states and time constants
  evaluated there: the exact exponential update for the marked gates, the
  explicit midpoint rule for the other states. Two model evaluations per
  step.

In `RL1` and `RL2`, fast states that are not gates take an exponential
update from their rate and self-derivative (∂rate/∂state, computed with the
model's equations) instead of the explicit one: the calcium and buffer states
of `GrandicompactBatched`, `TWorldcompactBatched` and `FabbricompactBatched`,
and the IKr Markov chain of `TWorldcompactBatched` and
`ToRORd_dynClcompactBatched`. Forward Euler limits these states to steps of
about 12–35 µs; with the exponential update `RL2` runs these models at
0.1 ms per step (`TWorldcompactBatched` at 0.05 ms).

Fast states that exchange with each other faster than the step are advanced
together: a model declares the pair (`coupledPairSupport`) and the 2x2
Jacobian of their rates, and `RL1`/`RL2` take one linearly implicit step for
the two (`coupledPairStep`), which keeps the exchange balanced.
`TWorldcompactBatched` and `GrandicompactBatched` do this for SR calcium and
calsequestrin. Check the
step of a model with fast states against the scalar model before using it.

Both schemes run on the host and on a CUDA device with the same update
rules.

Second order carries through to the coupled solution when the ionic step sees
`Vm` varying within the step (the `sbdf2` scheme with its `Vm` rate); with
`Vm` held over the step the splitting stays first order.

### Cell types

`TNNP`, `TTP06`, `BuenoOrovio`, `ToRORd_dynCl` and `TWorld` carry endocardial,
mid-myocardial and epicardial presets; the other eight expose `myocyte`.
Every model, scalar and batched alike, takes per-cell constants from region
heterogeneity (`namedRegions` or `cellZoneRegions`, with per-region
`ionicConstantOverrides`) and from gradient axes, and the two can be combined.
A region may only name a cell type the model has: a `myocyte` model accepts
`myocyte` regions with overrides, and stops for any other baseline.

Region-based heterogeneity takes at least two regions, none named `global`. A
region not named after an anatomical tissue must give its `baseline`. The
ranges of `namedRegions` tile `[0,1]` without gaps or overlaps, and a value on
the boundary of two regions belongs to the lower one. The heterogeneity field
is read from the latest time directory that holds it, so a restart from a
later time reads it from `0`.

`mode` is required whenever `ionicHeterogeneity` configures region-based
heterogeneity; there is no default. `namedRegions` are field-value regions
with optional blending (endo/M/epi transmural bands are three regions tiling
`[0,1]`); `cellZoneRegions` assign cells by cell zone with hard boundaries.
`gradientAxes` are optional named exponential-scaling axes (for example
`apicobasal`), each composing multiplicatively on top of the transmural blend.
To give a `myocyte`-only model endo/M/epi-like behaviour in a region, declare
the region with `baseline myocyte` and layer an `ionicConstantOverrides.<name>`
block on top for the constants that differ.

Default tissue names are `epicardialCells`, `mCells`, `endocardialCells` and
`myocyte`; the manufactured models take a `dimension` of `1D`, `2D` or `3D`
instead of a tissue.

`outputVariables { export (...); debug (...); }` in `ionicProperties` selects
the variables exported to `volScalarField`s and those kept for debug output,
from the state, algebraic, rate and constant names the model reports.

A batched model uses the per-cell constants in its host evaluation, its
Rush–Larsen support and its CUDA kernels; without heterogeneity it keeps the
single set of constants. All thirteen wrappers share the batched base's backend
selection, CUDA mirror, constant residency, state invalidation and IO
synchronization. Model classes retain their equations, kernel launches and
execution options. The manufactured batched verification wrapper uses the same
lifecycle and the same host and CUDA steps; its manufactured source is added
to the current it returns.

Heterogeneity and sex are fixed during a run. CUDA flattens and uploads per-cell
constants once, then reuses them until an explicit region or gradient
configuration call invalidates the table. Ordinary solves do no per-cell
constant packing or comparison.

### Starting state

Scalar and batched `TTP06` and T-World use each region's tissue type for both
the initial state and the constants. The configured transition weights
apply to both. The initial voltage is read after this mapping.

Each myocardium cell and Purkinje node starts from its ionic model's initial state, `Vm` included; with `ionicModels`, each block from its own model. A `Vm` file at the start time replaces that `Vm`, a restart state replaces the states (and `Vm`, without a `Vm` file), and pre-pacing seeds the paced states. A `restitutionEikonalSolver1D` network starts at its template's resting potential. An eikonal myocardium and an `eikonalSolver1D` network solve activation times only: exporting or coupling their `Vm` stops with an error.

### Stimulus units

The entries of `singleCellStimulus` are in the units of the model's own
equations. `stim_start`, `stim_duration` and the two periods are in the
model's time, and `stim_amplitude` is in the model's voltage per unit of its
time.

| Model | Time unit | Voltage unit | Amplitude that fires the cell |
|---|---|---|---|
| `AlievPanfilov` | 12.9 ms | 100 mV | 0.4 for 1 time unit |
| `BuenoOrovio` | 1 ms | 85.7 mV | 0.4 for 1 ms |
| `Fabbri` | 1 ms | 1 mV | none: the cell paces itself |
| all others | 1 ms | 1 mV | 60 for 1 ms |

With `AlievPanfilov`, `stim_start 20` is therefore a start at 258 ms.

### Several models in one myocardium

An `ionicModels` block in `ionicProperties`, in place of a top-level `ionicModel`, gives each region its own model, for example atrial and ventricular cells on one mesh. Each block selects its cells by a `cellZone`, or by a `field` and a `range (min max)`; every myocardium cell belongs to exactly one block. A block holds the same keys as a single-model `ionicProperties` (`ionicModel`, `tissue`, `ionicHeterogeneity`, `ionicConstantOverrides`, `outputVariables`), read by that block's model. Keys set outside `ionicModels`, such as the [ODE solver settings](../cellOdeModels/README.md#model-settings), apply to every block. A regional `ODESolver` replaces the entire inherited solver block. Its method must be one of the block's model family: a batched model in a block that inherits `RKF45` needs an `ODESolver` of its own.

```text
ODESolver { solver RKF45; }
ionicModels
{
    atria      { cellZone atria;      ionicModel Courtemanche; tissue myocyte; }
    ventricles { cellZone ventricles; ionicModel BuenoOrovio;  tissue epicardialCells; }
}
```

Each block writes its restart state to `<Model>State.<block>`, and beside it `ionicModelCells.<block>`, the cell of each of its rows; `redistributeRestartState` moves both, and a restart stops if the two do not match the block's cells. With a myocardium `cellZone`, `redistributeRestartState` does not yet move block states and warns that a restart from that time lacks them. Exported variables are written per cell from that cell's model, and are zero where the model has no such variable. Pre-pacing paces one single cell per block and main tissue, from the block's own dictionary, and seeds that block's cells. Verification models and `eikonalMonodomainPvjCoupler` stop with an error when `ionicModels` is set. [purkinjeRestitution2D](../../tutorials/electrophysiologyProtocols/purkinjeRestitution2D/README.md) (`monodomain` variant) runs a Courtemanche half and a BuenoOrovio half.

### Front coefficient for the eikonal

`c0 = CV/sqrt(M)`, `M = sigma/(chi Cm)`, is the front coefficient an eikonal
myocardium takes to reproduce the conduction velocity of an ionic model. It
depends on the model and its state, not on the conductivity or the fibre
direction. The values, in s^-1/2, are the mesh-converged velocities of
monodomain cables with cells of 0.0125 to 0.05 mm, at 0.1334 S/m,
`chi` 140000 1/m and `cm` 0.01 F/m^2:

| Model | First beat | Paced at 1 Hz |
| --- | --- | --- |
| `TNNP` (epicardial) | 62 | 63 |
| `ToRORd_dynCl` (epicardial) | 57 | 57 |
| `TWorld` (epicardial) | 72 | 71 |
| `BuenoOrovio` (epicardial) | 73 | 74 |
| `Gaur` | 63 | 66 |
| `Courtemanche` | 49 | 49 |
| `Grandi` | 55 | 45 |
| `PerisYague` | 60 | 62 |
| `Stewart` | 89 | |
| `Trovato` | 56 | 57 |
| `AlievPanfilov` | 50 | 50 |

A velocity from a coarser monodomain mesh carries that mesh's error, which
differs along and across the fibre, so it does not give a `c0`.

### Differences from the published models

Every equation, constant or signal that differs from a model's publication
is listed here, with the reason in the model's own README.

| Model | Difference | Why |
| --- | --- | --- |
| `Gaur` | the gap flux enters `cai2` scaled by `vmyo1/vmyo2` (published: `vmyo2/vmyo1`) | the published scaling creates calcium whenever `cai` exceeds `cai2`; see [Gaur](Gaur/README.md#gap-flux-into-cai2) |
| `TTP06` | `V_rel` 0.102 and `k4` 0.005 ms⁻¹ (published table: 40.8 mM/ms and 0.000015 ms⁻¹) | the authors list the printed values as typing errors; see [TTP06](TTP06/README.md#differences-from-the-published-model) |
| `TTP06` | `R` 8314.472 and `F` 96485.3415 (published table: 8.3143 and 96.4867) | values of the authors' code and the CellML files |

### Extreme potentials

Under a shock `Vm` can reach volts and `Cai` far exceeds its physiological range, where a gate expression such as `1/(1 + exp(x))` would overflow and `FOAM_SIGFPE` would stop the run. The models evaluate these forms through `ionicModel/safeSigmoid.H`: the original expression wherever it does not overflow, the same value written with `exp(-x)` beyond. Other exponentials still bound the range; in `TNNP`, `alpha_h` overflows below about -4.9 V and the L-type calcium term above about +9.5 V.

### Clamps and guards

The models keep a clamp or guard only where a run can reach it. Those that remain:

| Where | What | Why it stays |
| --- | --- | --- |
| `BuenoOrovio` | `wInfty` uses `max(u, 0)` | reached whenever `u < 0`: a hyperpolarising stimulus, a shock or a diffusion undershoot, where `wInfty` would exceed 1 |
| Courtemanche, Gaur, Grandi, PerisYague, Stewart, TNNP, ToRORd_dynCl, Trovato, TTP06, TWorld | `fabs(x) < 1e-4` at the removable 0/0 points of rate and GHK expressions, evaluated with `xOverExpm1` and `ghkDrivingForce` | `Vm` passes through these bands during the upstroke; they give the exact limit where the formula gives 0/0 |
| `ToRORd_dynCl`, `TWorld` | `tau_rel >= 0.001` | published (O'Hara-Rudy) |
| `TWorld` | the embedded Land limits on `Ca_TRPN`, `lambda`, `Lfac`, `ca50` | published |
| Rush-Larsen updates (`ionicModel/rushLarsenUpdate.H`) | the series of `exponentialStep` when the self-derivative is near 0 | exact limit, reached by states whose rate does not depend on themselves |
| Cell integrator (`cellOdeModels`) | `tau > VSMALL` | separates gates from the other states, which carry `tau = 0` and advance with Euler |
| `safeSigmoid.H` | see [Extreme potentials](#extreme-potentials) | shocks only |
| `Fabbri` | its guards, `tau_y` and `Ca_jsr` floors included, are left as they are | a sinoatrial and Purkinje model, not part of the audit |

The piecewise gate definitions (`h` and `j` at -40 mV and the like) are the published models, not clamps.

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
The PDE still supplies prescribed voltage in volts.

Each model names its calcium state in its family information, next to
the voltage state (`Ca_i`, `Cai`, `cai` or `calcium_Cai`, depending on the
model). A model that names none provides no `Cai`. A model with two
cytosolic calcium regions names the second (`calcium2StateIndex`) and the
volume fraction of the first; it publishes their volume mix. `Gaur` is the
only one: it publishes `cai_avg`.

A model takes a signal from another model only where its own equations
read it: its family information lists those signals (`takesSignals`), and
its equations receive the values of the cell system's signals. `TWorld`,
`TNNP`, `TTP06` and `Gaur` read the troponin binding rate of a tension model
(`LandNiederer`, `LandNiedererTWorld`, `RDQ20MF`): with `troponinFeedback` on,
that rate replaces the model's own troponin binding in the calcium balance.

- `TWorld`: the rate replaces the binding rate of its troponin state.
- `TNNP`: the troponin share `Tn_c_max` (0.07 mM, not in the publication)
  leaves the rapid buffer `Buf_c` and binds at the received rate.
- `TTP06`: as `TNNP`, with `AC_Tn_c_max` (0.07 mM, not in the publication)
  taken from the cytosolic buffer `AC_Buf_c`.
- `Gaur`: troponin leaves the rapid buffers of both calcium regions; the
  calcium bound at the received rate is taken from `cai` and `cai2` in
  proportion to `cai_k/cai_avg`.

For any other ionic model `troponinFeedback` stops at set-up, because no
model consumes the rate.

A batched model integrates its mounted block on fixed steps itself, with the
time arithmetic, linear `Vm` extrapolant, per-cell substep and end
evaluation of its own `solveODE` step.

For example, pair `TNNP` with `LandNiederer` for calcium drive or with
`NashPanfilov` for voltage drive. The CPU batch equivalents use
`TNNPcompactBatched` with `LandNiedererBatched` or `NashPanfilovBatched`.
See [shared reaction settings](../electroMechanicalModels/README.md#shared-reaction-in-monodomain-and-bidomain).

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
execution; use a CUDA trace for kernel durations. `waitAndCurrentDownload`
includes waiting for GPU work. Nested profile sections are not additive.
Keep instrumented runs separate from unprofiled benchmarks.
