# activeTensionModels

`src/activeTensionModels` holds the runtime-selectable active-tension models
built around the base class `Foam::activeTensionModel`. A model advances its
integration points on its own, driven by an
`ElectromechanicalSignalProvider`, or as one component of a coupled cell
together with an ionic model.

## Base class: `activeTensionModel`

`activeTensionModel/activeTensionModel.{H,C}`:

- runtime selection via `activeTensionModel::New(...)`
- owns the model dictionary and integration-point count
- discovers required upstream signals through `Requirements`
- binds an optional `ElectromechanicalSignalProvider`
- runs the shared `calculateTension(...)` loop
- provides generic export and write helpers through `activeTensionIO`
  (`genericWriter`)

### Library dependencies

Links `cellOdeModels`, `genericWriter` and the OpenFOAM `finiteVolume`,
`meshTools` and `ODE` libraries. It includes the headers of `couplingModels`
and, when CUDA is enabled, links the CUDA runtime.

### Batched layer

`batchedActiveTensionModel` derives from `activeTensionModel`, and each
`<Model>Batched` derives from it. It holds the shared block, which evaluates
each cell with the model's own hot-path function
(`batchedActiveTensionCore.H`, `batchedActiveTensionExecution.H`,
`batchedActiveTensionCoreCUDA.{H,cu}`); `landStretchRate.H` is shared by the
Land models.

### Signal-side contract

The base class depends on `ElectromechanicalSignalProvider` to ask for
signals such as `Vm` (canonical mV) and `Cai` (canonical mM).

`driveSignalScaleFactor()` is applied in the common scalar and batched
signal-read paths. It defaults to `1.0`; a model overrides it when its
published equations need a different input unit without changing the
provider contract. The `LandNiederer` variants and `RDQ20MF` use `1000.0` to consume `Cai`
in µM; the `LandNiedererTWorld` variants leave it at `1.0` and convert mM→µM
inside their maths header.

### Time-side contract

`timeScaleFactor()` converts OpenFOAM time (seconds) into the model's own
time unit; `scaledTime()` applies it. Unlike `driveSignalScaleFactor()` it is
pure virtual, as in `batchedIonicModel`: each model states its scale, also
when it is `1.0`.

| Model | `timeScaleFactor()` |
| --- | --- |
| `NashPanfilov`, `NashPanfilovBatched` | `1000/12.9` (Aliev-Panfilov dimensionless time) |
| `LandNiederer*`, `LandNiedererTWorld*` (scalar and batched) | `1000` (ms) |
| `RDQ20MF`, `RDQ20MFBatched` | `1.0` (s) |
| `ManufacturedElectromechanics` | `1.0` |

## Cell ODE capability

`cellOde()` returns the model's
[cellOdeModel](../cellOdeModels/README.md), used when the core integrates
the tension model together with an ionic model:

| Model | Requires | Provides |
| --- | --- | --- |
| `NashPanfilov`, `NashPanfilovBatched` | voltage | tension |
| `LandNiederer`, `LandNiedererBatched` | calcium | tension, troponin binding rate |
| `LandNiedererTWorld`, `LandNiedererTWorldBatched` | calcium | tension, troponin binding rate |
| `RDQ20MF`, `RDQ20MFBatched` | calcium | tension, troponin binding rate |
| `ManufacturedElectromechanics` | — | — |

A scalar model is itself a `cellOdeModel` (`cellOde()` returns the model);
a batched model returns the block of `batchedActiveTensionModel`.

The core calls three further hooks:

- `cellStorage(links)` lends the model's state storage as a
  `cellStateView`.
- `acceptReaction(i, t, input, stage)` stores the accepted stretch and
  recomputes rates and algebraics on the accepted state.
- `previousStretch(i)` returns the stretch accepted at the previous step;
  the core forms the stretch rate from it. Models without stretch-rate
  dependence keep the default of one.

The tension of a coupled cell is reported in kPa; the electromechanical model applies its own scaling
(`sequentialElectroMechanical`).

## Concrete models

### `NashPanfilov`

- runtime name: `NashPanfilov`
- integration-point ODE model
- uses the shared base-class export and write machinery
- batched runtime name: `NashPanfilovBatched`

### `LandNiederer`

- runtime name: `LandNiederer`
- seven-state Land model
- reports active (`AV_Ta`), passive (`AV_Tp`), and total (`AV_T`) tension;
  only active tension is supplied to the active-stress interface
- batched CPU/GPU runtime name: `LandNiedererBatched`

### `LandNiedererTWorld`

- runtime name: `LandNiedererTWorld`
- six-state contraction subsystem extracted from TWorld
- GPU-batched runtime name: `LandNiedererTWorldBatched`

### `RDQ20MF`

- runtime name: `RDQ20MF`
- 20 states: 16 joint states of three neighbouring regulatory units and the
  centre troponin, and 4 crossbridge moments
- its equations are in s; the rates given to a cell system are in 1/ms
- its troponin binding rate is the net binding flux over the 16 joint states,
  the algebraic `AV_boundTroponin_rate`; the batched model names it with
  `troponinRateAlgebraicIndex()`, since no single state carries it
- batched CPU/GPU runtime name: `RDQ20MFBatched`; the scalar and the batched
  model evaluate the same `RDQ20MFevaluate` of `RDQ20MF_2020.H`
- in electromechanics it takes calcium, the fibre stretch and its rate (limited
  to `maxLambdaRate`) and gives `Ta` in kPa to the solid
- above a stretch of 1.28 its calcium dissociation constant is not positive and
  the run stops

### `ManufacturedElectromechanics`

- runtime name: `ManufacturedElectromechanics`
- manufactured-solution model in `verificationModels/`; `requirements()` is
  defined in its `.C`, and it has no `cellOde()`

For the folder-level overview, see [README.md](./README.md).
