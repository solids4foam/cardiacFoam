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

### Signal-side contract

The base class depends on `ElectromechanicalSignalProvider` to ask for
signals such as `Vm` (canonical mV) and `Cai` (canonical mM).

`driveSignalScaleFactor()` is applied in the common scalar and batched
signal-read paths. It defaults to `1.0`; a model overrides it when its
published equations need a different input unit without changing the
provider contract. The original `LandNiederer` variants use `1000.0` to
consume `Cai` in µM; the `LandNiedererTWorld` variants leave it at `1.0` and
convert mM→µM inside their maths header instead. Both are correct — check the
input-convention block at the top of a model's maths header before adding or
removing a scale factor.

### Time-side contract

`timeScaleFactor()` converts OpenFOAM time (seconds) into the model's own
time unit; `scaledTime()` applies it. Unlike `driveSignalScaleFactor()` it is
**pure virtual**, mirroring `batchedIonicModel`: a defaulted `1.0` cannot
distinguish "this model runs on the OpenFOAM clock" from "nobody thought
about it", so every model states its own scale even when that scale is `1.0`.

| Model | `timeScaleFactor()` |
| --- | --- |
| `NashPanfilov`, `NashPanfilovBatched` | `1000/12.9` (Aliev-Panfilov dimensionless time) |
| `LandNiederer`, `LandNiedererBatched` | `1000` (ms) |
| `LandNiedererTWorld`, `LandNiedererTWorldBatched` | `1000` (ms) |
| `ManufacturedElectromechanics` | `1.0` |

## Cell ODE capability

`cellOde()` returns the model's
[cellOdeModel](../cellOdeModels/README.md), used when the core integrates
the tension model together with an ionic model:

| Model | Requires | Provides |
| --- | --- | --- |
| `NashPanfilov` | voltage | tension, as a state |
| `NashPanfilovBatched` | voltage | tension |
| `LandNiederer`, `LandNiedererBatched` | calcium | tension, troponin binding rate |
| `LandNiederer` with `calciumRegions 2` | calcium of each region, volume fraction of region 1 | tension of the cell, troponin binding rate of each region |
| `LandNiedererTWorld`, `LandNiedererTWorldBatched` | calcium | tension, troponin binding rate |
| `ManufacturedElectromechanics` | — | — |

Batched models share the block of `batchedActiveTensionModel`, which
evaluates each cell with the model's own hot-path function.

The core calls three further hooks:

- `cellStorage(links)` lends the model's state storage as a
  `cellStateView`.
- `acceptReaction(i, t, input, stage)` stores the accepted stretch and
  recomputes rates and algebraics on the accepted state.
- `previousStretch(i)` returns the stretch accepted at the previous step;
  the core forms the stretch rate from it. Models without stretch-rate
  dependence keep the default of one.

The tension of a coupled cell is reported in kPa, before `TaScale`.

## Concrete models

### `NashPanfilov`

- runtime name: `NashPanfilov`
- integration-point ODE model
- uses the shared base-class export and write machinery
- faithful to Nash & Panfilov (2004) Eq. (22c)/(23) and Table 1

### `LandNiederer`

- runtime name: `LandNiederer`
- original seven-state intact-human Land et al. (2017) model
- reports active (`AV_Ta`), passive (`AV_Tp`), and total (`AV_T`) tension;
  only active tension is supplied to the active-stress interface
- batched CPU/GPU runtime name: `LandNiedererBatched`

### `LandNiedererTWorld`

- runtime name: `LandNiedererTWorld`
- six-state contraction subsystem extracted from TWorld
- GPU-batched runtime name: `LandNiedererTWorldBatched`

For the folder-level overview, see [README.md](./README.md).
