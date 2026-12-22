# ionicModels

`src/ionicModels` holds the runtime-selectable cellular models used by
cardiacFoam. Models are constructed through the `Foam::ionicModel` factory and
selected from the `ionicModel` entry of the dictionary the caller passes:
`ionicProperties` for the myocardium, the `ionic` sub-dictionary of a
`conductionSystemProperties` entry for a conduction network.

The compiled model set, from `src/ionicModels/Make/files`:

Scalar models: `AlievPanfilov`, `BuenoOrovio`, `Courtemanche`, `Fabbri`,
`Gaur`, `Grandi`, `PerisYague`, `Stewart`, `TNNP`, `ToRORd_dynCl`,
`Trovato`, `TWorld`.

Batched (SoA) models: `AlievPanfilovBatched`, `BuenoOrovioBatched`,
`CourtemancheBatched`, `FabbriBatched`, `GaurBatched`, `GrandiBatched`,
`PerisYagueBatched`, `StewartBatched`, `TNNPBatched`, `ToRORd_dynClBatched`,
`TrovatoBatched`, `TWorldBatched`.

Verification models: `monodomainFDAManufactured`, `bidomainFDAManufactured`,
`bathBidomainFDAManufactured`.

## Directory layout

```text
src/ionicModels/
├── ionicModel/                    # Base class, factory, selectors, batched/GPU support headers
├── ionicPopulations/              # The ionic populations of a domain, built from ionicProperties
├── ionicTemplates/                # Per-region Vm and Cai single-cell templates, templateSignalProvider
├── verificationModels/
│   ├── monodomainFDAManufactured/     # Manufactured monodomain ionic wrapper
│   ├── bidomainFDAManufactured/       # Manufactured bidomain ionic wrapper
│   └── bathBidomainFDAManufactured/   # Manufactured bath-bidomain ionic wrapper
├── AlievPanfilov/
├── AlievPanfilovBatched/
├── BuenoOrovio/
├── BuenoOrovioBatched/
├── Courtemanche/
├── CourtemancheBatched/
├── Fabbri/
├── FabbriBatched/
├── Gaur/
├── GaurBatched/
├── Grandi/
├── GrandiBatched/
├── PerisYague/
├── PerisYagueBatched/
├── Stewart/
├── StewartBatched/
├── TNNP/
├── TNNPBatched/
├── ToRORd_dynCl/
├── ToRORd_dynClBatched/
├── Trovato/
├── TrovatoBatched/
├── TWorld/
├── Make/
└── lnInclude/
```

## Base class

The central abstraction is `Foam::ionicModel` in
`src/ionicModels/ionicModel/ionicModel.H`. It provides:

- runtime selection through `ionicModel::New(...)`
- an adaptive `cellIntegrator` for models that integrate themselves
- per-integration-point ODE step sizes via `step_`
- dictionary-backed configuration storage
- tissue or dimension selection helpers
- stimulus protocol storage through `StimulusProtocol`
- generic I/O hooks for state, algebraic, rate, and constant export
- electromechanical coupling signals through `ElectromechanicalSignalProvider`

The factory's own runtime name is `TypeName("ionicModel")`. Derived classes
register with:

```cpp
addToRunTimeSelectionTable(ionicModel, MyModel, dictionary);
```

## `ionicModel/` support layers

- `ionicSelector` — shared tissue/dimension selection logic
- `ionicModelFamilyInfo` — state, voltage and clock metadata shared by the
  scalar and batched form of a model
- `ionicReactionBlock` — the `cellOdeModel` of a configured scalar or
  batched model
- `ionicHeterogeneity` — region-parsing and weight-math utilities (no model dependencies)
- `ionicHeterogeneityOrchestrator` — free-function orchestration layer for heterogeneity dispatch
- `compositeIonicModel` — one member ionic model per `ionicModels` block, each on its own integration points
- `ionicConstantOverrides` — the scale and set operations of an `ionicConstantOverrides` block on the model constants, global, per tissue or per region
- `configuredIonicModel` — shared scalar integration, accepted states and heterogeneity support
- `batchedIonicCore` — compact SoA storage helpers for batched execution
- `batchedIonicModel` — reusable batched execution base
- `configuredBatchedIonicModel` — heterogeneity support layer for batched models (provides `HETEROGENEOUS_CONSTANTS_` and forwarding overrides) and the shared model construction: a model supplies `initConsts`, the base builds its constants, initial states and per-tissue constants
- `batchedKernelExecution` — batched execution helpers

These headers are the shared infrastructure behind all 12 `<Model>Batched`
classes and every scalar model in `Make/files`.

## Effective derived-class contract

Use `ionicModel::advanceReaction(start, dt, Vm, Im)` for a standalone
population. Times are in seconds and prescribed voltages are in volts.
The entry point validates field sizes and clears the optional voltage ramp
after each call. `solveODE` is the internal model dispatch hook.
Current-only evaluation uses `evaluateIonicCurrent` and leaves accepted
states unchanged.

For scalar models derived from [configuredIonicModel](ionicModel/configuredIonicModel.C)
the base provides `solveODE` and `derivatives`. Implement these hooks in each model.

- `familyInfo()` supplies the same [family metadata](ionicModel/ionicModelFamilyInfo.H)
  as the batched model. Native voltage is `(mV + offsetMv)/spanMv` and
  native time is `ms/timeDivisor`; `vmTransform` maps native voltage back
  for output.
- `nativeRates(...)` evaluates a trial state at the given point and time.
- `finishPoint(...)` updates accepted rates and algebraics and returns current.
- `nEqns() const` specifies the full standalone state width.

A standalone scalar model advances its own state rows with its own
`ODESystem` and `odeSolver()`. A prescribed voltage
ramp enters the voltage rate as
`VmRateSI * vmInputScale()/timeScale()`, in native voltage per native
time. Batched models advance with the fixed `euler`, `RL1` or `RL2`
method of their `ODESolver` block.
Manufactured models and device kernels keep their own execution.

## Cell ODE capability

`cellOde()` returns the model's [cellOdeModel](../cellOdeModels/README.md),
used when the core integrates the ionic model together with a tension
model. `ionicSignalBlock` publishes the full native state of every
configured model: voltage as a state signal and calcium when the model
has a cytosolic calcium state. `ionicReactionBlock` adds the rates of a
scalar model; `batchedIonicReactionBlock` lets a batched model advance its
own block. A model reads another model's signal only through its family's
`takesSignals`: its block requires them, and its rates receive the values
of the cell system's signals (`nativeRates`, `finishPoint`, and the batched
`evaluateHotPathWithSignals`). T-World has no cross-bridge states and no
tension of its own (a tension model provides them); with troponin feedback
its troponin occupancy follows the binding rate the tension model returns.

The core calls further hooks:

- `prepareReaction(i, volts, input)` selects how the cell takes its
  voltage and stimulus, and sets the voltage state from the PDE for a
  scalar model.
- `beginReaction(start, dt, Vm)` starts the interval of all the model's
  points. A batched model on fixed steps sets it up as its own step does:
  the voltage through `vmToState`, the SBDF2 extrapolant, the method.
- `cellStorage(links)` lends the model's state storage as a
  `cellStateView`.
- `endReaction(i, input, stage, links)` evaluates point i at the end of
  the interval, synchronises its outputs and returns the ionic current;
  `endReactions(current)` does so for every point of a system on the
  device;
  `finishReaction()` closes the interval of all the points. A scalar
  model evaluates through `reactionCurrent(i, t, stage, links)`.

A batched model on fixed steps integrates its own block in the shared
system (`batchedIonicReactionBlock`): each substep evaluates its cells with
the hot path of its own step and updates them with its own rule (gates,
fast states, coupled pairs, RL2), with the same time arithmetic, voltage
and end evaluation: the per-cell substep and end of
`BatchedKernelModelPolicy` serve both. A model whose equations read a
signal of another model overrides `evaluateHotPathStateWithSignals`.
Mounted with a tension model without feedback, its states are those it
reaches alone. As with `solveOnHost`, each final class implements
`reactionAdvance` and `endReaction` with `reactionAdvanceImpl(*this, ...)`
and `endReactionImpl(*this, ...)`, so that the substep calls the model's
hot path without dispatch, as its own step does. The block publishes the
voltage and calcium of a cell from those two states only.

On the device a mounted batched model runs the kernels of its own device
step: `solveOnDevice` is `beginDeviceInterval`, then per substep
`deviceVoltage` (the extrapolated voltage) and `deviceSubstep` (its fused,
Rush-Larsen or RL2 kernels), then `endDeviceInterval` (the current). In a
system on the device, `beginReaction` opens the same interval, the block's
`publishDevice` applies the substep voltage and writes VM (mV) and CAI to
the system's signal rows, `advanceDevice` runs `deviceSubstep`, and
`endReactions` closes the interval and returns the current of every point.
Its states are therefore those it reaches alone on the device. A model is
on the device when `batchedBackend` selects it; `useHost()` brings its states
to the host when the system runs there.

A model integrating a slice of a coupled cell reports voltage in mV and
calcium in mM, and returns rates per ms.

Common optional overrides used in the current tree:

- `supportedTissueTypes()`
- `supportedDimensions()`
- `verificationFamily()`
- `geometricDimension()`
- `ioStatesPtr()`, `ioAlgebraicPtr()`, `ioRatesPtr()`, `ioConstantsPtr()`
- `ioStateNames()`, `ioAlgebraicNames()`, `ioConstantNames()`
- `hasSignal(...)`, `signal(...)` when a model wants custom coupling behaviour

**Heterogeneity support:** scalar models gain it by inheriting from
`configuredIonicModel` rather than overriding `configureIonicHeterogeneity(...)`
directly. Exception: `ToRORd_dynCl` overrides this method to apply per-cell
initial-state blending via its own `HETEROGENEOUS_INITIAL_STATES_` member.
Batched models inherit from `configuredBatchedIonicModel` and return all three
anatomical tissue types from `supportedTissueTypes()`.

## Tissue and dimension selection

Selection is centralised in `ionicSelector`:

- `selectTissue(...)` reads `tissue`
- `selectDimension(...)` reads `dimension`

Default tissue names: `epicardialCells`, `mCells`, `endocardialCells`,
`myocyte`. Default geometric dimensions: `1D`, `2D`, `3D`. Physiological
models use `tissue`; manufactured models use `dimension`.

## ODE solver integration

The ionic dictionary supplies an `ODESolver` block, and the model family
selects its method there ([model settings](../cellOdeModels/README.md#model-settings)):
scalar models an OpenFOAM ODE solver, batched models `euler`, `RL1` or
`RL2`.

## Stimulus handling

The base class stores a `StimulusProtocol` loaded via
`stimulusIO::loadStimulusProtocol(dict)`. Standard ionic models typically use
`singleCellStimulus`-style inputs. A caller that gives a cell a
pulse window evaluates the protocol at `trialTime`, which places a trial
inside the first pulse when the trial time is in the window and after it
otherwise; `activationPulseDuration`
gives that pulse's duration in ms for a cell excited at its activation time,
and stops when the protocol has no such pulse. Manufactured models provide
their own
analytical behaviour and generally skip this path. Stimulus setup lives at the
ionic-model layer, separate from the PDE-level external-stimulus blocks used
by spatial solvers.

## Generic I/O and export

`ionicModel` supports generic writing and exporting when the derived class
provides metadata and storage hooks: state names, algebraic names, constant
names, and state/algebraic/rate storage pointers. This metadata drives
single-cell trace output, export of selected variables to `volScalarField`s,
debug output filtering, and coupling-signal discovery.

```text
outputVariables
{
    export (...);
    debug  (...);
}
```

## Coupling signals

`ionicModel` implements `ElectromechanicalSignalProvider`. The base
implementation can expose signals such as `Vm` and `Cai` from the ionic
metadata when a derived model provides recognisable state names. Some models
override `hasSignal(...)` or `signal(...)`; several simply use the base
implementation.

## Tissue heterogeneity

Ionic models can optionally support spatial heterogeneity of cellular
phenotypes through the `ionicHeterogeneity` dictionary block, letting endo/M/
epi (or other) tissue types coexist on one mesh via smooth or sharp
transitions, or named mesh regions.

- `namedRegions`: field-value-based regions with optional blending; endo/M/epi
  transmural bands are expressed as three regions tiling `[0,1]`.
- `cellZoneRegions`: hard-boundary mesh cell-zone assignment.
- `mode` is required whenever `ionicHeterogeneity` configures region-based
  heterogeneity; there is no default.
- `gradientAxes`: optional named exponential-scaling overlay axes (e.g.
  `apicobasal`), each composing multiplicatively on top of the transmural
  blend.

See `ionicHeterogeneity.H` and `ionicHeterogeneityOrchestrator.H` for the
implementation. In both scalar and batched/GPU form, only `BuenoOrovio`,
`TNNP`, `ToRORd_dynCl` and `TWorld` (and their `Batched` counterparts)
natively define three distinct tissue-type presets (`endocardialCells`,
`mCells`, `epicardialCells`), each with its own built-in constant set. The
other eight models are natively single-type — `supportedTissueTypes()`
reports `myocyte` only — but a region can still be given endo/M/epi-like
behaviour by hand: declare it with `baseline myocyte` and layer an
`ionicConstantOverrides.<name>` block on top to override the constants that
differ for that region.

## Composite ionic model

`compositeIonicModel` is an `ionicModel` that owns one member model per block
and the block of every integration point. Each member is an ordinary model
built by `ionicModel::New` on its own points, so scalar, batched and GPU
members can be combined.

- `advanceReaction` gathers `Vm` and any SBDF2 ramp into each member and
  scatters `Iion` back. `evaluateIonicCurrent` uses the same point mapping
  for a current refresh at prescribed `Vm`.
- `visitPopulations` exposes the members and their point maps at assembly.
  In coupled tissue, each member advances directly against a mapped view
  of the mesh-order tension states. The composite owns the maps for the
  lifetime of all mounted populations.
- `signal(i, s)` asks the member that owns point `i`.
- Restart: each member reads and writes `<Model>State.<block>`;
  `VmFromState` and `refreshRestartState` go through each member's points.
- Export: each member exports into a buffer of its own points, which is
  copied to the cells of its block.
- `exportFields` and `configureIonicHeterogeneity` stop with an error: the
  heterogeneity belongs to each member.

The composite is not in the run-time selection table, since it needs the
point-to-block map. `ionicPopulations` builds it from the `ionicModels`
block, assigns cells to blocks from each block's `cellZone` or `field`
range, and configures each block's `ionicHeterogeneity` on its member.

## Ionic populations

`ionicPopulations` builds and owns the ionic model of a domain and lists
its populations: each model with its points and the main tissue of every
point. The myocardium, the eikonal-ionic myocardium, a conduction network,
the single-cell solver and each pre-paced single cell are built through it.

- From a dictionary alone: one model, one population of one tissue (its
  `tissue` entry).
- From `ionicProperties` on the myocardium: one model, or a composite with
  one population per `ionicModels` block. Each population's
  `ionicHeterogeneity` is configured on its model; with `namedRegions` or
  `cellZoneRegions` its main tissues are the regions, and each point's is
  its region (the dominant one inside a blend transition).
- The cell reaction mounts one system per population, and pre-pacing paces
  one single cell per main tissue and seeds each point from its own.

## Manufactured ionic models

Three manufactured ionic-model wrappers — `monodomainFDAManufactured`,
`bidomainFDAManufactured`, `bathBidomainFDAManufactured` — differ from the
physiological models in two ways: they select by `dimension` instead of
tissue type, and they expose verification metadata through
`verificationFamily()` and `geometricDimension()`. They are used with the
verification infrastructure in `src/verificationModels`, not as standalone
physiological cell models.

## Notes on naming

Two naming conventions matter here, and should not be conflated:

- folder / runtime ionic-model name: `monodomainFDAManufactured`,
  `bidomainFDAManufactured`, `bathBidomainFDAManufactured`
- verification-model name: `manufacturedFDAMonodomainVerifier`,
  `manufacturedFDABidomainVerifier`, `manufacturedFDABathBidomainVerifier`

## Batched (SoA) support layer

Each physiological model has a `<Model>Batched` counterpart, deriving from
`configuredBatchedIonicModel` and using Structure-of-Arrays memory layout for
vectorised and GPU execution:

- `<Model>ComputeVariablesBatch` — the single `CARDIAC_HOST_DEVICE inline`
  function in `<Model>Batch.H` that processes a range `[beginCell, endCell)`.
- `<Model>StateTables.H` — the compile-time gate table (state, `tau` and
  steady-state support slots), fast-state and coupled-pair tables of the
  model. The host and the device Rush-Larsen steps read the support slots
  that `<Model>ComputeVariablesBatch` writes; the host calls that kernel as a
  batch of one (`evaluateHotPathKernel`).
- `<Model>BatchedInfo()` — the `ionicModelFamilyInfo` description of the
  batched model: support size, `Iion` slot and scale, the state tables,
  `initConsts` and the device variants. `configuredBatchedIonicModel` builds
  the host state updates from it and runs the device step for every model.
- `<Model>Batched_cuda.cu` — the rates function the device kernels call and
  its state tables, instantiated through `batchedDeviceLaunch`.
- Compact support — a `<MODEL>_BATCH_SUPPORT_INDEX` enum defining a tight
  per-cell buffer holding effective `tau`/`gInf` pairs plus `Iion_cm`.

Each batched model is registered as `<Model>compactBatched`.
