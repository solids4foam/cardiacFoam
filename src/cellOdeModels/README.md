# cellOdeModels

Local cell equations and their integration, shared by the ionic and the
active-tension models. The library links only OpenFOAM's ODE and core
libraries and reads the signal list of
[couplingModels](../couplingModels/README.md); neither model family
includes the other.

## What's available

| Class | What it is |
|---|---|
| [`cellOdeModel`](cellOdeSystem/cellOdeModel.H) | The interface a model implements to take part in a local system: state width, signals and rates. A model overrides `batchRates` and `publishBatch` only with a native kernel; the defaults call `cellRates` and `publishCell` one cell at a time. |
| [`cellComponent`](cellOdeSystem/cellComponent.H) | What a model family exposes to be mounted: its `cellOdeModel`, its state storage, its `ODESolver` dictionary, the method it selected there and whether it is batched. `ionicModel` and `activeTensionModel` both implement it. |
| [`cellOdeSystem`](cellOdeSystem/cellOdeSystem.H) | The equations of one cell assembled from one or more components, evaluated in dependency order. |
| [`cellPopulation`](cellOdeSystem/cellPopulation.H) | The cells of one system over a population: advances any range, adaptively one cell at a time or in fixed steps over batches, and observes and restores single cells. |
| [`cellIntegrator`](cellIntegrators/cellIntegrator.H) | The integration methods: OpenFOAM's adaptive solvers, explicit `euler`, `RL1` and `RL2`. `cellPointEquations` binds one point of a `cellPointRates` to an adaptive solver. |
| [`cellIntegrationPlan`](cellIntegrators/cellIntegrator.H) | The method, tolerances and substeps of each component: the method each model selected, and the controls of the models' `ODESolver` blocks that their shared solve takes. |

## Components

A component declares the width of its state slice and three sets of
signals. The signals are those of `CouplingSignal` in `couplingModels`,
each with one unit; `cellOdeCoupling` holds one value per signal:

- **state signals**, published from its own trial state before any rate
  is evaluated: voltage (mV) and calcium (mM) for an ionic model;
- **rate signals**, produced while its rates are evaluated: tension (kPa)
  and the troponin binding rate (1/ms) for a Land model;
- **required signals**, which another component, the caller or an
  external provider must supply: calcium, fibre stretch and its rate
  (1/ms) for a Land model.

Time inside a local system is in ms. Each component converts to its own
clock and units. The caller prescribes the signals no component provides,
such as the fibre stretch, in `cellOdeInputs`, and names them when it
builds the system. A prescribed voltage and its rate, and a local pulse,
arrive there too. An error about signals names them.

## Assembly

`cellOdeSystem` places the components one after another in the order
given. At construction it rejects a missing provider, two providers of
the same signal, a selected exchange that no component consumes and a cycle
of rate signals. It then orders the components so that every rate input
is computed before the component that reads it.

At each trial stage every component first publishes its state signals
from the trial state; the components then evaluate their rates in that
order. Calcium is therefore known when Land evaluates, and an ionic model
whose equations read the troponin binding rate (T-World, TNNP, TTP06, Gaur) uses
the rate Land returns in the same stage. An observation
pass re-evaluates the rate providers on the accepted state, so tension
and current never come from a rejected trial.

## Integration

**Adaptive.** Any OpenFOAM `ODESolver` without a Jacobian (for example
`RKF45`). Each cell is one solve with its own error test. The population
keeps the step estimate of every cell from one interval to the next; every component keeps its own `absTol` and `relTol` for its
slice of the state.

**Fixed.** `euler`, `RL1` and `RL2`. Each model advances its own block
with its own rule (`cellOdeModel::advanceBatch`, explicit Euler by
default). A model whose substep would read a signal of another model
refuses that method in the system (`supports`). A model with state signals
only may evaluate its rates inside `advanceBatch`. A batched
ionic model uses the update of its own step: Rush-Larsen gates, the
exponential update of its fast states and coupled pairs, and `RL2`, which
evaluates the model at the midpoint and so needs no signal of another
model. Every rate of a substep is evaluated before any state is updated.

## Model settings

Each model owns one `ODESolver` block in its own dictionary
(`ionicProperties`, `activeTensionProperties`, or an embedded ionic
configuration), and each model family selects its method there: the
scalar models an OpenFOAM ODE solver, the batched ionic models `euler`,
`RL1` or `RL2`, the batched tension models `euler`. Another name stops
the run at the model's own selection, which lists its methods. As
elsewhere in OpenFOAM, a key the selected method does not read is
ignored.

```foam
ODESolver
{
    solver   RKF45;
    absTol   1e-8;
    relTol   1e-6;
    maxSteps 10000;
}
```

```foam
ODESolver { solver RL1; substeps 4; }
```

A batched model integrated on its own (no tension model in the same
cell system) uses its own kernels for the fixed methods, on the host or on
a CUDA device (`batchedBackend`). A shared system runs on the device when
every member keeps its states there (`batchedBackend auto` or `cuda` on a
CUDA build with a device) and integrates its block there with its method;
otherwise it runs on the host, and an explicit `cuda` stops the run. See
[Device](#device).

`substeps` (default 1, at least 1) belongs to the fixed methods and
`absTol`, `relTol` and `maxSteps` to the adaptive ones. Names are case
sensitive: OpenFOAM's `Euler` is an adaptive implicit method of the scalar
models, `euler` the explicit fixed one of the batched models.

## Shared stages

When an ionic and a tension model are integrated together, both are
scalar (adaptive) or both batched (fixed).

- Adaptive components share one solve. Tolerances stay per component.
  The other controls of all components (the solver, `maxSteps`, ...) apply
  to the whole solve; one solve cannot take two values of a control, so a
  control that both set must have the same value.
- Fixed components choose their methods independently. The substep
  count is the first component's (the ionic model's; 1 when omitted), the
  count it takes alone; another component may repeat it only with the
  same value. Each batch carries its substep, so that a model computes
  its own substep times.

## State ownership

The models keep their own state storage. A
[`cellStateView`](cellOdeSystem/cellOdeModel.H) lends it to the population:
rows for scalar models, state-major arrays for batched ones, an optional
list of active state slots and an optional map from population index to
the model's own point index. The models and their storage must outlive
the population.

For an adaptive solve the population gathers a cell into a work vector
and writes the accepted result back. A fixed step updates the model's
arrays in place, `batchSize` cells at a time in batches aligned to the
population. `state(i)` returns that shared work vector; copy it before
the next read or advance.

## Device

`cellModelAssembly::mount` chooses one backend per system: the device when
every member is on the device (`cellComponent::onDevice`) and its block
supports the device with its method (`cellOdeModel::supportsDevice`); else
every member is told to use the host (`cellComponent::useHost`). A system on
the device advances all its cells at once, one thread per cell, with the
same stages as on the host: each model publishes its state signals
(`publishDevice`), the rates follow in dependency order (`ratesDevice`), then
each model updates its own block (`advanceDevice`). The population owns the
shared device arrays (`cellDeviceMemory`, built with CUDA only): one row of
cells per coupling signal and each block's point map. The rows are
signal-major: the row of signal `s` starts at `signals + s*count`. `pointMap`
(device) takes a lane to the model's point, and is `nullptr` when lane and
point coincide. Each model keeps its states in its own device storage. The
tension model is shared, so when one population runs on the host, the
populations mounted before it do too. The prescribed signals are uploaded once
per step; `observeDevice` evaluates the rate signals of the accepted states
at the end, and `deviceSignal` downloads a row.

Cells excited at their activation time take their pulse windows to the
device: the population uploads them each step (`uploadPulses`) and the batch
carries them (`stimulusOn`, `stimulusOff`), so that a model evaluates each
cell at its own trial time, as on the host.

With troponin feedback the ionic kernels read the binding-rate row that the
tension model writes in the same evaluation, as the host passes its signal
list (`batchedDeviceArgs::signals`). RL2 with feedback is refused on both
backends.

## Activation pulses

A caller that excites cells at their activation time (the ionic cells of
`myocardiumModel eikonalIonic`) leaves `useProtocol` and
`prescribedVoltage` off and sets each cell's pulse window
(`cellOdeInputs::stimulusOn`, `stimulusOff`, in ms). All cells advance
together over the step. All cells of a population are stimulated the same
way: by pulse windows, or all by the protocol or a prescribed voltage. The
ionic component evaluates its own protocol at
`ionicModel::trialTime`: inside the first pulse when the trial time is in
the window and after it otherwise. A fixed method sees the window at its
trial times, so that the pulse is resolved to the substep.

## Verification

The [configuration checks](../../tutorials/configurationChecks/README.md)
run a single T-World cell with Land tension, with troponin feedback off
and on (the two runs must differ), and stop a scalar ionic model paired
with a batched tension model. The
[singleCell](../../tutorials/electrophysiologyProtocols/singleCell/README.md)
and
[springSupportedSlab](../../tutorials/electromechanicsProtocols/springSupportedSlab/README.md)
regressions check the coupled results.
