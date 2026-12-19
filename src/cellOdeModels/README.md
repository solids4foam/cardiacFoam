# cellOdeModels

Local cell equations and their integration, shared by the ionic and the
active-tension models. The library links only OpenFOAM's ODE and core
libraries and reads the signal list of
[couplingModels](../couplingModels/README.md); neither model family
includes the other.

## What's available

| Class | What it is |
|---|---|
| [`cellOdeModel`](cellOdeSystem/cellOdeModel.H) | The interface a model implements to take part in a local system: state width, signals, initial state and rates. |
| [`cellComponent`](cellOdeSystem/cellComponent.H) | What a model family exposes to be mounted: its `cellOdeModel`, its state storage, its `ODESolver` dictionary and whether it is batched. `ionicModel` and `activeTensionModel` both implement it. |
| [`cellOdeSystem`](cellOdeSystem/cellOdeSystem.H) | The equations of one cell assembled from one or more components, evaluated in dependency order. |
| [`cellIntegrationGroup`](cellOdeSystem/cellIntegrationGroup.H) | Advances a range of cells of one system, adaptively one cell at a time or in fixed steps over a range. |
| [`cellIntegrator`](cellIntegrators/cellIntegrator.H) | The integration methods: OpenFOAM's adaptive solvers, explicit `euler` and `rushLarsen`. |
| [`cellIntegrationPlan`](cellIntegrators/cellIntegrator.H) | The method, tolerances and substeps of each component, read from the models' `ODESolver` blocks. |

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
order. Calcium is therefore known when Land evaluates, and T-World can
use the troponin binding rate Land returns in the same stage. An observation
pass re-evaluates the rate providers on the accepted state, so tension
and current never come from a rejected trial.

## Integration

**Adaptive.** Any OpenFOAM `ODESolver` without a Jacobian (for example
`RKF45`). Each cell is one solve with its own error test. The group
keeps the step estimate of every cell from one interval to the next; every component keeps its own `absTol` and `relTol` for its
slice of the state.

**Fixed.** `euler` advances every state explicitly. `rushLarsen` uses the
exponential update for states with a finite gate time constant above
`VSMALL` and a finite steady state, and explicit Euler for all others.
`rushLarsen2`, the second-order scheme, is available for a batched ionic
model integrated on its own (see
[ionicModels](../ionicModels/README.md)); a shared system stops on it.
Every rate and gate coefficient of a stage is evaluated before any state
is updated. Fixed methods need a batched model.

## Model settings

Each model owns one `ODESolver` block in its own dictionary
(`ionicProperties`, `activeTensionProperties`, or an embedded ionic
configuration). Integration entries outside that block are rejected.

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
ODESolver { solver rushLarsen; substeps 4; }
```

A batched ionic model uses its own update for the fixed methods, with an
exponential update of its fast non-gate states, alone or in a shared
system. `rushLarsen2` is for an ionic model integrated on its own; a
shared system rejects it.

In the myocardium reaction step a shared system of batched models runs
on a CUDA device when every model in it selects the device
(`batchedBackend`) and the methods are fixed. Ionic heterogeneity, and
several ionic models over regions (`ionicModels`) with one tension model,
run there too: each ionic model advances its own cells with the tension
model's cells of its region, which the tension model copies into compact
device arrays at the start of the time step and back at its end. The
group holds the coupling signals of its cells on the device: in each
stage every model publishes its signals there and evaluates its rates
from them, and only the ionic current and the signals of the accepted
state come back to the host each time step. Otherwise the models give up their device and the
system runs on the host; a model that named `cuda` explicitly stops with
the reason. The single-cell solver and pre-pacing run on the host.

`substeps` belongs to the fixed methods and `absTol`, `relTol` and
`maxSteps` to the adaptive ones. Names are case sensitive: OpenFOAM's
`Euler` is an adaptive implicit method, `euler` the explicit fixed one.

## Shared stages

When an ionic and a tension model are integrated together, both must
use adaptive methods or both fixed ones.

- Adaptive components must name the same solver. Tolerances stay per
  component. All other controls are taken from the first component (the
  ionic model); another component may repeat a control only with the same
  value. A `maxSteps` given by any component applies to the whole solve.
- Fixed components may choose `euler` and `rushLarsen` independently. A
  `substeps` given by any component applies to both; two different
  counts are rejected.

## State ownership

The models keep their own state storage. A
[`cellStateView`](cellOdeSystem/cellOdeModel.H) lends it to the group:
rows for scalar models, state-major arrays for batched ones, an optional
list of active state slots and an optional map from population index to
the model's own point index. The models and their storage must outlive
the group.

For an adaptive solve the group gathers a cell into a work vector and
writes the accepted result back. A fixed step updates the model's arrays
in place. `states(lane)` and `acceptedPoint(k)` return that shared work
vector; copy it before the next read or advance.

## Local pulses

A caller that splits the interval at stimulus edges sets
`cellOdeInputs::stimulated` and leaves `useProtocol` off. The ionic
component then evaluates its own single-pulse protocol at
`stimulusIO::localPulseTime`, inside the pulse when stimulated and after
it otherwise.

## Verification

The [configuration checks](../../tutorials/configurationChecks/README.md)
run a single T-World cell with Land tension, with troponin feedback off
and on (the two runs must differ), and stop a scalar ionic model paired
with a batched tension model. The
[singleCell](../../tutorials/electrophysiologyProtocols/singleCell/README.md)
and
[springSupportedSlab](../../tutorials/electromechanicsProtocols/springSupportedSlab/README.md)
regressions check the coupled results.
