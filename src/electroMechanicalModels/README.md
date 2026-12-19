# electroMechanicalModels

The electromechanics part of the core: it couples the electrophysiology to a solid, using solids4foam as the solid backend. Built only in full mode.

## What's available

- `sequentialElectroMechanical`: each timestep it advances the electrophysiology, computes the active tension `Ta` with the chosen active-tension model, and advances the solid, in one pass with no outer correctors. `electroMechanicalModel` is its base class; it follows solids4foam's `fluidSolidInterface` pattern, which is also the intended route to fluid–structure interaction.

Input is two dictionaries in the case's `constant/`: `electroMechanicalProperties` selects the model with `electroMechanicalModel` and holds the coupling directly after it (`electroRegion`, `solidRegion`, `TaScale`, `activeTensionSignal`, `activeTensionTemplates`, `verificationModel`), and `activeTensionProperties` holds the active-tension model (`activeTensionModel`, its `constants`, `initialStates`, ODE settings and outputs). The electrophysiology reads its own dictionaries from `constant/<electroRegion>/`, starting with `electroProperties`.

```cpp
// constant/activeTensionProperties
activeTensionModel  LandNiedererTWorld;

ODESolver
{
    solver      RKF45;
    absTol      1e-8;
    relTol      1e-6;
}
```

## Where the tension model gets its signal

The solid receives one field from the cell models, the active tension
`Ta`, and returns the fibre stretch of the previous step. That is the same
on every path. `activeTensionSignal` selects only where the tension model
reads `Vm` or `Cai`:

| `activeTensionSignal` | `Vm` and `Cai` come from | Ionic ODE in the tissue | Feedback to calcium |
|---|---|---|---|
| `electro` (default) | the ionic model of monodomain or bidomain, in the same cell system as the tension model | yes | with `troponinFeedback yes;` |
| `localCells` | one ionic cell per mesh cell, started by the eikonal activation, in the same cell system | yes | with `troponinFeedback yes;` |
| `templates` | a trace computed once per region, read at `t - activationTime` | no | no |

`templates` is the cheap path. At set-up one single cell per
`ionicHeterogeneity` region (that of `ionicProperties`, or of
`myocardiumProperties` for an eikonal heart) is paced and its `Vm` and
`Cai` over one beat are stored. During the run no ionic model is
integrated: each cell reads its region's trace at `t - activationTime`,
the tension model integrates its own states with that calcium and the
fibre stretch, and `Ta` goes to the solid. With an eikonal heart the
activation is solved once in the first step and the controlDict `deltaT`
drives the run. The trace is fixed before the mechanics starts, so
stretch changes the tension but not the calcium.

`activeTensionTemplates` takes the same entries as `eikonalECG`'s
`personalizedTemplates`
([eikonalECG README](../electroModels/ecgModels/eikonalECG/README.md)):

```cpp
// constant/electroMechanicalProperties
electroMechanicalModel  sequentialElectroMechanical;

electroRegion        electro;
solidRegion          solid;
activeTensionSignal  templates;   // electro (default) | localCells | templates
activeTensionTemplates
{
    ionicModelConfig { ionicModel TNNP; tissue epicardialCells; ODESolver { solver RKF45; } singleCellStimulus { ... } }
    nBeats     1;
    duration   0.5;
    dt         1e-5;
}
```

The two regions must have the same mesh with the same cell order, because `Ta` and the fibre stretch are passed by cell index. The run stops at start-up if the cell centres differ. Copy one mesh to both regions, renumber it before copying (`renumberMesh` on one region alone changes its cell order), and decompose both regions in the same way.

The solid needs the fibre field `f0`, e.g. from [setFibreField](../../applications/utilities/setFibreField/README.md). It is read from the start time of the run or, if it is not there, from `0`.

To be able to restart a run, set `restart yes;` in the solid model's `<solidModel>Coeffs` in `constant/solid/solidProperties` from the first run on, so that solids4foam writes the fields it restarts from. Then set `startFrom latestTime;` in `system/controlDict` and run again.

## Folders

```text
src/electroMechanicalModels/
├── electroMechanicalModel/       # base class
└── sequentialElectroMechanical/  # the sequential, weakly coupled scheme
```

## What this does not own

- The active-tension models: [activeTensionModels](../activeTensionModels/README.md).
- The electrophysiology: [electroModels](../electroModels/README.md).
- The solid solver and its constitutive law (`electroMechanicalLaw`): solids4foam.

## Shared reaction in monodomain and bidomain

With `activeTensionSignal electro;` (the default), a compatible pair
advances together during the myocardial reaction. All twelve configured
ionic families supply trial voltage to `NashPanfilov`. Families that expose
cytosolic calcium can also drive `LandNiederer` or `LandNiedererTWorld`.
Choose two scalar models or two batched models. The log identifies the
mounted models. The assembled batched reaction runs on the CPU.
A physical pair that cannot assemble fails during setup, including when
feedback is off. Template-driven tension, local eikonal cells and
manufactured verification remain explicit alternatives.

With `ionicModels`, each member advances with the tension states belonging
to its own cells. All members must support the selected drive, feedback and
execution mode. A single tension model retains its mesh-order state and
restart files. Pre-pacing paces one single cell per member and main
tissue, and seeds each member's cells and their tension states.

Set `troponinFeedback yes;` in `constant/activeTensionProperties`
for same-stage troponin binding feedback from the Land models to an
ionic model that takes it: `LandNiedererTWorld` to `TWorld`,
`LandNiederer` (scalar or batched) to `TNNP`, and `LandNiederer` with
`calciumRegions 2` to `Gaur`, one rate per calcium region (see
[Gaur](../ionicModels/Gaur/README.md#troponin-feedback)). The default is off. In
`TNNP` the rate replaces the troponin share `Tn_c_max` of the rapid
buffer `Buf_c` (Radišić et al., MOX Report 16/2025, eq. 25); `Buf_c`
keeps its published value, so the calcium transient is not recalibrated.
An incompatible feedback request fails at setup. `batchSize` sets the
CPU traversal width. Each model retains its integration settings.

Stretch comes from the previous converged deformation. The reaction
uses its backward difference and updates stretch history after acceptance.
`LandNiedererTWorld` limits the stretch rate to ±20 per second. The coupling then applies `TaScale`
once. The solid solve remains sequential.

For a fresh monodomain or bidomain run, `prePacingProperties` on the
electrical region selects which tissues to pace. Each enabled region
paces one ionic cell with its tension model at unit stretch. Supported
pairs use the same assembled reaction and feedback setting as the slab.
The convergence test includes both state vectors. The final beat supplies
the tissue voltage, ionic states and tension states together. Unpaced
cells retain their configured initial states. A restart restores saved
states and skips pre-pacing. An assembled reaction rejects a checkpoint
that contains only one of the two model states.

The pre-pacing test compares each state at the same phase of consecutive
beats. For previous value `a` and current value `b`, the criterion is
`abs(b - a) <= absoluteTolerance + tolerance * max(abs(a), abs(b))`.
It must hold for every state on two consecutive checks beginning at
`minBeats`. Coupled pre-pacing defaults to `tolerance 1e-3` (0.1%).
Ionic-only pre-pacing retains `tolerance 1e-4`. Both default to
`absoluteTolerance 1e-10`. An explicit regional or global tolerance
overrides the default.
The absolute allowance uses the native units of each state. Both entries
can be set per region in `prePacingProperties`. They govern beat convergence
independently of the integration error tolerances.

## Local cells driven by eikonal activation

In `constant/electroMechanicalProperties`, select the signal path and coupling options.

```foam
activeTensionSignal localCells;
localCells
{
    batchSize 1;
}
```

`troponinFeedback yes;` goes in `constant/activeTensionProperties`, as for
every other signal path.

In `constant/electro/ionicProperties`, configure the local ionic model and pulse.

```foam
ionicModel TWorld;
tissue endocardialCells;
sex neutral;
singleCellStimulus
{
    stim_start 0; stim_duration 1; stim_amplitude 60;
    stim_period_S1 1000; nstim1 1; stim_period_S2 0; nstim2 0;
}
ODESolver { solver RKF45; absTol 1e-8; relTol 1e-6; }
```

In `constant/activeTensionProperties`, configure the tension model.

```foam
activeTensionModel LandNiedererTWorld;
ODESolver { solver RKF45; absTol 1e-8; relTol 1e-6; }
```

[The local population](sequentialElectroMechanical/localCellPopulation.C)
uses one homogeneous parameter set and a single pulse per
activated point. Negative activation times leave a point unstimulated.
The assembler advances the ionic and tension states together at every
stage, using stretch from the previous converged solid step and its
backward difference capped at ±20 per second. It publishes `localCai`
in mM and passes tension in kPa through the existing `TaScale` conversion.

The T-World block keeps 87 ionic states. With feedback enabled, the six
external Land states supply the troponin binding rate in the native low-affinity
buffer term. With feedback disabled, an additional native occupancy at
unit stretch supplies that rate. Set the Land initial states explicitly
when comparing matched beats.

For CPU batches select `TWorldcompactBatched` and
`LandNiedererTWorldBatched` and set `batchSize` (for example 8). Adaptive solves
advance each point independently. Fixed steps operate on contiguous
ranges of model-owned state arrays. Stimulus edges split only the
affected point. The local path excludes pre-pacing,
verification models and CUDA. The ordinary `electro` and `templates` paths
remain available.

### Local cell integration

The eikonal driver mounts both models. With `troponinFeedback no;` (the
default), Land receives calcium at every trial stage. With
`troponinFeedback yes;`, Land also supplies the troponin binding rate at that
same stage. Each block uses its own tolerances with one shared adaptive
method and acceptance decision per cell.

For fixed batched updates, set `ODESolver { solver RL1; substeps 4; }`
in the ionic dictionary and `ODESolver { solver euler; }` in the tension
dictionary. The two models share the count and any two explicit counts must agree.
See [integration settings](../cellOdeModels/README.md#shared-stages).

The core assembly also accepts an ionic component alone or a tension
component with an external signal provider. Land requires calcium and
Nash–Panfilov requires voltage. Each model declares these inputs.

### Restarting local cells

Set `restart yes;` in the solid model coefficients before starting the
slab. Use `writePrecision 17;` for double precision ASCII fields. Resume
with `startFrom latestTime;` and run `cardiacFoam` directly. Keep the
original `0/solid/f0`, the solid restart fields and `electro/activationTime`.

At each write the electro region also stores a binary `localCellState_v1_*`
field. Each mesh cell contributes its accepted ionic and contraction states
in assembly order followed by the last stretch used by Land. Model names
and the feedback setting identify the file. Changing the batch width is supported.
Keep the same mesh ordering, decomposition, model parameters and pacing
protocol. The file does not record parameter changes or mesh permutations.
A missing checkpoint at a nonzero start time is an error.
