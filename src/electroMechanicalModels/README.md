# electroMechanicalModels

The electromechanics part of the core: it couples the electrophysiology to a solid, using solids4foam as the solid backend. Built only in full mode.

## What's available

- `sequentialElectroMechanical`: each timestep it advances the electrophysiology, computes the active tension `Ta` with the chosen active-tension model, and advances the solid, in one pass with no outer correctors. `electroMechanicalModel` is its base class; it follows solids4foam's `fluidSolidInterface` pattern, which is also the intended route to fluid–structure interaction.

Input is two dictionaries in the case's `constant/`: `electroMechanicalProperties` selects the model with `electroMechanicalModel` and holds the coupling directly after it (`electroRegion`, `solidRegion`, `electroSolidMapping`, `TaScale`, `activeTensionSignal`, `activeTensionTemplates`, `verificationModel`), and `activeTensionProperties` holds the active-tension model (`activeTensionModel`, its `constants`, `initialStates`, ODE settings and outputs). The electrophysiology reads its own dictionaries from `constant/<electroRegion>/`, starting with `electroProperties`.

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
| `electro` (default) | the ionic model of monodomain, bidomain or `eikonalIonic`, in the same cell system as the tension model | yes | with `troponinFeedback yes;` |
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
electroSolidMapping  directMap;   // directMap (default) | cellVolumeWeight
activeTensionSignal  templates;   // electro (default) | templates
activeTensionTemplates
{
    ionicModelConfig { ionicModel TNNP; tissue epicardialCells; ODESolver { solver RKF45; } singleCellStimulus { ... } }
    nBeats     1;
    duration   0.5;
    dt         1e-5;
}
```

## Passing values between the meshes

`electroSolidMapping` selects how `Ta` goes to the solid mesh and the fibre stretch comes back. The class follows solids4foam's `interfaceToInterfaceMapping`.

| `electroSolidMapping` | Meshes |
|---|---|
| `directMap` (default) | one mesh, copied to both regions; values are passed by cell index |
| `cellVolumeWeight` | two meshes of one heart, e.g. a fine electro mesh and a coarser solid mesh; each cell takes the average of the other mesh's cells over their common volume |

With `directMap` the two regions must have the same mesh with the same cell order. The run stops at start-up if the cell centres differ. Copy one mesh to both regions, renumber it before copying (`renumberMesh` on one region alone changes its cell order), and decompose both regions in the same way. The check compares the cell centres of the undeformed meshes within a tenth of the cell thickness; a solid that moves its mesh writes deformed points, so on a restart the points are read from the instance of the faces, and points written with different precisions pass.

With `cellVolumeWeight` (OpenFOAM's `meshToMesh`) the meshes, their cell order and their decomposition can differ. The weights are computed once, at start-up, from the undeformed meshes.

- A cell partly outside the other mesh takes the average over the part inside. A solid cell outside the electro mesh gets no active tension, and an electro cell outside the solid gets a stretch of 1. The log gives the number of each. The run stops if the meshes do not overlap at all.
- Both directions take the values as constant over a cell. In the [manufactured solution](../../tutorials/manufacturedSolutions/electromechanics/totalLagrangianEM/README.md), refined at a fixed ratio of the two meshes, the displacement keeps its second order, and the error of the tension on the solid falls with order 1.8 when the meshes nest (2:1) and 1.5 when they do not (3:2).
- The total tension is preserved where the meshes cover each other. At a curved wall, which two meshes follow differently, it is not: a solid cell partly inside the electro mesh takes the average of that part.

## Fibre field and restart

The solid needs the fibre field `f0`, e.g. from fiberFOAM. It is read from the start time of the run or, if it is not there, from `0`.

To be able to restart a run, set `restart yes;` in the solid model's `<solidModel>Coeffs` in `constant/solid/solidProperties` from the first run on, so that solids4foam writes the fields it restarts from. Then set `startFrom latestTime;` in `system/controlDict` and run again.

At write times the solid writes the registered fields of both regions, and the electro model then writes the rest of its output.

## Folders

```text
src/electroMechanicalModels/
├── electroMechanicalModel/       # base class
├── electroSolidMapping/          # passes values between the electro and solid meshes
└── sequentialElectroMechanical/  # the sequential, weakly coupled scheme
```

## What this does not own

- The active-tension models: [activeTensionModels](../activeTensionModels/README.md).
- The electrophysiology: [electroModels](../electroModels/README.md).
- The solid solver and its constitutive law (`electroMechanicalLaw`): solids4foam.

## Shared reaction in monodomain and bidomain

With `activeTensionSignal electro;` (the default), a compatible pair
advances together during the myocardial reaction. All configured
ionic families supply trial voltage to `NashPanfilov`. Families that expose
cytosolic calcium can also drive `LandNiederer`, `LandNiedererTWorld` or
`RDQ20MF`, or their batched forms (`RDQ20MFBatched` with
`TTP06compactBatched`, for example).
Choose two scalar models or two batched models. The log identifies the
mounted models. The assembled batched reaction runs on the CPU.
A physical pair that cannot assemble fails during setup, including when
feedback is off. Template-driven tension and manufactured verification
remain explicit alternatives.

With `ionicModels`, each member advances with the tension states belonging
to its own cells. All members must support the selected drive, feedback and
execution mode. A single tension model retains its mesh-order state and
restart files. Pre-pacing paces one single cell per member and main
tissue, and seeds each member's cells and their tension states.

Set `troponinFeedback yes;` in `constant/activeTensionProperties`
for same-stage binding feedback from a tension model (`LandNiederer`,
`LandNiedererTWorld`, `RDQ20MF`, scalar or batched) to an ionic model that
reads it (`TWorld`, `TNNP`, `TTP06`, `Gaur`, scalar or batched). The default
is off.
An incompatible feedback request fails at setup. `batchSize` sets the
CPU traversal width. Each model retains its integration settings.

Stretch comes from the previous converged deformation. The reaction
uses its backward difference and updates stretch history after acceptance.
The Land models and `RDQ20MF` limit the stretch rate to `maxLambdaRate`
(±20 per second by default). `RDQ20MF` and `RDQ20MFBatched` stop the run
at a stretch above 1.28. The coupling then applies `TaScale`
once. The solid solve remains sequential.

For a fresh monodomain, bidomain or `eikonalIonic` run,
`prePacingProperties` on the electrical region selects which tissues to
pace. Each enabled region
paces one ionic cell with its tension model at unit stretch. That cell is
the region's tissue cell: the model, constants and `ODESolver` of its
`ionicModels` block and of `activeTensionProperties`, at the case time step.
The single cell runs on the host (`batchedBackend host`): one cell does not
fill a device. It is paced with the `singleCellStimulus` of
`prePacingProperties`, else the one in `ionicProperties`. A region left
unpaced (for example a self-beating node) takes `stim_amplitude 0`, with
`stim_period_S1` as its cycle length. Supported
pairs use the same assembled reaction and feedback setting as the slab.
The convergence test includes both state vectors. The final beat supplies
the ionic states and tension states together, and the tissue voltage
where the myocardium has a `Vm` field. Unpaced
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
independently of the integration error tolerances. Beats are compared every
`stim_period_S1` of the cell's stimulus; pre-pacing stops with an error
without convergence within `maxBeats`. Top-level entries of
`prePacingProperties` apply to every tissue region; `regions.<name>`
overrides them for one region, where `<name>` is an `ionicHeterogeneity`
region name, or `tissue` when there is no heterogeneity.

## Ionic cells of an eikonal heart

`myocardiumModel eikonal` solves activation times only.
`myocardiumModel eikonalIonic` solves the same activation and also owns one
ionic cell per myocardium cell, read from `constant/electro/ionicProperties`
exactly as for monodomain: one `ionicModel` or several `ionicModels` blocks, each with
its `ionicHeterogeneity`. With `activeTensionSignal electro;` these cells
and the tension model advance as one cell system, as in the monodomain
reaction, except that no tissue equation supplies the voltage: each cell
integrates its own voltage, and the eikonal supplies only when it is
excited.

```foam
// constant/electro/myocardiumProperties
myocardiumModel  eikonalIonic;
...             // the entries of myocardiumModel eikonal

// constant/electro/ionicProperties
ionicModel  TWorld;
tissue      endocardialCells;
singleCellStimulus
{
    stim_start 0; stim_duration 1; stim_amplitude 60;
    stim_period_S1 1000; nstim1 1; stim_period_S2 0; nstim2 0;
}
ODESolver { solver RKF45; absTol 1e-8; relTol 1e-6; }
```

An ionic model fires the first pulse of its `singleCellStimulus` (amplitude
and duration) at its cell's activation time; the start time,
the period and the other pulses are not used, and a model without such a
pulse stops at set-up. A step in which a cell's pulse starts or ends is
split at those instants for that cell alone. A cell with a negative
activation time is never excited. Every cell is integrated from t = 0 at
every step, so the stretch reaches it before its activation.

The activation is solved once, in the first step, and the controlDict
`deltaT` drives the run. A restart reads the written `activationTime`.
The ionic and tension states restart from their usual files (`<Model>State`
and the tension model's own); pre-pacing works as for monodomain and seeds
the states only, since the eikonal heart has no `Vm` field. The cells' output
variables (`outputVariables { export (...); }` in `ionicProperties`) are
written with the other electro fields. The adaptive step of each cell is not
stored, so a restarted run matches a continuous one within the integration
tolerance.

`eikonalIonic` needs an electromechanics run with `activeTensionSignal
electro`; any other run with it stops when the case is read.
The [eikonalIonicSlab](../../tutorials/electromechanicsProtocols/eikonalIonicSlab/README.md)
tutorial runs it in the Niederer slab with two cell types.
