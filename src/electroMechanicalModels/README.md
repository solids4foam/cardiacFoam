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

The active tension reads `Vm` or `Cai` from the electrophysiology's ionic model. With `activeTensionSignal templates;` it reads them instead from single-cell templates, one per `ionicHeterogeneity` region (that of `ionicProperties`, or of `myocardiumProperties` for an eikonal heart), evaluated at `t - activationTime` in each cell. This drives the mechanics from an eikonal activation: the activation is solved once in the first step and the controlDict `deltaT` drives the run. `activeTensionTemplates` takes the same entries as `eikonalECG`'s `personalizedTemplates` ([eikonalECG README](../electroModels/ecgModels/eikonalECG/README.md)):

```cpp
// constant/electroMechanicalProperties
electroMechanicalModel  sequentialElectroMechanical;

electroRegion        electro;
solidRegion          solid;
activeTensionSignal  templates;   // electro (default) | templates
activeTensionTemplates
{
    ionicModelConfig { ionicModel TNNP; tissue epicardialCells; solver RKF45; singleCellStimulus { ... } }
    nBeats     1;
    duration   0.5;
    dt         1e-5;
}
```

The two regions must have the same mesh with the same cell order, because `Ta` and the fibre stretch are passed by cell index. The run stops at start-up if the cell centres differ. Copy one mesh to both regions, renumber it before copying (`renumberMesh` on one region alone changes its cell order), and decompose both regions in the same way.

The solid needs the fibre fields `f0` and `f0f`. [setFibreField](../../applications/utilities/setFibreField/README.md) writes both; if `f0` comes from elsewhere, [interpolateFibreField](../../applications/utilities/interpolateFibreField/README.md) derives `f0f` from it. `f0` is read from the start time of the run or, if it is not there, from `0`.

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
