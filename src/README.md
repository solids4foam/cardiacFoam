# src: the cardiacFoam libraries

cardiacFoam combines two parts: the cardiac electrophysiology libraries in `src/`, which do not have a separate name yet, and [solids4foam](https://github.com/solids4foam/solids4foam), the solid-mechanics toolbox, included as the `modules/solids4foam` submodule. Electrophysiology runs on the `src/` libraries alone. Electromechanics is electrophysiology plus solids4foam, and the same route is meant to support fluid–structure interaction in future.

The libraries in `src/` each stand on their own: each builds and makes sense without the others, and depends only on libraries built before it. They meet in one place, the core, and exchange a few named variables.

## The core

The core covers both electrophysiology on its own and electromechanics.

- **Electrophysiology** lives in [`electroModels/core`](electroModels/core/README.md). It builds the domains a case asks for (myocardium, Purkinje network, ECG, bath), holds them in `electrophysicsSystem`, and advances them each timestep with `staggeredElectrophysicsAdvanceScheme`. Each domain that needs cell models (myocardium, Purkinje) owns one from `ionicModels`. The domains exchange data through small interfaces instead of reaching into each other's code.
- **Electromechanics** is the electrophysiology plus solids4foam. [`electroMechanicalModels`](electroMechanicalModels/README.md) owns the active-tension model and advances the electrophysiology, then the solids4foam solid. By default the tension model is integrated with the myocardium's ionic model in the reaction step, as one cell system; it can instead read `Vm` or `Cai` from single-cell templates, or run local cells driven by an eikonal activation. The reaction step and the pre-pacing that integrate the two belong to the electrophysiology, so `electroModels` links `activeTensionModels`.

The solver, `applications/solvers/cardiacFoam`, only asks the core to advance once per timestep.

```mermaid
%%{init: {"flowchart": {"curve": "linear"}}}%%
flowchart TB
    subgraph CF["cardiacFoam: electrophysiology libraries (src/) + solids4foam"]
        direction TB
        CORE["core<br/><i>electrophysiology and electromechanics</i>"]
        DOM["domains<br/><i>myocardium, Purkinje, ECG, bath</i>"]
        VER["verificationModels<br/><i>built-in verification</i>"]
        AT["activeTensionModels<br/><i>mechanical response</i>"]
        ION["ionicModels<br/><i>electrical response</i>"]
        NUM["numericsModels<br/><i>sealed-wall and interface treatments</i>"]
        ODE["cellOdeModels<br/><i>local equations and integration</i>"]
        CM["couplingModels<br/><i>Vm, Cai between ionic and tension</i>"]
        S4F["solids4foam<br/><i>solid mechanics</i>"]
        GW["genericWriter<br/><i>all outputs</i>"]
    end
    CORE --> DOM
    CORE --> VER
    CORE --> AT
    ION --> ODE
    AT --> ODE
    DOM --> ION
    DOM --> AT
    DOM --> NUM
    VER ~~~ CM
    AT -.->|"Ta"| S4F
    CM ~~~ GW
    classDef default fill:none,stroke:#8b949e,stroke-width:1px
    style CF fill:none,stroke:#8b949e
```

Electrophysiology uses only the libraries in `src/`. Electromechanics adds solids4foam, and the only variable that crosses to it is the active tension `Ta`. Solid arrows show what calls what; the dotted arrow is that one variable. The domains run the ionic models, together with the active-tension model when the core mounts both as one cell system in `cellOdeModels`; `verificationModels` is built after `electroModels` and reached through its run-time selection tables; `couplingModels` passes `Vm` and `Cai` to a tension model that reads them from elsewhere. The model libraries use `genericWriter` for outputs.

## Standalone modules, connected through seams

No library depends on one built after it, and no two libraries depend on each other. Where two parts need to exchange data, they do it through a small interface instead of reaching into each other's code:

- **`Vm` and `Cai`**, from the cell model to the active-tension model, through `ElectromechanicalSignalProvider` in `couplingModels`. `activeTensionModels` never includes or links `ionicModels`.
- **Local cell equations**, through the `cellOdeModel` interface of [cellOdeModels](cellOdeModels/README.md). An ionic and a tension model each contribute their equations and the voltage, calcium, troponin binding rate or tension they publish; the core assembles them into one system per cell. The caller supplies the points and the time interval.
- **`Vm` and `activationTime`**, between the Purkinje network and the myocardium, through the coupling endpoints that the PVJ couplers use.
- **`phiE`**, between the bath and a bidomain myocardium, through the myocardium's `reactionDiffusionDomain` interface.
- **`Ta`**, from the active-tension model to the solid, as a named field that the solid's constitutive law looks up.

## The modules

| Library | What it is |
|---|---|
| [`electroModels`](electroModels/README.md) | The electrophysiology part of the core, and its domains (myocardium, Purkinje, ECG, bath) with their solvers and couplers. |
| [`electroMechanicalModels`](electroMechanicalModels/README.md) | The electromechanics part of the core: it couples the electrophysiology to a solid through the solids4foam backend. Built only in full mode. |
| [`numericsModels`](numericsModels/README.md) | The discretisation pieces the tissue solvers share: sealed-wall and heart-bath interface treatments. It depends only on OpenFOAM's finite-volume library; the domains call it. |
| [`verificationModels`](verificationModels/README.md) | Built-in verification. Verifiers are chosen by `type` in the case, from the same runtime-selection tables as every other model, so a manufactured-solution check runs in the normal solver, with no special build and no hardcoded paths. |
| [`cellOdeModels`](cellOdeModels/README.md) | The local cell equations and their integration (adaptive, Euler, Rush–Larsen), shared by the ionic and the active-tension models. |
| [`ionicModels`](ionicModels/README.md) | Cell-level models of the electrical response: 13 published ionic models, each in a scalar form and all but `TTP06` in a GPU-ready batched form. The myocardium and Purkinje domains each run one. |
| [`couplingModels`](couplingModels/README.md) | Header-only contracts for signal providers and execution compatibility. |
| [`activeTensionModels`](activeTensionModels/README.md) | Cell-level models of the mechanical response: the same kind of model as the ionic ones, driven by their `Vm` or `Cai`. The electromechanics part of the core selects one and passes the active tension `Ta` to solids4foam; the myocardium domain integrates it with its ionic model. |
| [`genericWriter`](genericWriter/README.md) | All the output logic: traces, ECG and Purkinje series, and anything else a case asks to write, plus reading stimuli. |

What lives inside each library, and how to use it, is on that library's own page.

## Building

Every library builds in both full and lightweight mode, except `electroMechanicalModels`, which needs solids4foam. The ionic equation headers (`<Name>_<year>.H`) are generated by [`cellML2foam`](../applications/scripts/cellML2foam/README.md): change the generator, not the generated code. `modules/solids4foam` is an external submodule.
