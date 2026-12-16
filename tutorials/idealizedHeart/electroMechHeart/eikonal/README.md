# Idealized heart electromechanics: eikonal tissue

## What it does

Sequential electromechanics on the idealized biventricular heart with a
`myocardiumModel eikonal` tissue in the `electro` region: the activation time is
0 in the apical box of `../monodomain` and is solved once in the first step. The
`LandNiedererTWorld` active tension reads `Cai` from TNNP single-cell templates,
one per endo/M/epi region, at `t - activationTime`, and drives the same
neo-Hookean solid as `../monodomain`. 20 ms.

There is no cell model in the tissue, so there is no
`constant/electro/ionicProperties`. The mesh, the fibre field, the boundary
conditions and the solver settings are shared with `../monodomain` and
described in [`../README.md`](../README.md).

| File | Holds |
|---|---|
| `constant/electroMechanicalProperties` | `sequentialElectroMechanical`, the two regions, `activeTensionSignal templates` and the TNNP `activeTensionTemplates` |
| `constant/activeTensionProperties` | `LandNiedererTWorld` and its ODE settings |
| `constant/electro/electroProperties` | `electroModel` root: no torso, no conduction system, no ECG |
| `constant/electro/myocardiumProperties` | the eikonal tissue, its seed box and its `ionicHeterogeneity` region map |
| `constant/solid/` | the solid model, its law and its mesh motion |

## Regression

None. Marker `needs-solids4foam`: the smoke level (`Alltest`) skips it in
`lightweight` build mode.

## Execution

Needs cardiacFoam built with solids4foam.

```bash
./Allrun
./Allrun parallel
```
