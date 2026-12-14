# Idealized heart electromechanics: monodomain tissue

## What it does

Sequential electromechanics on the idealized biventricular heart: a
`myocardiumModel monodomain` tissue with TNNP cells in the `electro` region, paced in an
apical box at 2 ms; the `LandNiedererTWorld` active tension reads `Cai` from
each cell's ionic model and drives a total-Lagrangian neo-Hookean solid in
the `solid` region. 20 ms.

The mesh, the fibre field, the boundary conditions and the solver settings
are shared with `../eikonal` and described in [`../README.md`](../README.md).

| File | Holds |
|---|---|
| `constant/electroMechanicalProperties` | `sequentialElectroMechanical`, the two regions |
| `constant/activeTensionProperties` | `LandNiedererTWorld` and its ODE settings |
| `constant/electro/electroProperties` | `electroModel` root: no torso, no conduction system, no ECG |
| `constant/electro/myocardiumProperties` | the monodomain tissue and the apical stimulus box |
| `constant/electro/ionicProperties` | TNNP, endo/M/epi regions, `Ca_i` exported |
| `constant/solid/` | the solid model, its law and its mesh motion |

## Regression

Tier: `full`, marker `needs-solids4foam`. `regression/regressionTest.sh` runs
`./Allrun parallel` to 0.01 s and compares
`regression/electroMechHeart.reference` (see `../README.md`).

## Execution

Needs cardiacFoam built with solids4foam.

```bash
./Allrun
./Allrun parallel
```
