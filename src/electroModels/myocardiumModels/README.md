# myocardiumModels

The solvers for the heart tissue, plus the single-cell solver.

## What's available

- `monodomainSolver`: reaction–diffusion for `Vm`. Selected with
  `myocardiumModel monodomain` in `myocardiumProperties`.
- `bidomainSolver`: the coupled system for `Vm` and the extracellular potential
  `phiE`. Selected with `myocardiumModel bidomain`.
- `singleCellSolver`: one cell and no tissue, running an ionic model on its own.
  It can also compute active tension. Selected with `electroModel singleCell` in
  `electroProperties`, which also holds its pacing protocol and write controls.

The eikonal tissue model (`myocardiumModel eikonal`) has no solver here:
`eikonalMyocardiumDomain`, in [electroDomains](../electroDomains/README.md),
solves it itself.

## Folders

```text
src/electroModels/myocardiumModels/
├── monodomainSolver/
├── bidomainSolver/
└── singleCellSolver/
```
