# myocardiumModels

The solvers for the heart tissue, plus the single-cell solver.

## What's available

- `monodomainSolver`: reaction–diffusion for `Vm`. Selected with `myocardiumModel monodomain` in `myocardiumProperties`.
- `bidomainSolver`: the coupled system for `Vm` and the extracellular potential `phiE`. Selected with `myocardiumModel bidomain`.
- `singleCellSolver`: one cell and no tissue, running an ionic model on its own. With `activeTension yes` it integrates the ionic and the active-tension model together as one cell system. Selected with `electroModel singleCell` in `electroProperties`, which also holds its pacing protocol and write controls.

The eikonal tissue model (`myocardiumModel eikonal`) has no solver here: `eikonalMyocardiumDomain`, in [electroDomains](../electroDomains/README.md), solves it itself.

## Equations

Monodomain:

```text
Cm * ∂Vm/∂t + Iion = ∇·(σ∇Vm)/χ + Istim
```

Bidomain:

```text
Cm * ∂Vm/∂t + Iion = ∇·(σᵢ∇(Vm + φₑ))/χ + Istim
∇·(σᵢ∇Vm) + ∇·((σᵢ+σₑ)∇φₑ) = 0          (elliptic equation for φₑ)
```

With a bath (`torsoCoupling bath`) the `bidomainSolver` owns no `phiE`: it
reads the heart `phiE` that `extracellularPotentialDomain` owns and writes.

## Folders

```text
src/electroModels/myocardiumModels/
├── monodomainSolver/
├── bidomainSolver/
└── singleCellSolver/
```
