# conductionSystemModels

The Purkinje-network solvers, used by `conductionSystemDomain`.

## What's available

- `monodomain1DSolver`: the cable equation on the network graph, with an ionic model at each node.
- `eikonalSolver1D`: activation times only, from edge lengths and a conduction speed. As in
  `restitutionEikonalSolver1D`, an edge of conductance `g` conducts at `purkinjeCV*sqrt(g/referenceConductance)`
  and a zero-conductance edge blocks (`useEdgeConductance`, default on).
- `restitutionEikonalSolver1D`: activation times with conduction-velocity restitution. It can re-excite,
  tracks refractoriness, and flags conduction block and wavebreak. Recovery is a fixed-duration
  surrogate: a node accepts a new activation once its activation interval reaches
  `apdNominal + minimumDI90`. It stores no repolarization time, so the `DI` it reports is an
  activation interval minus a constant, not a measured DI90. The capture boundary (`minimumDI90`) and
  the CV table's domain are separately calibrated quantities.

## Equations and algorithms

`monodomain1DSolver` is the solver used when a network entry sets no
`conductionSystemSolver`. It solves the cable equation per edge,
implicit backward Euler, with the Hines tree-elimination algorithm (O(n),
tree topology required):

```text
Cm * dVm/dt + Iion = G * d²Vm/dx²  +  Istim        G = conductance/length
```

`eikonalSolver1D` runs Dijkstra's algorithm (a `std::priority_queue` min-heap)
over the graph, seeded simultaneously from every pre-activated node (root
stimuli and any tissue-observed PVJ activations), relaxing
`activationTime[neighbor] = min(current, activationTime[node] + edgeLength / c0)`
with `c0` in m/s.

## Folders

```text
src/electroModels/conductionSystemModels/
├── monodomain1DSolver/
├── eikonalSolver1D/
└── restitutionEikonalSolver1D/
```
