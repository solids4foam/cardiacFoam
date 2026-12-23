# conductionSystemModels

The Purkinje-network solvers, used by `conductionSystemDomain`.

## What's available

- `monodomain1DSolver`: the cable equation on the network graph, with an ionic model at each node.
  The `ionic` block of the network entry takes the keys of `ionicProperties`: a batched model
  (`<Model>compactBatched`, `batchedBackend auto` or `cuda`) runs the network's cells on the GPU, as its
  own model beside the tissue's.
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

`eikonalSolver1D` seeds each node once, the root at the earliest
`rootStimulus` start time, and merges tissue observations at the terminals as
earliest arrivals.

`monodomain1DSolver` takes the control length `L_i` of node `i` as half the
length of its incident edges. The reaction step gives `Iion`, which enters the
membrane balance of the diffusion step; `Vm` is not advanced inside the ODE
solver.

`restitutionEikonalSolver1D` treats root stimuli, tissue observations and the
activation times already on the graph as candidate events; its cascade alone
writes `activationTime`, and a negative time means not yet activated. A node
accepts an activation at a beat interval of at least
`apdNominal + minimumDI90`, fires spontaneously beyond `escapeInterval`, and
takes its speed from the receiving node's `DI = beatInterval - apdNominal`.
`activationTime` is overwritten at each activation, so the time directories
hold the re-activation history. Pending events are written with them and read
on restart.

## Folders

```text
src/electroModels/conductionSystemModels/
├── monodomain1DSolver/
├── eikonalSolver1D/
└── restitutionEikonalSolver1D/
```
