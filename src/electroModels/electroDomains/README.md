# electroDomains

The domains the core builds. Each one owns the state of one physical region and hands the numerics to a solver.

## What's available

| Domain | What it holds |
|---|---|
| `myocardiumDomain` | the heart tissue: `Vm`, its ionic model and a tissue solver (monodomain or bidomain). `eikonalMyocardiumDomain` is its eikonal form; `eikonalIonicMyocardiumDomain` (`myocardiumModel eikonalIonic`) adds ionic cells excited at their activation time, for electromechanics. |
| `conductionSystemDomain` | the Purkinje network as a graph, with its ionic model and a Purkinje solver |
| `ecgDomain` | electrodes and an ECG model; it reads the tissue state and never changes it |
| `extracellularPotentialDomain` | the global extracellular potential `phiE` over heart and bath, shared with a bidomain myocardium (`torsoCoupling bath`). Its heart+torso operator, `passiveConductor` in [`torso/`](../torso), is also the conductor of the lead fields of `torsoECG`. |

The domains exchange data only through interfaces: coupling endpoints, used by the Purkinje–muscle junction couplers, and state providers, used by the ECG.

## Time stepping of `myocardiumDomain`

A step over `[t0, t0+dt]` is a reaction step, the ionic ODE, followed by the diffusion solve of `Vm`. In electromechanics with `activeTensionSignal electro`, the reaction step integrates the ionic and the active-tension model together as one cell system (`bindCellReaction`, [core](../core/README.md)). Without a bath `advance` does both. With a bath the advance scheme calls them separately (`solveReactionStep`, the `phiE`/`Vm` solves, `finalizeDiffusionStep`), and both paths share the same reaction and end-of-step code.

`timeCouplingScheme` sets how the ionic current enters the diffusion solve:

- `godunov`: the current after the ODE step, held fixed during the diffusion solve. First order in time.
- `sbdf2`: the implicit diffusion solve takes the extrapolated current `I* = I^n + r (I^n - I^{n-1})`, with `r = dt/dt_old`. After the solve the current is evaluated again at the new `Vm`, and the ODE step receives the rate of change of `Vm` from the previous step. It requires `solutionAlgorithm implicit` and an ionic model that supports both couplings; any other combination stops at input. With `ddt(Vm) backward` it is second order.

`sbdf2` needs two steps of history. The first step of a run uses no rate hint and the first two use no extrapolation. These histories are not written. A restarted run therefore rebuilds them exactly as a run from `t = 0` does, and the log records the restart.

Time levels of the manufactured sources:

- **The PDE source.** A verification model adds it at `t0 + dt` with either algorithm. The explicit update evaluates diffusion and `Iion` at `t0`, so its right-hand side mixes `t0` and `t0 + dt`. That is an O(Δt) term, within the first-order accuracy of the explicit update.
- **The heart-only bidomain φe.** It is solved from the `Vm` at the start of the sweep, with its source at `t0 + dt`. This applies to the explicit update and to an implicit step with a single sweep (`nOuterCorrectors 1`, `nNonOrthogonalCorrectors 0`). In both cases φe lags `Vm` by one step, an O(Δt) error that a second sweep removes.

In the implicit solve, PIMPLE `nOuterCorrectors` and `nNonOrthogonalCorrectors` repeat the same operation: they reassemble the `Vm` equation with updated explicit terms and solve it again. Neither evaluates the ionic current again, so only their product sets the number of solves. With a bath and `bathPredictorCorrector` on, `nOuterCorrectors` sets the number of `phiE`/`Vm` passes instead. With it off, the global `phiE` is solved once per step and the outer loop repeats only the `Vm` solve with that `phiE`. `bathPredictorCorrector` is read from `myocardiumProperties` (default `true`), only with `torsoCoupling bath`; the PIMPLE `residualControl` must then name `phiE`.

## Ground and surface currents of the bath

`constant/torsoProperties` sets the boundary data of the global `phiE` of `extracellularPotentialDomain`; a patch in neither list is insulated.

```cpp
torso
{
    ...
    groundPatches          { back 0; }
    surfaceCurrentPatches
    {
        chest  table ((0 0) (0.1 0) (0.100001 20) (0.105 20) (0.105001 -10) (0.11 -10) (0.110001 0));
        // side 0.5;
    }
}
```

- `groundPatches`: the fixed potential of each patch (V). Without a ground patch, `phiERefPoint` and `phiEReferenceValue` pin the potential.
- `surfaceCurrentPatches`: the normal current density into the conductor (A/m², negative out of it) of each patch, set as the gradient `J/(n.sigma.n)` of `phiE`. `J` is a `Function1` of time (s): a plain number is a constant; a `table` of `(time J)` pairs is linear between them and clamped outside; other types take the dictionary form, `<patch> { type square; ... }`. A `<patch>Coeffs` entry is rejected as an unknown patch.
- The bath evaluates `J` at the end `t0 + dt` of each step, the time level of the implicit `Vm`/`phiE` pair, before every `phiE` solve of the step. The current of a patch is `J` times its area, which the log prints at start-up.
- With `torsoCoupling leadField` each current must be a constant `Function1` (a plain number, `constant` or `zero`): the lead fields are built once, hold the surface currents only in the constant term of each channel, and the heart does not see them. Any other type is fatal there, even one whose values do not change.

Further `extracellularPotentialDomain` behaviour:

- A start-time `phiE` file whose patch types differ from the ground and surface-current patches is rejected.
- Without a ground patch (pure Neumann) a verification model's `phiE` source leaves a discrete imbalance of the equation, which the reference cell absorbs; the domain reports it at every solve and projects nothing.
- The heart `phiE` gets its patch types and wall-gradient states once, at construction, so its gradient stencils are built from final states.
- `phiE`, `sigmaTotal` and `VmGlobal` are written through the normal electro-model output path at OpenFOAM output times.

## Passive heart+torso conductor

`passiveConductor` assembles the extracellular and torso part on the base mesh
and the intracellular part on the heart sub-mesh, injected through the
heart-to-base cell and face maps. Torso faces between different conductivities
take their distance-weighted harmonic mean. Without ground patches the cell
containing `phiERefPoint` is pinned to `phiEReferenceValue`. With
`interfaceConductivityInterpolation conormalHarmonic`, the `phiE` solver entry
of `fvSolution` sets the number of jump-aware gradient passes,
`nInterfaceGradientCorrectors` (at least 1).

The heart side of the heart-torso faces carries `Ge` for the bath and `Gi + Ge`
for lead fields ([leadFieldECG](../ecgModels/leadFieldECG/README.md)).

`bathHeartPhiETrace` of `myocardiumProperties` sets the heart `phiE` at that
wall: `zeroGradient`, or `global`, the global `phiE` on the exposed heart faces,
which requires `sealedHeartBoundary true`. It is required with a torso and
rejected without one.

## Restart state of `myocardiumDomain`

The ionic restart state is the state of the myocardium mesh: the whole mesh,
or with a `cellZone` the `fvMeshSubset` of the zone, whose cells are the
zone's in ascending order. The state file has one row per cell of that mesh,
on each processor; `redistributeRestartState` moves it between the serial and
processor directories by those rows.

A reaction-diffusion step resets the source field and applies the external box
stimulus before any coupler deposits current into it.

## Heart sub-mesh, electrodes and pre-pacing

The faces a `cellZone` sub-mesh exposes join `exposedFacesPatch`, because
OpenFOAM's default `empty` patch is skipped by gradients and Laplacian
corrections. OpenFOAM before 2406 does not parse the sub-mesh `fvSchemes` and
`fvSolution`, so they are read explicitly.

The cell of an ECG electrode is the one `findCell` returns. A point found by
several processors takes the cell with the nearest centre, ties to the lowest
processor; a point outside the mesh is fatal.

`constant/prePacingProperties` enables single-cell pre-pacing of each main
tissue of each ionic population: its `tissue` entry, or each
`ionicHeterogeneity` region. Cells in blend transitions or scaled by
`gradientAxes` keep their own constants and start from their dominant region's
state. Every beat is paced (`nstim1` is `maxBeats`), states are compared at the
same phase of consecutive beats, and all states and `Vm` are seeded from the
same accepted beat.

The conduction network's ionic state is one file in the case root.

## Eikonal myocardium

`eikonalEquation` is the advection-diffusion form
`-div(M grad T) + div(u T) - T div(u) = 1 + S`, `u = c0 (M grad T)/G`, with `u`
lagged, or `-div(M grad T) + c0 G = 1 + S`, `G = sqrt(grad T & M grad T)`. A
bounded `div` scheme keeps the transport monotone. A negative `G^2` within
round-off is set to zero; beyond it, `M` is not positive definite and the run
stops.

`c0` is one value for the whole myocardium, or one block per cell type. A block
selects its cells by `cellZone`, or by `field` and `range`, as an `ionicModels`
block does, and every cell belongs to exactly one block:

```cpp
c0
{
    atria      { cellZone atria;      value 49; }
    ventricles { cellZone ventricles; value 62; }
}
```

A plane front travels at `c0 sqrt(M)`, so `c0` belongs to the ionic model and the
conductivity to the tissue; [ionicModels](../../ionicModels/README.md) lists `c0`
for each model. Next to the interface of two touching blocks the speed is
approximate within about a front thickness, `sqrt(M)/c0`. A verification model
needs a single value.

Seeds are the cells of the seed boxes (`stimulusLocationMin/Max` or the `List`
forms), at time zero, and every cell with `T >= 0`. `activationTime` takes its
boundary conditions from `0/activationTime`; manufactured-solution runs need
Dirichlet boundaries.

The nonlinear solver is `picard` (default) or `newton`, after
`eikonalNewtonPicardIterations` Picard sweeps (default 1). Its Jacobian is
applied matrix-free, with the Picard matrix as preconditioner. PETSc defaults are
line-search Newton with GMRES(200) and hypre BoomerAMG (block Jacobi with ILU
without hypre), then `system/petscOptions.eikonal` if present.

## Folders

```text
src/electroModels/electroDomains/
├── myocardiumDomain/
│   ├── eikonal/          # eikonal and eikonalIonic domains
│   └── electroporation/
├── conductionSystemDomain/
├── ecgDomain/
└── extracellularPotentialDomain/
```

In `myocardiumDomain/eikonal/`, `eikonalMyocardiumDomain` advances the
activation time with two pieces: `eikonalEquation` holds the metric and
assembles the discrete eikonal equation (diffusion or advection form), and
`eikonalSeeds` holds the seed boxes, the first-arrival release and the graph
pre-population. The domain solves it with Picard sweeps or, with PETSc, with
the Newton solve of `eikonalSnes`.

The solvers these domains use are in [myocardiumModels](../myocardiumModels/README.md), [conductionSystemModels](../conductionSystemModels/README.md) and [ecgModels](../ecgModels/README.md); the couplers are in [electroCouplers](../electroCouplers/README.md).
