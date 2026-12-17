# Cell ODE models

This library sits below both model families. It links only to OpenFOAM ODE
and core types. [The implementation plan](../../docs/cellular-ode-plan.md)
describes the migration and numerical checks.

## Independent solves

[`cellIntegrator`](cellIntegrators/cellIntegrator.H) delegates solver selection
to the existing OpenFOAM table. Every independent system gets a separate
instance, dictionary and step estimate. The twelve configured scalar ionic models mount a single
block with their native state layout, time units and restart paths.
Standalone scalar tension models use their own solver settings.

Adaptive solvers choose internal steps from the error tolerances and
step estimate. The caller supplies the integration interval and splits it
at known discontinuities such as stimulus edges.

Native fixed-step batched models retain `batchedSubsteps` in each model's
dictionary. The default is one. For example, with a 0.1 ms outer step,
`batchedSubsteps 4;` in the ionic model and `batchedSubsteps 2;` in active
tension give steps of 0.025 ms and 0.05 ms respectively. The ionic model
accepts `batchedIntegrator euler;` or `batchedIntegrator rushLarsen;`.
The native batched tension update uses Euler. The shared-stage rules below apply when these blocks are assembled.

## Shared stages

Each component supplies its own dictionary. The integration plan reads
the `ODESolver` subdictionary when present and otherwise reads flat entries.
For adaptive solves, the first specified solver supplies the shared step
controller. All specified methods must agree. Each block supplies its own
absolute and relative tolerances for its state slice. Rejection retries the
whole cell from the same accepted state.

In a batched assembly, any explicit `batchedIntegrator` or `batchedSubsteps`
selects fixed steps for the whole cell. This is also the default when no
adaptive solver is specified. Each component defaults to Euler. A component
with gate coefficients can select Rush–Larsen for its gates. All rates and
coefficients are evaluated before any block updates. A single positive
substep count applies to all components (default one). Conflicting counts
are rejected.

[`cellOdeSystem`](cellOdeSystem/cellOdeSystem.H) evaluates the equations for
one point. [The core](../electroModels/core/cellModelAssembly.C) injects the
selected components through their optional `cellOde()` interfaces. It rejects
mixed scalar and batched families. The caller must keep both models alive.

The constructor assigns offsets in selection order. Each model declares
state signals, rate outputs and required inputs. A selected link enables
an optional input such as the troponin occupancy rate. Missing and duplicate
providers, unused links and cyclic rate dependencies fail at construction.

At each derivative call, all models publish signals from their own slice
of the **trial** state. The precomputed evaluation order then supplies rate
inputs before their consumers run. For example, calcium is already known
when Land computes its rate, so T-World can consume that rate in the same
stage. Only the ionic component converts fractional occupancy per ms to
a calcium flux in mM/ms. Trial evaluations must leave model history untouched.

## State ownership and CPU batches

The local assembly borrows each model’s storage through a
[`cellStateView`](cellOdeSystem/cellOdeModel.H). The model and the backing
arrays must outlive the group. Scalar models expose rows and batched models
expose state-major arrays. The index map selects only active equations.
For example, T-World keeps its native allocation. Its separate occupancy
slot participates only with feedback off. Land owns the six tension states.

[`cellIntegrationGroup`](cellOdeSystem/cellIntegrationGroup.H) gathers a
point into a temporary vector for adaptive solves and writes back the
accepted result. Each point has independent error control. Standalone
callers can also supply accepted rows directly. Independent reference
systems can allocate their own rows when no storage is supplied.

For fixed CPU batches the group publishes signals for the range, evaluates
each block in dependency order, then updates active states directly in the
native arrays. T-World uses its SoA kernel and gate support. Land gathers
six states per cell for its existing equations and writes rates into its
native array. Both use milliseconds. The local driver splits only cells
with a stimulus edge and advances uninterrupted ranges together.

The accepted output pass reads ionic calcium and re-evaluates Land for
tension. The ionic right-hand side is skipped. For model-backed groups,
`states(lane)` and `acceptedPoint(k)` return a borrowed gather buffer.
Copy the values before the next read, output evaluation or advance.
Restart uses the same active index map in mesh order, independent of batch
width. Only explicit solvers are supported for the assembled path.
