# Cellular ODE implementation plan

The first target is a single definition of each model's equations and one
integration interface across isolated cells, tissue and active tension.
Every selected component in a cell participates in the same solve.
A single selected component forms a system on its own.

See [follow-up work](cellular-ode-future.md) for the remaining verification,
performance measurements and proposed extensions.

## Current implementation

[Core assembly](../src/electroModels/core/cellModelAssembly.C) mounts
supported pairs in the single-cell solver and the common myocardial
reaction step for monodomain and bidomain. The existing eikonal local
driver also uses the assembly. Each caller retains its integration
groups. The two fixed-step storage paths use the same substep loop.
Each adaptive point has its own error test.

An electro-driven pair must assemble. Single-cell, tissue and joint pacing
reject unsupported pairs at construction. Prescribed templates, local
eikonal cells and manufactured verification select their own execution
paths explicitly.

A composite exposes its native member populations and their mesh indices
through `visitPopulations`. Each member mounts against a mapped view of
the same tension population. Model state widths, trial stages and solver
settings belong to the member pair. Voltage, ramp, stretch, accepted
current and tension remain in mesh order. The existing restriction on
composite pre-pacing still applies.

The myocardial domain supplies voltage and the optional SBDF2 ramp.
The ionic component converts the external voltage to native units and
publishes current after acceptance. The diffusion step can refresh
current without advancing either model. The coupling supplies converged
stretch before the reaction and scales accepted tension once before
the solid solve. Single-cell pacing uses the native pulse train.

The local population writes accepted states and previous stretch in mesh
order. Restart reconstructs calcium and tension from those states and
reuses the saved activation field. The short slab regression changes CPU
batch width at restart. Named state access and local eikonal pre-pacing remain open.
The local driver still supports only one pulse per cell.

Standalone populations advance through `ionicModel::advanceReaction`.
This entry point validates the time interval and field sizes and consumes
a prescribed voltage ramp once. Each composite member receives its own
gathered inputs. The twelve configured scalar models mount one full-state block
in `cellIntegrationGroup`. The group borrows each model's accepted rows and
uses its adaptive step estimates. This also covers scalar members of composite
models, templates and pre-pacing that use the same dispatch. Standalone
T-World keeps all 93 states for output and restart compatibility. Coupled
T-World integrates only the active slots in that allocation.

Standalone ionic and tension CPU batches use the same `cellIntegrationPlan` substep loop and
`cellComponentIntegrator` Euler and Rush–Larsen updates as assembled cells.
The host kernel gathers one cell per worker and evaluates all gate parameters
before updating its state. It preserves native time, voltage extrapolation,
per-substep stabilization and final current evaluation.

The [local cell assembly](../src/electroMechanicalModels/README.md#local-cell-integration)
mounts ionic alone, tension with a provider for its declared inputs, or
both together. Land consumes calcium and Nash–Panfilov consumes voltage.
The eikonal driver selects both. One solver advances the selected equations.
Feedback determines whether Land supplies the binding rate to T-World.
Each model supplies its integration settings. Adaptive blocks use separate
tolerances with a common method and error decision. Fixed batched blocks
select Euler or gate-specific Rush–Larsen with a shared substep count.
Independent native batched models retain separate `substeps` in their respective `ODESolver` blocks.

The two-point voltage test checks both backends for all twelve families.
They share a single voltage and time definition per family. The test
covers held and ramped voltage, current-only
evaluation and integrated voltage traces. Aliev–Panfilov retains the existing
clock scaling. A prescribed rate produces a voltage change of
`rate * dt / 12.9` in the scalar model. The batched ramp uses `rate * dt`. Review the intended physical conversion
separately before changing scalar or batched reference results.

## Boundaries

| Owner | Contract |
|---|---|
| `cellOdeModels` | Low-level component interface, typed exchanges, assembly and numerical adapters. Depends on OpenFOAM ODE and core types. |
| `ionicModels`, `activeTensionModels` | Equations, constants, initial conditions, state names, units and model-specific interpretation of inputs. Neither family includes the other. |
| `electroModels/core` | Compose injected components from existing selection tables. Resolve required signals and validate execution compatibility. |
| Physical caller | Supply time interval, external fields and discontinuities. Own the spatial problem and its restart sequence. |

The local assembly borrows one accepted state per point from the mounted
models. A `cellStateView` carries the native row or array, extents, strides
and active state indices. The adaptive solver gathers a temporary vector
and scatters its accepted result. Fixed CPU batches evaluate rates in
native state-major storage and update the selected slots directly. Writers
and restart see the same accepted values. Verify device synchronisation
in Phase 3.
A rejected stage cannot change accepted states, mechanical history or outputs.

## Numerical contract

* Resolve state layout, signal providers, units and evaluation order at setup.
  Reject missing or duplicate providers, cyclic rate dependencies and
  incompatible pairings. Publish trial state signals first, then evaluate
  rates in dependency order. A pool identifier must distinguish compartments.
* For T-World and Land, calcium in mM drives Land at each stage. Land returns
  fractional occupancy per ms. T-World applies its own capacity once to the
  bound and free balances with opposite signs. The joint state has 93 entries
  with feedback and 94 with a separate native occupancy in the one-way control.
* Use the same execution mode and trial stages for all mounted components.
  In the one-way case, Land still sees trial calcium at every stage.
  Standalone native solvers retain their existing settings during migration.
* Adaptive error control and discontinuity handling are local to each cell.
  Fixed-step batching can vectorise across cells. Batch width must never
  change which neighbouring stimulus edges a cell encounters.
* Distinguish integrated voltage, prescribed voltage and prescribed voltage
  rate. Preserve the SBDF2 ramp and current re-evaluation without advancing
  state. The domain owns the tissue stimulus. Single-cell and local eikonal
  pacing supply the local stimulus exactly once. Make the V/s and mV/ms
  conversions explicit at the boundary.
* Treat stretch as an external input from the converged solid. Verify the
  Land stretch-rate limit on either side of ±20 per second before changing
  the legacy scalar and batched behaviours.

## Implementation phases

Phases 1 and 2 cover the local assembly. Phase 3 is deferred until
a CUDA machine is available for development and testing.

1. **Implemented.** Borrow model-owned scalar rows and batched arrays.
2. **Implemented.** Use native T-World and Land CPU storage for fixed steps,
   including partial ranges and cell-specific stimulus edges.
3. **Deferred CUDA work.** Connect device signals and kernel scheduling.
   Build on a CUDA machine and verify GPU execution, single-cell and slab
   parity, feedback and restart against the CPU reference.
4. **CPU callers migrated.** Single-cell, monodomain and bidomain use the shared
   reaction for supported pairs. All twelve configured families expose
   voltage and ten expose calcium. The generic CPU adapters use native
   per-cell rate evaluations and batched gate coefficients. Only T-World
   consumes the occupancy rate from LandNiedererTWorld.
   Parameter lookup uses the physical cell index. Regional pre-pacing uses
   the same reaction for supported pairs at unit stretch. Purkinje,
   composite members, templates, ionic pacing and the heterogeneity probe
   use the standalone population entry point. Manufactured solutions and
   CUDA retain their specialized execution hooks.
5. Validate CPU results and performance. Preserve existing CUDA paths and
   any shared code they depend on until GPU parity is verified.

## Numerical acceptance checks

1. **Shared scalar integration.** Build `cellOdeModels` before both families.
   Delegate their scalar solves to the same adapter while keeping separate
   instances, original time units, solver dictionaries and step estimates.
   Require a clean build, dependency check and byte-identical single-cell
   output in the same build environment. Set write precision 17 and also
   compare the binary native trace because text writers can round values.
2. **Composition.** Separate the plain equation evaluator from the OpenFOAM
   adapter. Inject models, resolve capabilities and links once and validate
   state and rate dependencies. Verify isolated models, reversed order,
   discarded trials, incompatible selections and neighbour independence.
3. **Feedback.** Exercise the full T-World and six-state Land system under
   prescribed shortening and eikonal slab activation. Check free plus bound
   exchange to 1e-13 in the derivative test. Compare scalar and CPU batches
   over 250 ms with the existing slab checker. Maximum absolute differences
   are 5e-9 mM calcium, 0.1 Pa tension, 1e-6 deformation gradient and 1e-4
   percentage points shortening. Reference peak shortening is 8.508495%
   off and 9.329702% on, within 0.005 percentage points. Require split-run
   restart parity before enabling restart.
4. **Specialised integration.** Compare the assembled Euler and Rush–Larsen
   updates at successive step refinements
   against the adaptive reference with matched inputs. Test heterogeneous
   populations, permutations, partial batches and parallel decompositions.
5. **Migrate existing physical callers and retire legacy integration paths.**
   Verify scalar and specialised batched dispatch through single-cell,
   myocardium, Purkinje, composite populations, pacing, templates and the
   heterogeneity probe. Preserve verification hooks, outputs and restart formats. Check
   reaction steps occur once and that current-only evaluations leave state
   unchanged. Run the full regression suite before retiring legacy paths.

Growth-specific models and multirate feedback are deferred. Keep the
[slab and single-cell checks](../tutorials/electromechanicsProtocols/springSupportedSlab/README.md#optional-local-cell-parity-checks)
as the numerical reference throughout the migration.
