# electroModels/core — Architecture

The `core/` directory is the orchestration layer for the multi-domain electrophysiology system.
It does not solve myocardium, Purkinje, or ECG physics directly. It does four things:

1. Selects the top-level electro model
2. Builds the assembled domain system
3. Selects the timestep orchestration scheme
4. Runs the domains and couplers in the correct order

Internally `core/` is organised into four subdirectories (`system/`,
`advanceSchemes/`, `electrophysiologyModel/`, `verificationModels/`) plus flat
headers: the interface contracts, the cell-model assembly (`cellModelAssembly`,
`cellReaction`) and the dictionary reader (`electroDictionaries`).
`verificationModels/` holds the abstract verifier base classes
(`electroVerificationModel`, `couplingVerificationModel`, `ecgVerificationModel`,
`eikonalVerificationModel`, `graphVerificationModel`) that the concrete
verifiers in `src/verificationModels` inherit from.

---

## Interface contracts

### `electroDomainInterface.H`

Abstract lifecycle contract that all electro domains implement. Stored as
`PtrList<electroDomainInterface>` in `electrophysicsSystem`.

| Method | Behaviour |
|---|---|
| `const Time& time() const` | Shared simulation clock |
| `void prepareTimeStep(t0, dt)` | Optional pre-advance setup (default no-op) |
| `void advance(t0, dt)` | Execute one timestep — pure virtual |
| `void write()` | Optional output and post-processing (default no-op) |
| `void end()` | Optional teardown (default no-op) |

Domain-agnostic: works with volumetric meshes, 1D graphs, or abstract solvers.

```

electroDomainInterface
├─ myocardiumDomainInterface  (myocardiumDomain/)
│  ├─ myocardiumDomain
│  └─ eikonalMyocardiumDomain
│     └─ eikonalIonicMyocardiumDomain
├─ conductionSystemDomain  (conductionSystemDomain/)
├─ ecgDomain  (ecgDomain/)
└─ electroStateDomain
   └─ extracellularPotentialDomain  (extracellularPotentialDomain/)

```

---

### `electroVolumeFieldDomain.H`

Specialised contract for 3D FVM-based domains. A 1D graph solver implements
`electroDomainInterface` but **not** this interface.

| Method | Purpose |
|---|---|
| `const fvMesh& mesh()` | Active finite-volume mesh |
| `volScalarField& VmRef()` | Mutable transmembrane potential |
| `const volScalarField& Vm()` | Immutable Vm |
| `const volScalarField& Iion()` | Ionic current (read-only) |
| `tmp<volScalarField> ionicCurrentForImplicitDiffusion()` | The ionic current of the implicit solve: `Iion`, or its sbdf2 extrapolation; the domain owns the time coupling and its history |
| `volScalarField& sourceField()` | Coupling source term (write) |
| `const volScalarField& implicitSourceCoeff()` | Cell-local implicit coefficient of the junction currents (zero without couplers), assembled as `fvm::Sp` |
| `const dimensionedScalar& chi()` | Surface-to-volume ratio [1/m] |
| `const dimensionedScalar& Cm()` | Membrane capacitance [F/m²] |

```

electroVolumeFieldDomain
└─ myocardiumDomain (concrete)

```

`myocardiumSolver` kernels (`monodomainSolver`, `bidomainSolver`) have no base
class; they operate on an `electroVolumeFieldDomain&` passed by the caller.

---

### `electroStateProvider.H`

Read-only, pointer-based state interface for one-way downstream coupling
(e.g., ECG reads Vm without calling back into the myocardium).

| Method | Returns |
|---|---|
| `VmPtr()` | `const volScalarField*` or `nullptr` |
| `activationTimePtr()` | `const volScalarField*` or `nullptr` |
| `phiEPtr()` | `const volScalarField*` or `nullptr` (monodomain → nullptr) |
| `conductivityPtr()` | `const volTensorField*` or `nullptr` |
| `chiPtr()` / `CmPtr()` / `c0Ptr()` | `const dimensionedScalar*` or `nullptr` (`c0Ptr()` also with `c0` blocks) |
| `intracellularConductivityPtr()` / `extracellularConductivityPtr()` | `const volTensorField*` or `nullptr` (non-null for a bidomain myocardium only) |
| `mesh()` / `baseMesh()` | Active mesh / base mesh |
| `subsetFaceMapPtr()` / `subsetCellMapPtr()` | Non-null only for submesh strategy |

Consumer pattern:

```cpp
const auto* VmPtr = stateProvider.VmPtr();
if (VmPtr) { compute_ecg_field(*VmPtr); }

```

Breaks cyclic dependencies: ECG reads state without a callback to myocardium.

---

### `electroStateDomain.H`

Combined contract for domains that both advance in time and expose read-only
state: `public electroDomainInterface, public electroStateProvider`. Used for
the bath/extracellular potential domain, held by `electrophysicsSystem` as
`autoPtr<electroStateDomain> potentialDomain_` and built by
`configureBathPotentialDomain(...)`.

```

electroStateDomain
├─ electroDomainInterface (implements)
├─ electroStateProvider (implements)
└─ extracellularPotentialDomain (concrete)

```

---

## Top-level selection

`electroModel::New(...)` reads `electroModel <name>` from
`constant/[region/]electroProperties` (`electroDictionaries::readElectroModel`)
and dispatches to a registered `electroModel` subtype.

The model uses the `dynamicFvMesh` of its region if one is already registered
in `Time`, and reads the mesh otherwise, as solids4foam's `solidModel` does.
A mesh that it did not create must outlive the model.

`electrophysiologyModel` is registered once, under `electrophysiology` — the
same top-level wrapper is used for all myocardium-centred spatial workflows.
`singleCellSolver` is registered under `singleCell` in the same table and
does not enter the myocardium-domain dispatch.

Inside `electrophysiologyModel`, `myocardiumDomainInterface::New(...)` selects
the myocardium domain from its run-time table by the `myocardiumModel` of
`myocardiumProperties`: `eikonal` builds `eikonalMyocardiumDomain`,
`eikonalIonic` `eikonalIonicMyocardiumDomain`, and `monodomain` and
`bidomain` a reaction-diffusion `myocardiumDomain` whose kernel,
`<myocardiumModel>Solver`, resolves through the `myocardiumSolver` table.
Each domain builds its own ionic populations and pre-pacing.

---

## Top-level model files

### `electroModel.H/C`

OpenFOAM `physicsModel` subclass. The public entry point to the entire
electrophysiology system.

- Inherits: `physicsModel`, `electroStateProvider`

- Owns the `electroDictionaries` of its region (`dictionaries()`): the root
  `electroProperties` and the files it declares, read before the mesh

- Owns the assembled `electrophysicsSystem`

- Exposes `evolve()` called by the main solver each timestep (the `physicsModel`
  interface takes no arguments; timing comes from the shared `Time` object)

- Collects per-phase performance timings

- `New(runTime, region, deferPrePacing)` runs the tissue pre-pacing after
  construction unless deferred; electromechanics defers it and calls
  `prePace(tension, options)` once the tension model exists, so the paced
  cell includes its tension states. A myocardium restored from a restart
  is not pre-paced.

- `bindCellReaction(tension, options, stretch, Ta)` mounts the shared
  reaction on the myocardium: from then on its reaction step advances the
  ionic and the tension model together. `eikonalIonicMyocardiumDomain`
  mounts its cells excited at the activation time.
- `solvedOnce()`: the eikonal myocardium solves its activation in its first
  advance. `evolve()` of a system with such a myocardium returns at once
  after the first, and an electromechanical model does not take its time
  step. `eikonalIonic` is not solved once: its activation is, but its
  cells advance at every step.
- `needsActiveTension()`: the myocardium cells advance only bound to a
  tension model (`eikonalIonic`). `New` refuses such a myocardium in a run
  without a coupled model, and electromechanics refuses it unless the
  signal is `electro`.
- `prePace` runs the pre-pacing the myocardium domain owns; it seeds the
  myocardium `Vm` only where the domain has one. `prePaceToConvergence`
  paces one single cell through its cell reaction, with the tension model
  when one is bound.

---

### `cellModelAssembly.H/C` (namespace)

Mounts the selected models as one `cellOdeSystem` per point.

- `mount(members, count, dict, prescribed, exchanges, provider)`
  takes a list of `mountedModel` (a model seen through `cellComponent`, and
  the points it advances). It checks
  that every model provides `cellOde()`, that all are scalar or all
  batched, that a model, the caller or the provider supplies every
  required signal, and that each selected exchange has a model that
  provides it and one that consumes it. It reads the
  integration plan from the models' `ODESolver` blocks and returns one
  `cellPopulation` that advances fixed steps `batchSize` cells at a time.

---

### `cellReaction.H/C`

The reaction of a domain's cells: its `ionicPopulations` and, once bound,
an active tension model in the same cell system. The myocardium domain, the
eikonal-ionic domain, the single-cell solver and each isometric cell of
tissue pre-pacing hold one.

- Constructed from the ionic model alone, its points read a voltage.
  Constructed with an activation-time field, every point integrates its
  own voltage and is excited at its activation time by the first pulse of
  its population's `singleCellStimulus`
  (`ionicModel::activationPulseDuration`); a negative time never excites.
- `readRestartState(mesh)` reads the ionic restart state.
- `bind(tension, dict, stretch, Ta, tensionLoaded)` mounts one system per
  population, with its point map. The exchanges are the tension model's
  `selectedExchanges()`. It rejects a restart that holds only one of the
  two model states.
- `advance(start, dt, Vm, Iion)` takes domain time in seconds and voltage
  in volts. Without a tension model it advances the ionic model alone.
  Otherwise, per cell it sets the stretch and the stretch rate; it hands
  each ionic population its voltage and SBDF2 rate (`beginReaction`),
  advances the pair over the step, then takes `Iion` from the ionic model
  (`endReaction`) and the unscaled tension from the accepted state, and
  lets the tension model store the accepted stretch. A population on the
  device advances all its cells at once; the tension comes from the
  device observation of the accepted states (`cellPopulation::observeDevice`), the current
  from `endReactions`, and the tension model keeps its stretch history on
  the host.
- `advance(start, dt)` is the same step for points excited at their
  activation time: instead of the voltage, each point's input is its
  pulse window, evaluated at every trial time; all points advance
  together. It publishes the unscaled tension and no current; the ionic
  outputs are those of the end of the step, as with a voltage.

---

### `electrophysiologyModel/printElectrophysiologySummary.H`

Included in the `electrophysiologyModel` constructor; prints the selected configuration.

---

### `system/electrophysicsSystem.H/.C`

Domain container and advance coordinator.

- `autoPtr<myocardiumDomainInterface> myocardium_` — primary domain

- `autoPtr<electroStateDomain> potentialDomain_` — optional bath/extracellular
  potential domain, only set for unified-phiE (bath-coupled bidomain) cases

- `autoPtr<electrophysicsAdvanceScheme> advanceScheme_`

- `PtrList<electroDomainInterface> conductionDomains_`

- `PtrList<electroDomainCoupler> conductionCouplingModels_`

- `PtrList<electroDomainInterface> ecgDomains_`

The actual timestep sequence is delegated to `advanceScheme_`; this container
just holds the assembled pieces.

---

### `system/electrophysicsSystemBuilder.H/C` (namespace)

Dictionary-driven factory.

```cpp
electrophysicsSystemBuilder::configureMyocardiumDomain
(
    system, mesh, dictionaries, deltaT
);
```

Each function takes the `electroDictionaries` (or the one dictionary it
needs) and hands each domain its own file: the myocardium
`myocardiumProperties`, its cell model, verifier and pre-pacing
`ionicProperties` with the entries of `myocardiumProperties`
(`cellModel()`), the bath `myocardiumProperties` and `torsoProperties`, each
conduction network its entry of `conductionSystemProperties`, each ECG
domain its entry of `ecgProperties`.

Builder functions, called in this order by the `electrophysiologyModel`
constructor (the ECG step through `electroModel::configureECGDomains()`, which
wraps the builder function) — the order matters, since later calls depend on
state set up by earlier ones:

| Function | Responsibility |
|---|---|
| `configureMyocardiumDomain(...)` | Instantiate myocardium domain via factory |
| `configureAdvanceScheme(...)` | Select the runtime advance scheme |
| `configureBathPotentialDomain(...)` | With `torsoCoupling bath`, instantiate the standalone bath/extracellular potential domain (an `electroStateDomain`, concretely `extracellularPotentialDomain`) from `torsoProperties`; requires the myocardium domain to already be configured |
| `configureConductionDomains(...)` | Load the Purkinje graph, instantiate its domain, and build its PVJ couplings in the same pass |
| `configureECGDomains(...)` | Select each domain's `ecgSolver`, which says what it reads (`source()`: myocardium, or the bath's `phiE`) and which myocardium it needs (`checkMyocardium`), then build the `ecgDomain` around it |

`configureBathPotentialDomain(...)` instantiates the optional standalone
domain, gated on `torsoCoupling bath`, from `torsoProperties`; a myocardium
without an extracellular potential (`hasExtracellularPotential()`, i.e. not
`bidomainSolver`) is then fatal. It requires the myocardium domain to be
configured (`system.hasMyocardium()`) and runs before
`configureECGDomains(...)`: the potential domain it builds is one of the state
providers a `torsoECG` domain is routed to.

Conduction (PVJ) couplings are built inside `configureConductionDomains(...)`
from the `coupling` sub-dictionary of each network entry of
`conductionSystemProperties`. The entry's `conductionSystemDomain` selects
the domain, its `conductionSystemSolver` how the network is solved, and its
`coupling`'s `type` (an `electroDomainCoupler`) how it meets the heart; none
of them is tied to `myocardiumModel`. ECG domains take no coupling: an ECG
reads the myocardium (or bath) state directly.

The builder accepts one conduction network domain and one ECG domain per
`ecgSolver`; domains with different solvers run together. The files each
pass reads are in [README.md](README.md).

---

## Advance schemes

`electrophysicsAdvanceScheme` is a runtime-selected orchestration strategy.

**Staged order** (method names as declared on `electrophysicsSystem`):

1. Prepare myocardium timestep (`myocardium.prepareTimeStep(...)`)
2. Prepare conduction couplings (`prepareConductionCouplings(...)`)
3. Advance conduction domains (`advanceConductionDomains(...)`)
4. Prepare myocardium couplings (`prepareMyocardiumCouplings(...)`)
5. Advance the primary domain — either:
   - no potential domain: `myocardium.advance(t0, dt, pimplePtr)`, or
   - a potential domain is set (`hasPotentialDomain()`): a split
     reaction/diffusion sequence coupling `myocardium` and
     `potentialDomain_` (see below)
6. Advance ECG domains (`advanceECGDomains(...)`)

### `advanceSchemes/staggeredElectrophysicsAdvanceScheme`

Single-pass weak coupling. Each domain sees the state from the previous
timestep. Suitable for unidirectional Purkinje → myocardium workflows.

```cpp
myocardium.prepareTimeStep(t0, dt);
system.prepareConductionCouplings(t0, dt);
system.advanceConductionDomains(t0, dt);
system.prepareMyocardiumCouplings(t0, dt);
myocardium.advance(t0, dt, pimplePtr);
system.advanceECGDomains(t0, dt);

```

**Bath/unified-phiE branch:** when `system.hasPotentialDomain()` (a bath
potential domain was configured via `configureBathPotentialDomain(...)`),
step 5 above is replaced by a split reaction/diffusion sequence instead of
the plain `myocardium.advance(...)` call — this requires a myocardium
domain whose `reactionDiffusion()` gives its split steps
(`reactionDiffusionDomain`, `steps` below):

```cpp
steps->solveReactionStep(t0, dt);
system.preparePotentialDomain(t0, dt);

if (bathPredictorCorrector_)   // default true
{
    // Predict Vm, then per outer PIMPLE pass: update phiE, correct Vm.
    steps->solveDiffusionStepOnce(t0, dt, pimplePtr);
    while (pimplePtr->loop())
    {
        system.advancePotentialDomain(t0, dt);
        steps->solveDiffusionStepOnce(t0, dt, pimplePtr);
    }
}
else
{
    // Update phiE, then solve Vm with the updated phiE held fixed.
    system.advancePotentialDomain(t0, dt);
    steps->solveDiffusionStep(t0, dt, pimplePtr);
}

steps->finalizeDiffusionStep(t0, dt);

```

This is how the bath/extracellular-potential coupling (unified phiE) is
implemented: `staggeredElectrophysicsAdvanceScheme` owns a
`bathPredictorCorrector_` switch that picks between the predictor-corrector
and the sequential variant above. The number of phiE/Vm passes is the PIMPLE
outer-corrector count; the scheme requires the `residualControl` to name
`phiE`, since the Vm residuals live on the heart submesh and are not seen by
the base-mesh `pimpleControl`. The keys are in
[electroDomains/README.md](../electroDomains/README.md).

---

## Helper files

### `overrideTypeName.H`

Drop-in replacement for OpenFOAM's `TypeName()` macro that adds `override` to
silence `-Winconsistent-missing-override` warnings in derived classes.

```cpp
// OpenFOAM standard (produces warning):
TypeName("myDerivedClass");

// This project:
OverrideTypeName("myDerivedClass");
// expands to: ClassName("myDerivedClass");
//             virtual const word& type() const override { return typeName; }

```

Used by the concrete classes registered in a run-time selection table; the abstract roots use `TypeName`.

---

### `dimVoltage.H`

Shared `dimensionSet` for voltage fields so all Vm declarations are
dimensionally consistent.

```cpp
extern const dimensionSet dimVoltage;
// = [1 2 -3 0 0 -1 0]  (Volts, SI)
// = dimMass * dimArea / (pow3(dimTime) * dimCurrent)

```

---

## Extension rules

When extending `core`:

- `core` owns orchestration only
- Domain layers own domain-family selection and state
- Solver folders own numerical kernels
- Coupler folders own exchange laws

New solver-family branching belongs in a domain-layer factory, not in the builder.

---

## Architecture diagram

```

┌─────────────────────────────────────────────────────────────┐
│ electroModel (top-level facade)                             │
│  • Reads the electro dictionaries (electroDictionaries)      │
│  • Owns electrophysicsSystem                                │
│  • Implements electroStateProvider (exposes Vm, phiE, σ)   │
│  • Entry point: evolve()                                    │
└─────────────────────────────────────────────────────────────┘
                            ↓
┌─────────────────────────────────────────────────────────────┐
│ electrophysicsSystem (domain container)                     │
│  • myocardium (implements myocardiumDomainInterface)        │
│  • potentialDomain (optional, implements electroStateDomain)│
│  • advanceScheme                                             │
│  • conductionDomains (Purkinje graphs)                       │
│  • ECG domains of ecgProperties (ECG solvers)                │
│  • couplers (Purkinje↔myocardium; ECG reads state directly) │
└─────────────────────────────────────────────────────────────┘
                            ↓
┌──────────────────────────────┬──────────────────────────────┐
│ electrophysicsAdvanceScheme  │ electrophysicsSystemBuilder  │
│ (abstract strategy)          │ (dictionary-driven factory)  │
│ • advance()                  │ • configureMyocardiumDomain()│
├──────────────────────────────┤ • configureAdvanceScheme()   │
│ Implementations:             │ • configureConductionDomains()│
│ • staggered (weak, with      │ • configureBathPotentialDomain()│
│   optional bath coupling)    │ • configureECGDomains()      │
└──────────────────────────────┴──────────────────────────────┘

```

## Library relations

- `electroModel.H` uses `electroStateProvider`, `electroDictionaries` and
  `electrophysicsSystem`, and exposes `ElectromechanicalSignalProvider`
  (`couplingModels`).
- `electrophysicsSystem.H` holds the domain interfaces, `electroDomainCoupler`,
  `myocardiumDomainInterface`, `reactionDiffusionDomain` and the advance
  scheme.
- `cellModelAssembly.H` and `cellReaction.H` build on `cellPopulation` and
  `cellComponent` (`cellOdeModels`); `cellReaction.H` also uses
  `ionicPopulations` (`ionicModels`).
- `dimVoltage.H` and `electroVolumeFieldDomain.H` are used by the myocardium
  domain layer, not by the builder or system files.
