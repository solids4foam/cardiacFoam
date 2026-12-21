# electroModels/core — Architecture

The `core/` directory is the orchestration layer for the multi-domain electrophysiology system.
It does not solve myocardium, Purkinje, or ECG physics directly. It does four things:

1. Selects the top-level electro model
2. Builds the assembled domain system
3. Selects the timestep orchestration scheme
4. Runs the domains and couplers in the correct order

Internally `core/` is organised into four subdirectories (`system/`,
`advanceSchemes/`, `electrophysiologyModel/`, `verificationModels/`) plus flat
pure-abstract interface headers that carry no peer dependencies.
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
├─ myocardiumSolver (abstract)
│  ├─ monodomainSolver
│  └─ bidomainSolver
└─ myocardiumDomain (concrete)

```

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
| `chiPtr()` / `CmPtr()` / `c0Ptr()` | `const dimensionedScalar*` or `nullptr` |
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
  `electroProperties` and the files it declares, read before the mesh; each file read is written as `<file>.withDefaultValues` at
  `end()`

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

- `mount(models, count, dict, prescribed, exchanges, provider)`
  takes a list of models, each seen through `cellComponent`. It checks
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
  device observation of the accepted states (`observeDevice`), the current
  from `endReactions`, and the tension model keeps its stretch history on
  the host.
- `advance(start, dt)` is the same step for points excited at their
  activation time: instead of the voltage, each point's input is its
  pulse window, evaluated at every trial time; all points advance
  together. It publishes the unscaled tension and no current; the ionic
  outputs are those of the end of the step, as with a voltage.

---

### `electrophysiologyModel/printElectrophysiologySummary.H`

Startup banner and configuration summary parser.
Included in the `electrophysiologyModel` constructor to echo the selected solver hierarchy, advance scheme, active ionic models, tissue heterogeneities, and spatial dimensions to the terminal prior to execution.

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

Builder functions, called in this order by the caller (`electrophysiologyModel`'s
constructor) — the order matters, since later calls depend on state set up by
earlier ones:

| Function | Responsibility |
|---|---|
| `configureMyocardiumDomain(...)` | Instantiate myocardium domain via factory |
| `configureAdvanceScheme(...)` | Select the runtime advance scheme |
| `configureBathPotentialDomain(...)` | With `torsoCoupling bath`, instantiate the standalone bath/extracellular potential domain (an `electroStateDomain`, concretely `extracellularPotentialDomain`) from `torsoProperties`; requires the myocardium domain to already be configured |
| `configureConductionDomains(...)` | Load the Purkinje graph, instantiate its domain, and build its PVJ couplings in the same pass |
| `configureECGDomains(...)` | Select each domain's `ecgSolver`, which says what it reads (`source()`: myocardium, or the bath's `phiE`) and which myocardium it needs (`checkMyocardium`), then build the `ecgDomain` around it |

No `configure*Couplings(...)` functions exist.

`configureBathPotentialDomain(...)` instantiates an optional standalone
domain, gated on `torsoCoupling bath` in `electroProperties`, from
`torsoProperties`; a myocardium without an
extracellular potential (`hasExtracellularPotential()`, i.e. not
`bidomainSolver`) is then fatal. It builds no couplings. It requires the myocardium
domain to already be configured (`system.hasMyocardium()`). It runs before
`configureECGDomains(...)`: the potential domain it builds is one of the
state providers `configureECGDomains(...)` routes a `torsoECG` domain to.

Conduction (PVJ) couplings are built inside `configureConductionDomains(...)`
from the `coupling` sub-dictionary of each network entry of
`conductionSystemProperties`. The entry's `conductionSystemDomain` selects
the domain, its `conductionSystemSolver` how the network is solved, and its
`coupling`'s `type` (an `electroDomainCoupler`) how it meets the heart; none
of them is tied to `myocardiumModel`. ECG domains take no coupling: an ECG reads the
myocardium (or bath) state directly, and `torsoCoupling` couples the torso.

Current rules:

- `conductionSystemProperties` is read exactly when `electroProperties` sets
  `conductionSystem yes`; it holds at least one network
- At most one conduction network domain: the root stimulus starts a single
  network, and its outputs (`purkinjeNetwork.dat`, ...) have fixed names
- One ECG domain per `ecgSolver`, holding all its electrodes; domains with
  different solvers run together. The output file is named after the solver
  (`pseudoECG.dat`, `torsoECG.dat`, `eikonalECG.dat`)
- An ECG domain writes its time series at the output times; with
  `writeEveryTimeStep yes` it writes a row every time step, for QRS and
  waveform measurements independent of `writeInterval`
- Every network entry holds a `coupling` sub-dictionary that links it to the
  myocardium
- `torsoProperties` is read exactly when `torsoCoupling` is `bath` or
  `leadField`; `torsoCoupling bath` builds the bath domain from it,
  `torsoCoupling leadField` leaves it to the lead fields of `torsoECG`
- `ecgProperties` is read exactly when `ecg yes`; an ECG domain entry takes
  no `coupling`
- A file that is read must exist; a file that is not read is ignored when
  present

---

## Domain assembly

### Bath potential domain (single, optional)

Build the bath domain of `torsoCoupling bath`. Independent of the
conduction and ECG passes; only depends on the myocardium domain already
being built. Built before conduction, since a `torsoECG`-class ECG domain
built afterwards may need it.

### Conduction (single pass)

Build the network entry of `conductionSystemProperties` (only one is
accepted) and then the coupler of its `coupling` sub-dictionary, which links
that network to the myocardium.

### ECG (single pass)

Build every entry in `ecgProperties`. Each domain's `ecgSolver` (`pseudoECG`,
`eikonalECG`, or `torsoECG`) determines which `electroStateProvider` it reads
from; `torsoECG` requires a torso (`torsoCoupling` not `none`) and reads the bath potential
domain of the previous step (`torsoCoupling bath`) or the myocardium
(`torsoCoupling leadField`).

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
`bathPredictorCorrector_` switch (dictionary key
`bathPredictorCorrector` of `myocardiumProperties`, default `true`, read
only with `torsoCoupling bath`) that picks between the two sub-variants
above. The number of phiE/Vm passes is `PIMPLE
nOuterCorrectors` in `fvSolution`, and `PIMPLE residualControl` stops them
early; it must name `phiE`, since the Vm residuals live on the heart
submesh and are not seen by the base-mesh `pimpleControl`.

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
// expands to: virtual const word& type() const override { return typeName; }

```

Used by all polymorphic solver classes in `electroModels`.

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

## Coupling configuration examples

The `coupling` sub-dictionary of a network entry of
`conductionSystemProperties`.

### Reaction-diffusion PVJ

```cpp
purkinjeNetwork
{
    // ... the network
    coupling
    {
        type                    reactionDiffusionPvjCoupler;
        couplingMode            unidirectional;
        pvjCouplingScheme       implicit; // optional: explicit | implicit
        pvjRadius               6e-4;
        rPvj                    500.0;
    }
}

```

### Eikonal PVJ

```cpp
purkinjeNetwork
{
    // ... the network
    coupling
    {
        type                    eikonalPvjCoupler;
        couplingMode            unidirectional;
        pvjRadius               6e-4;
    }
}

```

`bidirectional` is implemented for `eikonalPvjCoupler`: it gathers myocardial
activation times onto the network terminals via `mapper_.gatherActivationTimes`.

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

## File dependency overview

```

electroModel.H
  ├─ electromechanicalSignalProvider.H
  ├─ electroStateProvider.H
  └─ system/electrophysicsSystem.H
     ├─ electroDomainInterface.H
     │  ├─ myocardiumDomain (implements)
     │  ├─ conductionSystemDomain (implements)
     │  └─ ecgDomain (implements)
     ├─ electroStateDomain.H  (electroDomainInterface + electroStateProvider)
     │  └─ extracellularPotentialDomain (implements; the bath/potential domain)
     ├─ electroDomainCoupler.H
     ├─ myocardiumDomainInterface.H
     └─ advanceSchemes/electrophysicsAdvanceScheme.H
        └─ advanceSchemes/staggered/staggeredElectrophysicsAdvanceScheme.H

system/electrophysicsSystemBuilder.H
  ├─ system/electrophysicsSystem.H  (as above)
  └─ electroStateProvider.H

cellModelAssembly.H
  └─ cellPopulation.H  (cellOdeModels)

cellReaction.H
  └─ cellPopulation.H  (cellOdeModels)

overrideTypeName.H  (used by all polymorphic solver classes)
dimVoltage.H / electroVolumeFieldDomain.H  (used by the myocardium domain
  layer, e.g. myocardiumDomain.H / myocardiumSolver.H — not included from
  core's builder or system files directly)

```

---

## Key design principles

1. **Domain separation** — each domain implements `electroDomainInterface` and advances independently.
2. **Dependency inversion** — domains depend on abstract interfaces (`electroStateProvider`, `electroDomainInterface`), not concrete solvers.
3. **One-way coupling** — post-domains (ECG) read state via `electroStateProvider` pointers; they never call back into the primary domain.
4. **Runtime selection** — `electrophysicsSystemBuilder` enables dictionary-driven instantiation instead of hard-coded branching.
5. **Pluggable orchestration** — `electrophysicsAdvanceScheme` subclasses allow swapping weak vs strong coupling without changing any domain code.
6. **Type safety** — `electroVolumeFieldDomain` enforces that 3D solvers provide volumetric fields; graph solvers cannot accidentally fill a 3D-mesh role.
