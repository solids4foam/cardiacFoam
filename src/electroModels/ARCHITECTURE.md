# electroModels

Multi-domain spatial electrophysiology framework for OpenFOAM-based cardiac
simulation. Compiled as `libelectroModels`, it provides the co-simulation
infrastructure for three cardiac subsystems — myocardium, body-surface ECG
and the conduction system — each on its own mesh or graph, coupled through
typed interfaces at every timestep.

## Library dependencies

`Make/options` links `numericsModels`, `ionicModels`, `cellOdeModels`,
`genericWriter`, `activeTensionModels` and the OpenFOAM `finiteVolume`,
`meshTools`, `surfMesh`, `dynamicFvMesh`, `dynamicMesh` and `ODE` libraries.
It includes the headers of `couplingModels`. The `physicsModel` backend is
solids4foam (`solids4FoamModels`) or, with `USE_LIGHTWEIGHT_PHYSICSMODEL`,
the lightweight `physicsModel`. PETSc is optional (`USE_PETSC`).

## Runtime flow and public selectors

```text
physicsModel::New()             physicsProperties: type electroModel
  -> electroModel::New()        electroProperties: electroModel electrophysiology | singleCell
     -> electrophysiologyModel  electrophysiology
        -> myocardium domain    myocardiumProperties: myocardiumModel monodomain | bidomain | eikonal | eikonalIonic
           -> myocardiumSolver  monodomainSolver | bidomainSolver
```

The eikonal domains (`eikonalMyocardiumDomain`, and
`eikonalIonicMyocardiumDomain` derived from it) use no kernel of the
`myocardiumSolver` table. `singleCellSolver` registers in the parent
`electroModel` table as `singleCell` and bypasses this spatial assembly.

`electroDictionaries` reads the case input (see
[core/README.md](core/README.md)) and the builder hands each domain its
dictionary. Domain-specific selectors include `conductionSystemDomain`,
`conductionSystemSolver`, the `type` of a network's `coupling` (an
`electroDomainCoupler`) and `ecgSolver`.

---

## Vocabulary

| Term | Meaning here | Examples |
|---|---|---|
| **model** | The run-time-selected `physicsModel` that a solver evolves | `electrophysiologyModel`, `singleCellSolver`; `sequentialElectroMechanical` (in `electroMechanicalModels`) |
| **properties file** | The dictionary of a domain or model, holding its settings directly | `myocardiumProperties`, `ionicProperties` |
| **domain** | A region of the problem with its own mesh (or graph) and fields, advanced in time by the model; implements `electroDomainInterface` | `myocardiumDomain`, `conductionSystemDomain`, `extracellularPotentialDomain`, `ecgDomain` |
| **solver** (kernel) | The numerical method a domain uses, run-time selected inside that domain | `myocardiumSolver`, `conductionSystemSolver`, `ecgSolver` |
| **ionic model** | The cell-level membrane model, evaluated in every cell or node | `BuenoOrovio`, `TNNP` |
| **coupler** | The exchange law between two domains, applied between their advances | `reactionDiffusionPvjCoupler`, `eikonalPvjCoupler` |
| **advance scheme** | The order in which the domains and couplers are advanced in one time step | `staggeredElectrophysicsAdvanceScheme` |

One model assembles several domains, each of which selects its own solver.
The correspondence with solids4foam terms is in [README.md](README.md#solids4foam-terms).

---

## Directory structure

```text
electroModels/
├── core/                       Framework kernel
│   ├── system/                 Domain container + dictionary-driven builder
│   ├── advanceSchemes/         Time-step orchestration strategies
│   ├── electrophysiologyModel/ Concrete myocardium-centred entry point
│   ├── verificationModels/     Abstract verifier bases
│   └── *.H *.C                 Top-level model, domain interfaces, cell-model assembly, dictionary reader
├── torso/                      Heart+torso conductor shared by the bath and the lead fields:
│                               passiveConductor, torsoCoupling, heartPhiETrace
├── electroDomains/             Physical domain implementations
│   ├── myocardiumDomain/                3D myocardium: Vm PDE + ionic ODE; owns its
│   │                                    ionic model, verification model and restart state
│   ├── ecgDomain/                       ECG body region: elliptic Vm-driven PDE
│   ├── extracellularPotentialDomain/    Unified global phiE (heart+bath), bath only
│   └── conductionSystemDomain/          Purkinje/conduction network: 1D graph ODE
├── myocardiumModels/           Run-time-selectable myocardium diffusion solvers
├── ecgModels/                  Run-time-selectable ECG field solvers
├── conductionSystemModels/     Run-time-selectable conduction system solvers
└── electroCouplers/            Inter-domain coupling logic and endpoint contracts
```

---

## `core/`

The framework backbone. Owns orchestration only; domain-family selection is
delegated to domain-layer factories. [core/ARCHITECTURE.md](core/ARCHITECTURE.md)
describes its interfaces, builder and advance schemes.

| Component | Description |
|---|---|
| `electroModel` | `physicsModel` subclass and solver-level entry point. Owns the `electrophysicsSystem`; each `evolve()` call advances one step and delegates the stepping to the system. |
| `electrophysicsSystem` | Holds the assembled domain hierarchy: typed `myocardium_`, `conductionDomains_`, `ecgDomains_`, and the coupling model lists. Implements the ordered advance → couple → write sequence. |
| `electrophysicsSystemBuilder` | Builds the system from `electroDictionaries`: instantiates the myocardium domain through `myocardiumDomainInterface::New(...)`, then the conduction and ECG-stage domains. |
| `electrophysiologyModel` | Myocardium-centred orchestration wrapper registered once, under `electrophysiology`. Assembles the domains through the builder; the reaction-diffusion myocardium domain, not this class, owns the ionic model and verification model and reads/writes the ionic restart state. |
| `electrophysicsAdvanceScheme` | Abstract time-advance strategy; `staggered/` is the operator-split, single-pass weak-coupling implementation. |
| `electroDomainInterface` | Lifecycle contract of all domains: `time()`, `advance(t0, dt)`; optional `prepareTimeStep()`, `write()`, `end()`. |
| `electroStateProvider` | Read-only pointer accessors for the state a domain exposes upstream: `Vm`, activation time, `phiE`, conductivities, `chi`, `Cm`, `c0` and the mesh and subset maps. Consumed by the ECG solvers and the builder. |
| `cellModelAssembly`, `cellReaction` | Mount ionic and active-tension models as one cell system and advance it with the domain. |
| `electroDictionaries` | Reader of the case's electro dictionaries. |
| `verificationModels/` | Abstract verifier bases implemented in `src/verificationModels`. |

---

## `electroDomains/`

Domains own specific meshes and fields, communicating via
`electroStateProvider` and `electroCouplers`.

### `myocardiumDomain/`

Primary 3D cardiac region. Selects concrete solvers via
`myocardiumDomainInterface`. Each domain is constructed from the mesh,
`electroDictionaries` and the initial time step, and reads the dictionaries it
needs. Only what every domain does is pure virtual; the optional members
(`bindCellReaction`, `needsActiveTension`, `prePace`, the restart state,
`hasExtracellularPotential`, `provider`) have a default in the interface: no
action, false or null, and a fatal error for `bindCellReaction`.

**`myocardiumDomain`**

- Inherits: `myocardiumDomainInterface` (hence `electroDomainInterface`,
  `tissueCouplingEndpoint`, `electroStateProvider`), `electroVolumeFieldDomain`,
  `reactionDiffusionDomain` (the split reaction and diffusion steps a bath
  needs)
- Owns: `autoPtr<myocardiumSolver>`, `autoPtr<ionicModel>` and the optional
  `autoPtr<electroVerificationModel>`; reads and writes the ionic restart state
  on the myocardium mesh, the whole mesh or the `fvMeshSubset` of a `cellZone`
- Fields: `Vm_` (transmembrane voltage), `sourceField_` (external current
  injection)
- On construction: detects whether the solver provides `phiE` (bidomain case)
  and binds it
- Implements the `myocardiumDomainInterface` services `suggestExplicitDeltaT()`,
  `shouldPostProcess()`, `exportStates()`, `postProcess()` and `provider()`

**`eikonalMyocardiumDomain`**

- Inherits: `myocardiumDomainInterface`
- Owns: activation-time state (`activationTime_`, exposed via
  `activationTime()`, `activationTimeField()` and `activationTimePtr()`) and the
  3D eikonal transport fields; requires no ionic model
- Exposes activation time through the tissue coupling endpoint used by the PVJ
  couplers

**`eikonalIonicMyocardiumDomain`** — derives from `eikonalMyocardiumDomain` and
adds ionic cells excited at their activation time.

**`myocardiumSolver`** — abstract diffusion solver base

- `solveDiffusionExplicit(dt)` / `solveDiffusionImplicit(dt)` — spatial PDE
  kernel; operates on an `electroVolumeFieldDomain&` passed by the caller
- `phiEPtr()` — extracellular field pointer (null for monodomain)
- `conductivityPtr()` — conductivity tensor if available

### `ecgDomain/`

The body-surface region. Solves a passive Laplace/Poisson equation driven by
the myocardial `Vm` gradient as a source term. Has no ionic model.

**`ecgDomain`**

- Inherits: `electroDomainInterface`, `electroStateProvider`
- Holds: `const electroStateProvider& stateProvider_` — reference to the
  upstream myocardium
- Owns: `autoPtr<ecgSolver>`
- Reads its electrodes with `readEcgElectrodes` (`ecgElectrodes.H`); the
  lead-field build reads them with the same function.

**`ecgElectrodeCells`** — the cell of each electrode of a torso ECG, owned by
one processor; used by `torsoECG` (bath) and `leadFieldConductor` (lead
fields).

**`ecgSolver`** — abstract ECG solver base, selected by the `ecgSolver` key of
an `ecgProperties` entry.

### `extracellularPotentialDomain/`

Unified global extracellular potential domain. Implements `electroStateDomain`.

- Inherits: `electroDomainInterface`, `electroStateProvider`
- Owns the global `phiE` on a base mesh covering the heart cell zone plus one
  or more bath cell zones, and solves its elliptic Poisson equation driven by
  the scattered heart `Vm`.
- Owns a `passiveConductor` (`torso/`): the heart+torso conductivities, the
  operator, the boundary data of the potential, the reference pin and the
  heart source. Its users are this domain (`torsoCoupling bath`) and the lead
  fields of `torsoECG` (`torsoCoupling leadField`: `leadFieldConductor`,
  `buildLeadFields`).
- Owns the global `phiE` (base mesh) and the heart `phiE` (heart mesh), the
  restriction of the global one to the heart cells with, under
  `bathHeartPhiETrace global`, the exposed-face trace. It is their only
  writer: `updateHeartPhiE` writes the heart `phiE` at construction and after
  every global solve.
- The bidomain myocardium solver constructs no `phiE` of its own with a bath:
  the model tells the kernel (`externalPhiE`) and the kernel reads the heart
  `phiE` (`bindExternalPhiE`, a `const` reference) in its `Vm` equation.
- A verification model receives the global `phiE` from this domain through the
  hook `bindVerificationPhiE`, and its `phiE` source is applied to the global
  equation. `phiEInterfaceGradient` publishes the cell gradient used by the
  face corrections of the `phiE` operator, for a verification model that
  requests it (`requiresInterfaceGradient`).
- Exposes `phiE` to `torsoECG`-class ECG solvers for electrode sampling.

### `conductionSystemDomain/`

The Purkinje/His-bundle network. Advances activation on a graph or 1D cable,
then provides activation timing to the PVJ coupler for injection into the
myocardium.

**`conductionSystemDomain`** — concrete graph-topology conduction domain

- Inherits: `electroDomainInterface`, `networkCouplingEndpoint`
- Owns: `autoPtr<conductionSystemSolver>`, `conductionGraph`, ionic model
  state, PVJ metadata
- `conductionSystemSolver` — abstract 1D solver, selected by the network entry
  of `conductionSystemProperties` independently of the myocardium solver

---

## `myocardiumModels/`

Concrete reaction-diffusion implementations of `myocardiumSolver`; the
equations are in [myocardiumModels/README.md](myocardiumModels/README.md).

| Class | Type name | Notes |
|---|---|---|
| `monodomainSolver` | `monodomainSolver` | Single-domain FVM for `Vm` |
| `bidomainSolver` | `bidomainSolver` | Coupled `Vm` and `phiE`; owns and solves its `phiE` without a bath; with a bath it owns none and reads the heart `phiE` that the bath domain owns and writes |

`singleCellSolver` is registered in the parent `electroModel` table as
`singleCell` and bypasses the myocardium-domain factory. The factory,
`myocardiumDomainInterface::New`, selects the domain from its run-time table
by `myocardiumModel`: `eikonalMyocardiumDomain` (`eikonal`),
`eikonalIonicMyocardiumDomain` (`eikonalIonic`), or a reaction-diffusion
`myocardiumDomain` (`monodomain`, `bidomain`) whose kernel is
`<myocardiumModel>Solver`.

---

## `ecgModels/`

Concrete implementations of `ecgSolver`.

| Class | Type name | Method |
|---|---|---|
| `pseudoECGSolver` | `pseudoECG` | Volume integral of `∇Vm · r̂ / r²` (`infiniteMediumLeadField`); no body-conductor mesh |
| `torsoECG` | `torsoECG` | Potential at electrodes in the torso: with `torsoCoupling bath`, cell-centre sampling of the unified `phiE`; with `torsoCoupling leadField`, the lead fields of `buildLeadFields` contracted with the heart source of `Vm` (`leadFieldECG`). State-provider routing is done by `electrophysicsSystemBuilder::configureECGDomains` |
| `eikonalECG` | `eikonalECG` | Template-voltage surrogate: reconstructs `Vm(x,t) = U(t - activationTime(x))` from single-cell templates, then integrates with `infiniteMediumLeadField`. No reaction-diffusion solve per step. See [ecgModels/eikonalECG/README.md](ecgModels/eikonalECG/README.md) |

The classes these models are built from:

| Class | Folder | Used by | Role |
|---|---|---|---|
| `infiniteMediumLeadField` | `infiniteMediumLeadField/` | `pseudoECG`, `eikonalECG` | The lead field of an infinite homogeneous medium and its `1/(4 pi sigmaExtracellular)` scaling |
| `leadFieldECG` | `leadFieldECG/` | `torsoECG` (`torsoCoupling leadField`) | Loads the lead fields of `buildLeadFields`, checks their signature and evaluates the channels from the heart source of `Vm` |
| `leadFieldConductor` | `leadFieldECG/` | `leadFieldECG`, `buildLeadFields`, the lead-field verifiers | The `passiveConductor` of an ECG domain: the heart sub-mesh, Gi and Ge (those of a running bidomain heart), `torsoProperties`, the electrodes of the ECG domain and the signature |
| `leadFieldAdjoint` | `leadFieldECG/` | `buildLeadFields` | The transpose of the explicit part of the conductor's operator (`probedOperator`) and the self-checks of the build |

`tissueTemplates.H`, beside `eikonalECG`, holds the compiled endo/mid/epi
templates. Templates generated from an ionic model, one per
`ionicHeterogeneity` region, come from `ionicModels/ionicTemplates`, which
`eikonalECG` uses for `Vm`.

---

## `conductionSystemModels/`

Concrete implementations of `conductionSystemSolver`; the equations and
calibration are in [conductionSystemModels/README.md](conductionSystemModels/README.md).

| Class | Type name | Method |
|---|---|---|
| `monodomain1DSolver` | `monodomain1DSolver` | Implicit backward-Euler cable equation + ionic ODE, Hines tree elimination (tree topology) |
| `eikonalSolver1D` | `eikonalSolver1D` | Dijkstra shortest path on the graph, seeded from every pre-activated node; activation times only |
| `restitutionEikonalSolver1D` | `restitutionEikonalSolver1D` | Re-excitable activation solver with a conduction-velocity restitution table |

---

## `electroCouplers/`

Transfers state between domains at each timestep, between domain advances in
the `electrophysicsSystem` step sequence. The PVJ equations are in
[electroCouplers/README.md](electroCouplers/README.md).

| Class | Role |
|---|---|
| `electroDomainCouplingEndpoints.H` | Mix-in interfaces: `tissueCouplingEndpoint` (implemented by `myocardiumDomain`) and `networkCouplingEndpoint` (implemented by conduction system domains). Provide typed access to injection targets and activation sources. |
| `electroDomainCoupler.H/C` | Base class of all couplers. Named pair of domain references with `prepareSecondaryCoupling()` and `preparePrimaryCoupling()` hooks. |
| `pvjCoupler/pvjMapper.H/C` | Purkinje–ventricular junction topology mapper: maps conduction-system terminal nodes to the nearest myocardium cells and moves sources between the network and the tissue mesh. |
| `pvjCoupler/pvjCoupler.H/C` | PVJ coupling-family base. Owns the shared PVJ mapper, coupling-mode parsing and network endpoint binding. |
| `pvjCoupler/reactionDiffusion/reactionDiffusionPvjCoupler.H/C` | Exchanges a junction current through a 1D-to-3D resistance: reads terminal `Vm` and injects the current into `myocardiumDomain::sourceField_` or onto the myocardium `Vm` matrix diagonal. |
| `pvjCoupler/eikonal/eikonalPvjCoupler.H/C` | Transfers Purkinje terminal activation times into the myocardium eikonal domain; also gathers myocardial activation times back onto the terminals. |
| `pvjCoupler/eikonalMonodomain/eikonalMonodomainPvjCoupler.H/C` | Eikonal network to monodomain tissue: the junction current is driven from a voltage template, and myocardial activation times are gathered back onto the network terminals. |

Bath coupling is done by `extracellularPotentialDomain`, which owns the global
`phiE` solve and binds a restricted view of it directly into the bidomain
myocardium solver.

---

## Timestep data flow

`electrophysicsSystem` runs the staged order of the advance scheme
([core/ARCHITECTURE.md](core/ARCHITECTURE.md#advance-schemes)):

```text
myocardium.prepareTimeStep
prepareConductionCouplings      couplers read the network state
advanceConductionDomains        conductionSystemDomain.advance
prepareMyocardiumCouplings      couplers inject into the myocardium
myocardium advance              cellReaction::advance per cell (ionic ODE),
                                myocardiumSolver.solveDiffusion* (Vm PDE),
                                phiE solve (bidomain)
                                with a bath: split reaction/diffusion steps
                                around advancePotentialDomain
advanceECGDomains               ecgSolver reads the myocardium state
write() / end() on all domains and couplers
```

## Domain field ownership

| Domain | Fields owned |
|---|---|
| `myocardiumDomain` | `Vm_`, `Iion_`, `activationTime_`, `sourceField_`; its bidomain kernel owns local `phiE` and can synchronize it from the bath domain |
| `conductionSystemDomain` | `Vm1D_`, `Iion1D_`, `activationTime_` (per node), `terminalCurrent_`, `terminalSource_`, the junction conductances and tissue voltages it solves against |
| `eikonalMyocardiumDomain`, `eikonalIonicMyocardiumDomain` | `activationTime_`; the eikonal-ionic domain adds the ionic state of its cells |
| `ecgDomain` | electrode config, ECG output — reads `Vm` from the myocardium via `electroStateProvider` |
| `extracellularPotentialDomain` | global `phiE`, `sigmaTotal`, and scattered `VmGlobal` |

---

## Inheritance summary

```text
electroDomainInterface
    ├── myocardiumDomainInterface + electroStateProvider + tissueCouplingEndpoint
    │     ├── myocardiumDomain (+ reactionDiffusionDomain, electroVolumeFieldDomain)
    │     └── eikonalMyocardiumDomain
    │           └── eikonalIonicMyocardiumDomain
    ├── ecgDomain + electroStateProvider
    ├── electroStateDomain + electroStateProvider
    │     └── extracellularPotentialDomain
    └── conductionSystemDomain + networkCouplingEndpoint

myocardiumSolver              (no base; operates on an electroVolumeFieldDomain&)
    ├── monodomainSolver
    └── bidomainSolver        (owns phiE without a bath; reads the bath's heart phiE with one)

electroStateProvider
    ← implemented by: electroModel, myocardiumDomainInterface,
                      ecgDomain, electroStateDomain
    ← consumed by:    electrophysicsSystemBuilder (ECG domains read
                      myocardium state through this interface)

ElectromechanicalSignalProvider  (from couplingModels/)
    ← implemented by: ionicModel
    ← exposed by:     electroModel::provider() → myocardium → ionicModel
```
