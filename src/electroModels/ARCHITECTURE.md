# electroModels

Multi-domain spatial electrophysiology framework for OpenFOAM-based cardiac simulation.

Compiled as `libelectroModels`. Provides co-simulation infrastructure for three cardiac subsystems — myocardium, body-surface ECG, and the conduction system — each on a separate mesh, coupled through typed interfaces at every timestep.

## Runtime flow and public selectors

```text
physicsModel::New()             physicsProperties: type electroModel
  -> electroModel::New()        electroProperties: electroModel electrophysiology | singleCell
     -> electrophysiologyModel  electrophysiology
        -> myocardium domain    myocardiumProperties: myocardiumModel monodomain | bidomain | eikonal
           -> myocardiumSolver  monodomainSolver | bidomainSolver
```

`myocardiumModel eikonal` builds `eikonalMyocardiumDomain`, which uses no
kernel of the `myocardiumSolver` table. `singleCellSolver` registers in the
parent `electroModel` table as `singleCell` and bypasses this spatial
assembly.

`electroDictionaries` reads the case input, one file per domain or model in
the `constant` directory of the electro mesh: the root `electroProperties`
(`electroModel`; for `electrophysiology` `torsoCoupling none | bath |
leadField` and the switches `conductionSystem` and `ecg`; for `singleCell`
`activeTension` and the pacing protocol), for a tissue model
`myocardiumProperties` (`myocardiumModel`), `ionicProperties` (not for
`myocardiumModel eikonal`), and, as the root declares them,
`conductionSystemProperties`, `torsoProperties`, `ecgProperties` and the
single-cell `activeTensionProperties`. The builder hands each domain its
dictionary. Domain-specific selectors include `conductionSystemDomain`,
`conductionSystemSolver`, the `type` of a network's `coupling` (an
`electroDomainCoupler`) and `ecgSolver`.

This complete electrophysiology path is built in both full solids4foam and
lightweight modes. The build-mode boundary is outside this library:
`electroMechanicalModels` is built only in full mode.

---

## Vocabulary

The terms used in this library, and the nearest solids4foam term for readers
coming from there.

| Term | Meaning here | Examples | Nearest solids4foam term |
|---|---|---|---|
| **model** | The run-time-selected `physicsModel` that a solver evolves; selected in `constant/physicsProperties` (`type electroModel;` or `type electroMechanicalModel;`) and then by a key in its own properties dictionary | `electrophysiologyModel` (selected as `electroModel electrophysiology`), `singleCellSolver` (`electroModel singleCell`); `sequentialElectroMechanical` (in `electroMechanicalModels`) | `solidModel`, `fluidModel`, `fluidSolidInterface` |
| **properties file** | The dictionary of a domain or model, holding its settings directly; there are no `<name>Coeffs` sub-dictionaries | `myocardiumProperties`, `ionicProperties` | `<solidModel>Coeffs`, e.g. `kirchhoffPlateCoeffs` |
| **domain** | A region of the problem with its own mesh (or graph) and fields, advanced in time by the model; implements `electroDomainInterface` | `myocardiumDomain`, `conductionSystemDomain`, `extracellularPotentialDomain`, `ecgDomain` | the solid or fluid region of a `fluidSolidInterface` |
| **solver** (kernel) | The numerical method a domain uses, run-time selected inside that domain | `myocardiumSolver` (`monodomainSolver`, `bidomainSolver`, selected by `myocardiumModel monodomain \| bidomain`), `conductionSystemSolver`, `ecgSolver` | the discretisation inside a `solidModel` (no separate selector) |
| **ionic model** | The cell-level membrane model, evaluated in every cell or node | `BuenoOrovio`, `TNNP` | mechanical law (the `type` of an entry in the `mechanical` list of `mechanicalProperties`) |
| **coupler** | The exchange law between two domains, applied between their advances | `reactionDiffusionPvjCoupler`, `eikonalPvjCoupler` | the interface coupling of `fluidSolidInterface` (with `interfaceToInterfaceMapping`) |
| **advance scheme** | The order in which the domains and couplers are advanced in one time step | `staggeredElectrophysicsAdvanceScheme` | the coupling algorithm of a `fluidSolidInterface`: closest is the single-pass `weakCoupling`; `fixedRelaxation`, `Aitken`, `IQNILS` iterate to strong coupling. In solids4foam this choice is the `fluidSolidInterface` type itself, not a separate selector |

Two differences to keep in mind:

- In solids4foam the key that selects the model is named after the model
  family (`solidModel kirchhoffPlate;`). Here `electroModel electrophysiology`
  selects one spatial model for every tissue case, and `myocardiumModel
  <name>` in `myocardiumProperties` selects its myocardium: `monodomain` and
  `bidomain` name a kernel (`monodomainSolver`, `bidomainSolver`), and
  `eikonal` has no kernel.
- A solids4foam `solidModel` is one class per method. Here one model
  assembles several domains, each of which selects its own solver.

---

## Directory structure

```

electroModels/
├── core/                       Framework kernel — stable abstractions
│   ├── system/                 Domain container + dictionary-driven builder
│   ├── advanceSchemes/         Time-step orchestration strategies
│   └── electrophysiologyModel/ Concrete myocardium-centred entry point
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

The framework backbone. Owns orchestration only; domain-family selection is delegated to domain-layer factories.

| File | Description |
|---|---|
| `electroModel.H/C` | OpenFOAM `physicsModel` subclass. Solver-level entry point. Owns the `electrophysicsSystem`, drives the time loop via `evolve()`, and delegates all stepping to the system. |
| `system/electrophysicsSystem.H/C` | Holds the assembled domain hierarchy: typed `myocardium_`, `conductionDomains_`, `ecgDomains_`, and coupling model lists. Implements the ordered advance → couple → write sequence. |
| `system/electrophysicsSystemBuilder.H/C` | Builds the full system from the electro dictionaries (`electroDictionaries`). Instantiates the myocardium domain through `myocardiumDomainInterface::New(...)`, then assembles conduction and ECG-stage domains. |
| `electrophysiologyModel/` | Top-level myocardium-centered orchestration wrapper registered once, under `electrophysiology`. Assembles the domains through the builder; the reaction-diffusion myocardium domain, not this class, owns the ionic model and verification model and reads/writes the ionic restart state (the eikonal domain has no ionic model). |
| `advanceSchemes/electrophysicsAdvanceScheme.H/C` | Abstract time-advance strategy. Defines when the ionic solve and the diffusion solve are called relative to each other. |
| `advanceSchemes/staggered/` | Staggered (operator-split) time advance: single-pass weak coupling. |
| `electroDomainInterface.H` | Minimal lifecycle contract that all electro domains implement. Pure virtual: `time()`, `advance(t0, dt)`. Optional no-ops: `prepareTimeStep()`, `write()`, `end()`. |
| `electroStateProvider.H` | Read-only field interface implemented by domains that expose fields upstream: `VmPtr()`, `phiEPtr()`, `conductivityPtr()`. Consumed by ECG solver and the builder. |
| `dimVoltage.H` | Shared dimension set for voltage fields (`[1 2 -3 0 0 -1 0]`, i.e. V). |
| `overrideTypeName.H` | Macro to assign a lowercase runtime type name, used with `addToRunTimeSelectionTable`. |

---

## `electroDomains/`

Domains own specific meshes and fields, communicating via `electroStateProvider` and `electroCouplers`.

### `myocardiumDomain/`

Primary 3D cardiac region. Selects concrete solvers via `myocardiumDomainInterface`.

**`myocardiumDomain`**

- Inherits: `myocardiumDomainInterface` (hence `electroDomainInterface`,
  `tissueCouplingEndpoint`, `electroStateProvider`), `electroVolumeFieldDomain`
- Owns: `autoPtr<myocardiumSolver>`, `autoPtr<ionicModel>` and the optional
  `autoPtr<electroVerificationModel>`; reads and writes the ionic restart state
  on the myocardium mesh: the whole mesh, or with a `cellZone` the
  `fvMeshSubset` of the zone, whose cells are the zone's in ascending order.
  The state file has one row per cell of that mesh, on each processor;
  `redistributeRestartState` moves it between the serial and processor
  directories by those rows

- Fields: `Vm_` (transmembrane voltage), `sourceField_` (external current injection)

- On construction: detects whether the solver provides `phiE` (bidomain case) and binds it

- Domain-specific capabilities (not part of the lifecycle interface): `suggestExplicitDeltaT()`, `shouldPostProcess()`, `exportStates()`, `postProcess()`, `provider()`

**`eikonalMyocardiumDomain`**

- Inherits: `myocardiumDomainInterface`

- Owns: activation-time state (`activationTime_`, exposed via `activationTime()`,
  `activationTimeField()` and `activationTimePtr()`) and the 3D eikonal transport
  fields

- Does not require an ionic model

- Exposes activation time through the same tissue coupling endpoint used by the PVJ couplers

**`myocardiumSolver`** — abstract diffusion solver base

- `solveDiffusionExplicit(dt)` / `solveDiffusionImplicit(dt)` — spatial PDE kernel

- `phiEPtr()` — returns extracellular field pointer (or null for monodomain)

- `conductivityPtr()` — returns conductivity tensor if available

### `ecgDomain/`

The body-surface region. Solves a purely passive Laplace/Poisson equation driven by the myocardial `Vm` gradient as a source term. Has no ionic model.

**`ecgDomain`**

- Inherits: `electroDomainInterface`, `electroStateProvider`

- Holds: `const electroStateProvider& stateProvider_` — reference to the upstream myocardium

- Owns: `autoPtr<ecgSolver>`

- Reads its electrodes with `readEcgElectrodes` (`ecgElectrodes.H`): the
  entry's own electrode positions, else those shared by all ECG domains.
  The lead-field build reads them with the same function.

**`ecgElectrodeCells`** — the cell of each electrode of a torso ECG, owned
by one processor; an electrode outside the mesh is fatal. Used by `torsoECG`
(bath) and `leadFieldConductor` (lead fields).

**`extracellularPotentialDomain`** — unified global extracellular potential
domain. Implements `electroStateDomain`.

- Inherits: `electroDomainInterface`, `electroStateProvider`

- Owns: `phiE` field on a base mesh covering the heart cell zone plus one or
  more bath cell zones.

- Solves an elliptic Poisson equation for `phiE` driven by the scattered heart
  `Vm`, with Dirichlet `groundPatches` and Neumann `surfaceCurrentPatches`.
  Each surface current is a `Function1` of time, set at the end `t0 + dt`
  of the step before every `phiE` solve
  ([electroDomains/README.md](electroDomains/README.md#ground-and-surface-currents-of-the-bath)).

- Owns a `passiveConductor` (`torso/`), built from the top-level `torso`
  block: the heart+torso cell and face conductivities, the operator, the
  boundary data of the potential (patch types, ground values, surface
  currents), the reference pin and the heart source. `passiveConductor` has
  two users: this domain (`torsoCoupling bath`) and the lead fields of
  `torsoECG` (`torsoCoupling leadField`: `leadFieldConductor`,
  `buildLeadFields`).

- Owns both extracellular potentials: the global `phiE` (base mesh) and
  the heart `phiE` (heart mesh), the restriction of the global one to the
  heart cells with, under `bathHeartPhiETrace global`, the exposed-face
  trace. It is their only writer: `updateHeartPhiE` writes the heart `phiE`
  once at construction and after every global solve. The heart `phiE` gets
  its patch types and wall-gradient states once, at construction, so its
  gradient stencils are built from final states. The bidomain myocardium
  solver constructs no `phiE` of its own with a bath: the model reads
  `torsoCoupling` once and tells the kernel (`externalPhiE`). The kernel
  reads the heart `phiE` (`bindExternalPhiE`, a `const` reference) in its Vm
  equation. A verification model receives the global `phiE` from this
  domain, its owner, through the separate verification hook
  `bindVerificationPhiE`, for the manufactured initial values.

- Exposes `phiE` to `torsoECG`-class ECG solvers for electrode sampling.

- Rejects a start-time `phiE` file whose patch types differ from the ground
  and surface-current patches.

- Applies a bound verification model's `phiE` source to the global
  equation. Without a ground patch (pure Neumann) it reports the discrete
  imbalance of the equation, which the reference cell absorbs, at every
  solve; it projects nothing.

- Publishes the cell gradient used by the face corrections of the `phiE`
  operator as `phiEInterfaceGradient`, for a verification model that
  requests it (`requiresInterfaceGradient`).

- Writes `phiE`, `sigmaTotal`, and `VmGlobal` through the normal electro-model
  output path at OpenFOAM output times.

**`ecgSolver`** — abstract ECG solver base. Registered implementations selected by the `ecgSolver` key of an `ecgProperties` entry.

### `conductionSystemDomain/`

The Purkinje/His-bundle network. Advances activation on a graph or 1D cable, then provides activation timing to the PVJ coupler for injection into the myocardium.

**`conductionSystemDomain`** — concrete graph-topology conduction domain

- Inherits: `electroDomainInterface`, `networkCouplingEndpoint`

- Owns: `autoPtr<conductionSystemSolver>`, `conductionGraph`, ionic model state, PVJ metadata

- `conductionSystemSolver` — abstract 1D solver; registered implementations selected by `conductionSystemSolver` in the network entry of `conductionSystemProperties`, independently of the myocardium solver

---

## `myocardiumModels/`

Concrete reaction-diffusion implementations of `myocardiumSolver`.

| Class | Type name | PDE / method | Notes |
|---|---|---|---|
| `monodomainSolver` | `monodomainSolver` (`myocardiumModel monodomain`) | `∂Vm/∂t − ∇·(σᵢ∇Vm) = Iion` | Standard single-domain FVM |
| `bidomainSolver` | `bidomainSolver` (`myocardiumModel bidomain`) | Coupled `Vm` and `phiE` | Owns and solves its `phiE` without a bath; with a bath it owns none and reads the heart `phiE` that the bath domain owns and writes |

`singleCellSolver` is registered in the parent `electroModel` table as `singleCell` and bypasses the myocardium-domain factory. The factory, `myocardiumDomainInterface::New`, selects the domain from its run-time table by `myocardiumModel`: `eikonalMyocardiumDomain` (`eikonal`), `eikonalIonicMyocardiumDomain` (`eikonalIonic`), or a reaction-diffusion `myocardiumDomain` (`monodomain`, `bidomain`) whose kernel is `<myocardiumModel>Solver`. `myocardiumDomain` also implements `reactionDiffusionDomain`, the split reaction and diffusion steps a bath needs.

**Monodomain PDE:**

```

Cm * ∂Vm/∂t + Iion = ∇·(σ∇Vm)/χ + Istim

```

**Bidomain PDE system:**

```

Cm * ∂Vm/∂t + Iion = ∇·(σᵢ∇(Vm + φₑ))/χ + Istim
∇·(σᵢ∇Vm) + ∇·((σᵢ+σₑ)∇φₑ) = 0   [elliptic equation for φₑ]

```

---

## `ecgModels/`

Concrete implementations of `ecgSolver`.

| Class | Type name | Method | Notes |
|---|---|---|---|
| `pseudoECGSolver` | `pseudoECG` | Volume integral of `∇Vm · r̂ / r²` (`infiniteMediumLeadField`) | No body-conductor mesh required; requires `sigmaExtracellular` |
| `torsoECG` | `torsoECG` | The potential at electrodes in the torso: with `torsoCoupling bath`, cell-centre sampling of the unified `phiE`; with `torsoCoupling leadField`, the lead fields of `buildLeadFields` contracted with the heart source of `Vm` (`leadFieldECG`) | Requires the top-level `torso` block; state-provider routing handled by `electrophysicsSystemBuilder::configureECGDomains` |
| `eikonalECG` | `eikonalECG` | Template-voltage surrogate: reconstructs `Vm(x,t) = U(t - activationTime(x))` from endo/mid/epi single-cell templates, then integrates with `infiniteMediumLeadField` | For eikonal activation-time workflows; no reaction-diffusion solve per step. See [ecgModels/eikonalECG/README.md](ecgModels/eikonalECG/README.md) |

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
`eikonalECG` uses for Vm and `sequentialElectroMechanical` uses for the active
tension Cai.

---

## `conductionSystemModels/`

Concrete implementations of `conductionSystemSolver`.

| Class | Type name | Method |
|---|---|---|
| `monodomain1DSolver` | `monodomain1DSolver` | Implicit backward-Euler cable equation + ionic ODE [default] |
| `eikonalSolver1D` | `eikonalSolver1D` | Dijkstra shortest-path on graph — activation times only; single param `c0` [m/s] |
| `restitutionEikonalSolver1D` | `restitutionEikonalSolver1D` | Re-excitable activation solver. Per-node activation-interval logic with CV(DI) restitution; reports block, wavebreak, short-DI and minimum-DI diagnostics. A node re-activates when its activation interval reaches `apdNominal + minimumDI90`. `apdNominal` is a fixed duration subtracted from the activation interval, not a measured repolarization event and not an ERP; `minimumDI90` is the separately calibrated capture boundary and is deliberately independent of the CV table's lower endpoint. See [conductionSystemModels/README.md](conductionSystemModels/README.md) |

**Cable equation (per edge):**

```

Cm * dVm/dt + Iion = G * d²Vm/dx²  +  Istim
where G = conductance/length

```

`monodomain1DSolver` uses the Hines tree-elimination algorithm — O(n). Requires tree topology.

`eikonalSolver1D` runs Dijkstra's algorithm (a `std::priority_queue` min-heap) over
the graph, seeded simultaneously from every pre-activated node — root stimuli and
any tissue-observed PVJ activations — relaxing
`activationTime[neighbor] = min(current, activationTime[node] + edgeLength / c0)`
at each step.

---

## `electroCouplers/`

Transfers state between domains at each timestep. Runs between domain advances in the `electrophysicsSystem` step sequence.

| Class | Role |
|---|---|
| `electroDomainCouplingEndpoints.H` | Mix-in interfaces: `tissueCouplingEndpoint` (implemented by `myocardiumDomain`) and `networkCouplingEndpoint` (implemented by conduction system domains). Provide typed access to injection targets and activation sources. |
| `electroDomainCoupler.H/C` | Base class for all couplers. Named pair of domain references with `prepareSecondaryCoupling()` and `preparePrimaryCoupling()` hooks. |
| `pvjCoupler/pvjMapper.H/C` | Purkinje–Ventricular Junction topology mapper. Builds the spatial map between conduction-system terminal nodes and the nearest myocardium cells. |
| `pvjCoupler/pvjCoupler.H/C` | PVJ coupling-family base. Owns the shared PVJ mapper, coupling-mode parsing, and network endpoint binding. |
| `pvjCoupler/reactionDiffusion/reactionDiffusionPvjCoupler.H/C` | PVJ coupling with 1D-to-3D resistance model. Reads terminal `Vm`, converts it to volumetric current, and injects it explicitly into `myocardiumDomain::sourceField_` or, with `pvjCouplingScheme implicit`, puts each cell's own tissue-voltage term on the myocardium Vm matrix diagonal, with either tissue `solutionAlgorithm`. In `couplingMode bidirectional` the tissue receives the current the network solved, so the scheme is explicit there. |
| `pvjCoupler/eikonal/eikonalPvjCoupler.H/C` | PVJ coupling for activation-time models. Transfers Purkinje terminal activation times into the myocardium eikonal domain. |
| `pvjCoupler/eikonalMonodomain/eikonalMonodomainPvjCoupler.H/C` | Eikonal-network to monodomain-tissue PVJ coupling. Anterograde transfer drives the junction current from a voltage template, with the same `pvjCouplingScheme` choice as `reactionDiffusionPvjCoupler`; under `couplingMode bidirectional` it additionally gathers myocardial activation times back onto the network terminals (retrograde 3D-to-1D). `eikonalPvjCoupler` implements the same retrograde gather; the difference here is the anterograde side, which uses a voltage template into a monodomain tissue solver. |

Bath/extracellular-potential coupling is **not** a coupler class. `extracellularPotentialDomain` (an `electroStateDomain` under `electroDomains/extracellularPotentialDomain/`) owns the global `phiE` solve and binds a restricted view of it directly into the bidomain myocardium solver.

**PVJ coupling equation** (`reactionDiffusionPvjCoupler`), junction `i` at network node `k`:

```

<Vm_3D>_i = sum_c w_c V_c Vm_c / V_s,i     V_s,i = sum_c w_c V_c over cells within pvjRadius [m³]
I_pvj,i   = (Vm_1D,k − <Vm_3D>_i) / R_i    [A], R_i = rPvj or pvjResistances [Ω]
tissue source_c  += w_c I_pvj,i / V_s,i    [A/m³]
network source_k -= I_pvj,i / (π ρ² L_k)   [A/m³], bidirectional mode only

```

`w_c` is the `pvjKernel` weight, `ρ` is `purkinjeFibreRadius` (default 20 µm, the order of a Purkinje cell's radius) and `L_k` is half the length of
the edges meeting at node `k`. In bidirectional mode the network takes `Vm_1D,k` at the new time
level on its tree-solver diagonal against the tissue average before the tissue solve, and the
tissue receives that same current whatever `pvjCouplingScheme` says, so the network node loses
exactly the charge the tissue gains every step by construction. In unidirectional mode the network does not respond, and `pvjCouplingScheme
implicit` gives cell `c` the term `w_c (Vm_1D,k − Vm_c) / (R_i V_s,i)` with its own new `Vm_c` on the
myocardium Vm matrix diagonal.

`pvjMapper` spatial algorithm: for each PVJ location, find all 3D cells within `pvjRadius`, gather tissue `Vm` as a volume-weighted average, then scatter coupling current back to those cells.

---

## Runtime selection configuration

```cpp
// constant/electroProperties
electroModel        electrophysiology;
torsoCoupling       none;
conductionSystem    yes;
ecg                 no;

// constant/myocardiumProperties
myocardiumModel     monodomain;
// ...

// constant/ionicProperties
ionicModel  BuenoOrovio;
// ...

// constant/conductionSystemProperties
purkinjeNetwork
{
    conductionSystemDomain  purkinjeGraphModel;
    conductionSystemSolver  monodomain1DSolver;  // default; or: eikonalSolver1D | restitutionEikonalSolver1D
    // ...
    ionic
    {
        ionicModel  BuenoOrovio;
        // ...
    }
    coupling
    {
        type  reactionDiffusionPvjCoupler;
        // ...
    }
}
```

---

## Timestep data flow

```
┌───────────────────────────────────────────────────────────────┐
│                    electrophysicsSystem                        │
│                                                               │
│  1. conductionSystemDomain.advance(t0, dt)                    │
│         → activates terminal nodes of Purkinje graph          │
│                                                               │
│  2. reactionDiffusionPvjCoupler.preparePrimaryCoupling(t0, dt)│
│         → injects current into myocardium sourceField_        │
│                                                               │
│  3. myocardiumDomain.advance(t0, dt)                          │
│       ├─ ionicModel.computeIonicCurrent()  [per cell, ODE]    │
│       ├─ myocardiumSolver.solveDiffusion*() [Vm PDE, FVM]     │
│       └─ phiE solve (bidomain only)                           │
│                                                               │
│  4. ecgDomain.advance(t0, dt)                                 │
│       └─ ecgSolver.solve()  [reads Vm from myocardium]        │
│                                                               │
│  5. write() / end() on all domains and couplers               │
└───────────────────────────────────────────────────────────────┘

```

## Domain field ownership

| Domain | Fields owned |
|---|---|
| `myocardiumDomain` | `Vm_`, `Iion_`, `activationTime_`, `sourceField_`; its bidomain kernel owns local `phiE` and can synchronize it from the bath domain |
| `conductionSystemDomain` | `Vm1D_`, `Iion1D_`, `activationTime_` (per node), `terminalCurrent_`, `terminalSource_`, the junction conductances and tissue voltages it solves against |
| `eikonalMyocardiumDomain` | `activationTime_` only — no ionic state |
| `ecgDomain` | electrode config, ECG output — reads Vm from myocardium via `electroStateProvider` |
| `extracellularPotentialDomain` | global `phiE`, `sigmaTotal`, and scattered `VmGlobal` |

---

## Inheritance summary

```

electroDomainInterface
    ├── myocardiumDomainInterface + electroStateProvider + tissueCouplingEndpoint
    │     ├── myocardiumDomain (+ reactionDiffusionDomain, electroVolumeFieldDomain)
    │     └── eikonalMyocardiumDomain
    │           └── eikonalIonicMyocardiumDomain
    ├── ecgDomain + electroStateProvider
    ├── electroStateDomain + electroStateProvider
    │     └── extracellularPotentialDomain
    └── conductionSystemDomain + networkCouplingEndpoint

myocardiumSolver
    ├── monodomainSolver
    └── bidomainSolver        (owns phiE without a bath; reads the bath's heart phiE with one)

electroStateProvider
    ← implemented by: myocardiumDomain, ecgDomain, extracellularPotentialDomain
                       (via electroStateDomain)
    ← consumed by:    electrophysicsSystemBuilder (ECG domains read
                       myocardium state through this interface)

ElectromechanicalSignalProvider  (from couplingModels/)
    ← implemented by: ionicModel
    ← exposed by:     electroModel::provider() → myocardium → ionicModel

```

## Source boundaries

This directory is hand-maintained project code and is listed explicitly in
`Make/files`. It consumes `ionicModels`, `genericWriter`, and the selected
`physicsModel` interface. Generated ionic equation headers live under
`src/ionicModels`, not here. `modules/solids4foam` is external submodule
content; compatibility adaptations belong in cardiacFoam or its owned
lightweight `modules/physicsModel` layer.
