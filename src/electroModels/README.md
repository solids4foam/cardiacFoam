# electroModels

The electrophysiology part of the core: the core itself, the domains it builds (myocardium, Purkinje network, ECG, bath), their solvers, and the couplers between them. The top-level model, `electroModel`, is what the solver advances.

## What's available

| Piece | Names |
|---|---|
| Tissue model | `electrophysiologyModel` (`electroModel electrophysiology`), with `myocardiumModel monodomain`, `bidomain` or `eikonal` (kernels `monodomainSolver`, `bidomainSolver`; domain `eikonalMyocardiumDomain`) |
| Single cell | `singleCellSolver` (`electroModel singleCell`) |
| Purkinje solvers | `monodomain1DSolver`, `eikonalSolver1D`, `restitutionEikonalSolver1D` |
| ECG models | `pseudoECG` (class `pseudoECGSolver`), `torsoECG` (sampling the bath, or lead fields: `leadFieldECG`), `eikonalECG` |
| Bath | `extracellularPotentialDomain`: a global `phiE` over heart and bath |
| Purkinje–muscle junction couplers | `eikonalPvjCoupler`, `eikonalMonodomainPvjCoupler`, `reactionDiffusionPvjCoupler` |
| Advance scheme | `staggeredElectrophysicsAdvanceScheme` |

## Folders

| Folder | What it holds |
|---|---|
| [core/](core/README.md) | builds the system of domains and advances it |
| [electroDomains/](electroDomains/README.md) | the domains: myocardium, Purkinje, ECG, bath |
| [myocardiumModels/](myocardiumModels/README.md) | the tissue solvers and the single-cell solver |
| [conductionSystemModels/](conductionSystemModels/README.md) | the Purkinje solvers |
| [ecgModels/](ecgModels/README.md) | the ECG models |
| [electroCouplers/](electroCouplers/README.md) | the couplers between domains |

**Deep dive:** [ARCHITECTURE.md](./ARCHITECTURE.md) and [core/ARCHITECTURE.md](./core/ARCHITECTURE.md) explain how this library is built inside.

## solids4foam terms

| Term here | Nearest solids4foam term |
|---|---|
| model | `solidModel`, `fluidModel`, `fluidSolidInterface` |
| properties file (holds its settings directly, with no `<name>Coeffs` sub-dictionaries) | `<solidModel>Coeffs`, for example `kirchhoffPlateCoeffs` |
| domain | the solid or fluid region of a `fluidSolidInterface` |
| solver (kernel) | the discretisation inside a `solidModel` (no separate selector) |
| ionic model | mechanical law (the `type` of an entry in the `mechanical` list of `mechanicalProperties`) |
| coupler | the interface coupling of `fluidSolidInterface` (with `interfaceToInterfaceMapping`) |
| advance scheme | the coupling algorithm of a `fluidSolidInterface`: closest is the single-pass `weakCoupling`; `fixedRelaxation`, `Aitken` and `IQNILS` iterate to strong coupling. In solids4foam this choice is the `fluidSolidInterface` type itself, not a separate selector |

In solids4foam the key that selects the model is named after the model family
(`solidModel kirchhoffPlate;`). Here `electroModel electrophysiology` selects
one spatial model for every tissue case, and `myocardiumModel <name>` in
`myocardiumProperties` selects its myocardium: `monodomain` and `bidomain` name
a kernel (`monodomainSolver`, `bidomainSolver`), and `eikonal` has no kernel. A
solids4foam `solidModel` is one class per method; here one model assembles
several domains, each of which selects its own solver. A model is selected in
`constant/physicsProperties` (`type electroModel;` or
`type electroMechanicalModel;`).

## What this does not own

- The cell models: [ionicModels](../ionicModels/README.md).
- The concrete verifiers: [verificationModels](../verificationModels/README.md). Their abstract bases are here, in `core/verificationModels/`.
- Mechanics: [electroMechanicalModels](../electroMechanicalModels/README.md).
- The `Vm`/`Cai` contract: [couplingModels](../couplingModels/README.md).
