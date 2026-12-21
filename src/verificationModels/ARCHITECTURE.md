# verificationModels

`src/verificationModels` holds the concrete verifiers of six abstract,
runtime-selected base classes (seven source folders), plus the
manufactured/reference helpers they use.

## Library dependencies

Links `electroModels`, `numericsModels`, `genericWriter`, `ionicModels` and
the OpenFOAM `finiteVolume`, `meshTools`, `surfMesh` and `ODE` libraries. It
includes the headers of `couplingModels` and `cellOdeModels`. It is built
after `electroModels`.

## Directory layout

```text
src/verificationModels/
├── monodomainVerification/   # Monodomain and graph verifiers
├── bidomainVerification/     # Bidomain manufactured/reference verifiers
├── bathBidomainVerification/ # Bath-bidomain manufactured/reference verifiers
├── eikonalVerification/      # Eikonal manufactured/reference verifiers
├── ecgVerification/          # ECG verifiers and their shared lead-field base
├── electromechanicsVerification/ # Electromechanics verifiers
├── coupledVerification/      # Coupled domain verifiers
├── Make/
└── README.md
```

## Verifier families

Every abstract base is a runtime-selection root, constructed from dictionary
input. Five of the six live in `electroModels/core/verificationModels/`; only
`electromechanicalVerificationModel` is defined locally, in this library's own
`electromechanicsVerification/` folder.

| Abstract base | Defined in | Concrete verifiers |
|---|---|---|
| `electroVerificationModel` | `electroModels/core/verificationModels/` | `manufacturedFDAMonodomainVerifier`, `manufacturedAnisotropicMonodomainVerifier`, `manufacturedFDABidomainVerifier`, `manufacturedFDABathBidomainVerifier`, `manufacturedShellMonodomainVerifier`, `manufacturedShellBidomainVerifier`, `manufacturedShellBathBidomainVerifier` |
| `eikonalVerificationModel` | `electroModels/core/verificationModels/` | `manufacturedEikonalVerifier`, `manufacturedShellEikonalVerifier`, `manufacturedRadialEikonalVerifier` |
| `ecgVerificationModel` | `electroModels/core/verificationModels/` | `manufacturedPseudoECGVerifier`, `manufacturedEikonalECGVerifier`, `manufacturedLeadFieldECGVerifier` and `manufacturedShellLeadFieldECGVerifier` (both on the shared channels of `leadFieldECGVerifierBase`) |
| `couplingVerificationModel` | `electroModels/core/verificationModels/` | `coupled1D3DMonodomainVerifier` |
| `graphVerificationModel` | `electroModels/core/verificationModels/` | `manufacturedGraphVerifier` |
| `electromechanicalVerificationModel` | `verificationModels/electromechanicsVerification/` (local) | `manufacturedElectromechanicsVerifier` |

`electroVerificationModel` is the myocardium-side base: it provides
verification hooks that monodomain/bidomain spatial workflows call before or
after the main solve, and the hooks for the global extracellular-potential
equation: source and interface flux. A manufactured `phiE` source of a
pure-Neumann problem is made compatible on the mesh by its verifier; the
solvers project nothing. `ecgVerificationModel` is built around an upstream
`electroStateProvider`. `couplingVerificationModel` covers bidirectional or
unidirectional coupled workflows. `electromechanicalVerificationModel` adds
`configured(dict)`, reporting whether a verification block is present.

## Manufactured/reference helpers

Shared analytical helpers — exact/reference fields and formulas used by the
concrete verifiers — sit beside each family's verifiers: each family folder
holds a `manufactured*Reference.H` for its verifiers. The helpers that follow
no such pattern are `verificationUtils.H` (shared by all families),
`ecgVerification/ecgErrorStatistics.H`,
`ecgVerification/leadFieldECGVerifierBase` and
`coupledVerification/pvjContinuumReference`.

The ionic wrapper of a manufactured model (for example
`monodomainFDAManufactured` in `src/ionicModels`) and the verifier that checks
it (`manufacturedFDAMonodomainVerifier`) are separate classes in separate
libraries.

This library does not own the myocardium or ECG solvers. It provides the
verification-side models called from those workflows.
