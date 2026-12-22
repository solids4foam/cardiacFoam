# verificationModels

Built-in verification: verifiers that compare a run with a manufactured solution and report the error. They are runtime-selected like every other model, so verification runs in the normal solver.

## What's available

| Folder | Verifiers |
|---|---|
| `monodomainVerification/` | `manufacturedFDAMonodomainVerifier`, `manufacturedGraphVerifier`, `manufacturedAnisotropicMonodomainVerifier`, `manufacturedShellMonodomainVerifier` |
| `bidomainVerification/` | `manufacturedFDABidomainVerifier`, `manufacturedShellBidomainVerifier` |
| `bathBidomainVerification/` | `manufacturedFDABathBidomainVerifier`, `manufacturedShellBathBidomainVerifier` |
| `eikonalVerification/` | `manufacturedEikonalVerifier`, `manufacturedShellEikonalVerifier`, `manufacturedRadialEikonalVerifier` |
| `ecgVerification/` | `manufacturedPseudoECGVerifier`, `manufacturedEikonalECGVerifier`, `manufacturedLeadFieldECGVerifier`, `manufacturedShellLeadFieldECGVerifier` |
| `coupledVerification/` | `coupled1D3DMonodomainVerifier` |
| `electromechanicsVerification/` | `manufacturedElectromechanicsVerifier` |

Cases that run them are in [tutorials/manufacturedSolutions](../../tutorials/manufacturedSolutions/README.md). The `manufactured*Reference.H` headers are generated from the sympy generators of the [cardiac-mms](https://github.com/svcHeidi/cardiac-mms/blob/v1/README.md) repository; edit the generator, not the header ([overview](../../docs/manufactured-solutions.md)).

**Deep dive:** [ARCHITECTURE.md](ARCHITECTURE.md) explains how this library is built inside.

## What this does not own

- The abstract verifier bases. They live in `electroModels/core/verificationModels`, which is why this library builds after `electroModels`.
- The manufactured cell models: [ionicModels](../ionicModels/README.md).
