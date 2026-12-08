# electroModels/core

The brain of the electrophysiology: it builds the system of domains a case needs and advances it each timestep.

## What's available

- `electroModel`: the top-level electrophysiology model that the solver advances.
- `electrophysiologyModel`: the tissue model, available as `monodomainSolver`, `bidomainSolver` and `eikonalSolver`.
- `electrophysicsSystem`: holds the domains and couplers; `electrophysicsSystemBuilder` creates them.
- `staggeredElectrophysicsAdvanceScheme`: the advance scheme. It advances each domain in turn, with the couplers in between.
- The interfaces the domains implement: `electroDomainInterface`, `electroStateProvider`, `electroStateDomain`, `electroVolumeFieldDomain`.
- The abstract verifier bases, which the concrete verifiers in [src/verificationModels](../../verificationModels/README.md) inherit from.
- `electroDictionaries`: the single reader of the electro dictionaries of a case, in the `constant` directory of the electro mesh (`constant/`, or `constant/<electroRegion>/` in electromechanics). It reads `electroProperties` first and, from its required keys, decides which other files must and must not exist:

  | File | Holds | Present |
  |---|---|---|
  | `electroProperties` | `myocardiumSolver`; for tissue solvers `torsoCoupling none \| bath \| leadField`, `conductionSystem`, `ecg`; for `singleCellSolver` `activeTension` | always |
  | `myocardiumProperties` | the keys of the myocardium solver: tissue (conductivity, `chi`, `cm`, cell zone, wall, algorithm, stimulus, eikonal keys and the eikonal `ionicHeterogeneity`, verifier, advance scheme), or the single-cell pacing protocol and writing | always |
  | `ionicProperties` | the myocardium's cell model | `singleCellSolver`, `monodomainSolver`, `bidomainSolver` |
  | `conductionSystemProperties` | one entry per conduction network, with its cell model in `ionic { }` and its coupling to the myocardium in `coupling { }` | `conductionSystem yes` |
  | `torsoProperties` | the torso conductor | `torsoCoupling bath` or `leadField` |
  | `ecgProperties` | one entry per ECG domain, and the shared `electrodePositions` | `ecg yes` |
  | `activeTensionProperties` | the single-cell active-tension model, in the case's `constant/` | `activeTension yes` |

  A declared file that does not exist, and a file that exists without being declared, are fatal. Domains and models are handed these dictionaries and open no file. At the end of a tissue run each file read is written as `<file>.withDefaultValues`.
- `electroDictionaryKeys`: the keywords each of these files accepts, by the selected model: `myocardiumProperties` by `myocardiumSolver`, a network entry by its `conductionSystemSolver` (an `ionic` block only for `monodomain1DSolver`), its `coupling` by its `electroDomainCoupler`, an ECG entry by its `ecgSolver`. A misspelt or unknown keyword stops the run and the error names the closest valid one; a keyword that another model reads is reported with that model, and one that another file accepts with the file it belongs in. The Gi and Ge of a `monodomainSolver` heart are accepted only with `torsoCoupling leadField`, `bathPredictorCorrector` only with `torsoCoupling bath`, and the `phiERefPoint` of `torsoProperties` only without `groundPatches`. Keywords starting with `_` are case variables for `$` substitution and `#ifeq`, and are always accepted.

## Folders

```text
core/
├── system/                  # electrophysicsSystem and its builder
├── advanceSchemes/          # the staggered advance scheme
├── electrophysiologyModel/  # the tissue model
├── verificationModels/      # abstract verifier bases
└── *.H                      # the top-level model and the domain interfaces
```

**Deep dive:** [ARCHITECTURE.md](ARCHITECTURE.md) explains how the core is built inside.
