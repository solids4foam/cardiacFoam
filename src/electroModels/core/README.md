# electroModels/core

The brain of the electrophysiology: it builds the system of domains a case needs and advances it each timestep.

## What's available

- `electroModel`: the top-level electrophysiology model that the solver advances.
- `electrophysiologyModel`: the tissue model, selected with `electroModel electrophysiology`. Its myocardium is monodomain, bidomain or eikonal, by the `myocardiumModel` of `myocardiumProperties`. `singleCellSolver`, selected with `electroModel singleCell`, is in [myocardiumModels](../myocardiumModels/README.md).
- `electrophysicsSystem`: holds the domains and couplers; `electrophysicsSystemBuilder` creates them.
- `staggeredElectrophysicsAdvanceScheme`: the advance scheme. It advances each domain in turn, with the couplers in between.
- The interfaces the domains implement: `electroDomainInterface`, `electroStateProvider`, `electroStateDomain`, `electroVolumeFieldDomain`.
- `cellModelAssembly`: `mount` builds one cell system from a list of
  models, each seen through `cellComponent`
  ([cellOdeModels](../../cellOdeModels/README.md)).
- `cellReaction`: the ionic model of a domain and an optional active-tension
  model, advanced together with the domain's voltage, or each cell's
  activation time, and the fibre stretch. The myocardium's reaction step,
  the eikonal-ionic domain, the single-cell solver and tissue pre-pacing
  hold one. A composite ionic model mounts one system per member, against
  the members' points of the mesh-order tension model. Every member is
  validated on every rank, also when its region is empty there. `report` is
  collective: every rank calls it. `bind` communicates nothing, so a rank may
  bind a cell of its own (pre-pacing).
- The abstract verifier bases, which the concrete verifiers in [src/verificationModels](../../verificationModels/README.md) inherit from.
- `electroDictionaries`: the single reader of the electro dictionaries of a case, in the `constant` directory of the electro mesh (`constant/`, or `constant/<electroRegion>/` in electromechanics). It reads `electroProperties` first and, from its entries, decides which other files it reads:

  | File | Holds | Read |
  |---|---|---|
  | `electroProperties` | `electroModel electrophysiology \| singleCell`; for `electrophysiology` `torsoCoupling none \| bath \| leadField`, `conductionSystem`, `ecg`; for `singleCell` `activeTension`, the pacing protocol `singleCellStimulus { }`, `writeAfterTime` and `writeFrequency` | always |
  | `myocardiumProperties` | `myocardiumModel monodomain \| bidomain \| eikonal` and the keys of that model (conductivity, `chi`, `cm`, cell zone, wall, algorithm, stimulus, eikonal keys and the eikonal `ionicHeterogeneity`, verifier, advance scheme) | `electroModel electrophysiology` |
  | `ionicProperties` | the myocardium's cell model: one `ionicModel`, or an `ionicModels { }` block | `electroModel singleCell`; `myocardiumModel monodomain` and `bidomain` |
  | `conductionSystemProperties` | one entry per conduction network, with its cell model in `ionic { }` and its coupling to the myocardium in `coupling { }` | `conductionSystem yes` |
  | `torsoProperties` | the torso conductor | `torsoCoupling bath` or `leadField` |
  | `ecgProperties` | one entry per ECG domain, and the shared `electrodePositions` | `ecg yes` |
  | `activeTensionProperties` | the single-cell active-tension model, in the case's `constant/` | `electroModel singleCell` with `activeTension yes` |

  A declared file that does not exist stops the run with OpenFOAM's "cannot find file" error. A file whose switch is off, or that the selected model has no use for (`ionicProperties` beside `myocardiumModel eikonal`), is not read and is ignored when present. Domains and models are handed these dictionaries and open no file. At the end of a tissue run each file read is written as `<file>.withDefaultValues`.
- Reading entries: models read their entries with plain `get<T>` and run-time selection. A missing required entry stops the run with OpenFOAM's `Entry '<key>' not found` message, and an unknown keyword is ignored. An unknown selector value (`electroModel`, `myocardiumModel`, `ionicModel`, the coupler `type`, `ecgSolver`, `solutionAlgorithm`, `pvjKernel`) stops the run and names the valid ones; `dictionaryKeyCheck` ([genericWriter](../../genericWriter)) adds the closest valid value to the message of the enumerated ones.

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
