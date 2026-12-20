# genericWriter

All the output logic, shared by the ionic, active-tension and electro libraries: writing traces and time series, and reading stimuli. Model configuration, such as the ionic constant overrides, lives with the models.

## What's available

| File | What it does |
|---|---|
| `ionicModelIO` | ionic-model output: traces, field export, selected variables |
| `ionicVariableCompatibility` | matches variable names across models, for export and signal lookup |
| `stimulusIO` | reads and evaluates stimuli |
| `StimulusProtocolPOD.H` | a plain-data copy of a stimulus protocol, for batched and GPU ionic models |
| `activeTensionIO` | active-tension output |
| `ecgModelIO` | ECG output |
| `purkinjeModelIO` | Purkinje-network time series |
| `restartStateIO.H` | saves and restores internal model state as binary files in the time directory, for restarts: one file per processor, with one row per cell of the model's mesh (for a myocardium on a `cellZone`, one per cell of the zone), or one file in the case root for a conduction network (header-only) |
| `conductivityFieldIO` | resolves the conductivity used by the tissue solvers |
| `mappedCellFieldIO` | writes a cell field of a sub-mesh (such as the myocardium on a `cellZone`) on its support mesh, zero outside it |

## Folders

All files sit directly in `src/genericWriter/`.

## What this does not own

- The physics models themselves. This library only reads inputs and writes outputs for them.
