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

## Notes

**Stimulus pacing.** A protocol is an S1 train from `stim_start` with period
`stim_period_S1` (`nstim1` pulses), followed by `nstim2` S2 pulses at
multiples of `stim_period_S2` after the last S1. A time is gated by its
nearest pulse index, so that a pulse onset on a boundary is kept. Without a
`singleCellStimulus` dictionary there is no stimulus; an incomplete one is an
error. `StimulusProtocolPOD` exists because `stimulusIO.H` includes OpenFOAM
headers that device code cannot: `stimulusIO::toPOD` converts a protocol,
which a kernel takes by value, and `computeStimulusPOD` must be kept
identical to `stimulusIO::computeStimulus`.

**Variable names.** Matching ignores case and separators (`_`, `-`, space),
`AV_<name>` is the same algebraic as `<name>`, and `RATES_<state>` names a
rate. A model that exposes a single voltage-like state uses it as `Vm`.

**Pre-pacing settings.** `constant/prePacingProperties`:

```foam
tolerance               1e-3;    // default with tension, 1e-4 ionic only
absoluteTolerance       1e-10;
minBeats                10;
maxBeats                3000;
singleCellStimulus      { stim_start ...; stim_period_S1 ...; ... }
regions { endocardialCells { maxBeats 5000; } }
```

**Conductivity on coupled patches.** Coupled patches of a mapped conductivity
take the neighbour cell values (`decomposePar` writes owner values on
`processorCyclic` faces). A field is looked for in the time directories and in
`constant`; before OpenFOAM.com 2406 `findInstance` returns `constant` also
for a missing field, so the header is checked.

**Purkinje VTK output.** Each output time gives one legacy PolyData file
`purkinjeNetwork_<timeStepIndex>.vtk` (zero-padded index) with node positions,
edges as lines, `Vm` (V), `Iion`, the ionic fields and, for a network with an
ionic model, the volumetric source at the PVJ nodes. The `.vtk.series` file
gives ParaView (5.6 or later) the physical times.

## Folders

All files sit directly in `src/genericWriter/`.

## What this does not own

- The physics models themselves. This library only reads inputs and writes outputs for them.
