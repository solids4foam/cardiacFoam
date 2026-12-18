# eikonalToionicWave

Writes the voltage wave of a steady eikonal run as OpenFOAM time directories, so
the propagation can be watched in ParaView after the run.

An eikonal run ends with one activation time τ per cell. A cell activated at τ
follows the action-potential template of its region at `t - τ`. The utility
reads the converged `activationTime`, builds the templates from the
`personalizedTemplates` of an ECG domain in `constant/ecgProperties` (the ones
`eikonalECG` uses, from the same ionic models and the `ionicHeterogeneity` of
`constant/myocardiumProperties`), and writes `Vm` and `Cai` at `tStart`,
`tStart + dt`, `tStart + 2 dt`, ... With `-activeTension` it also writes the
active tension `Ta`.

## Usage

```bash
# Every 1 ms from 0 to the end of the ECG sampling window
eikonalToionicWave -case <caseDir> -dt 1e-3

# Only one block of the templates' ionicModels, between 0.1 s and 0.3 s
eikonalToionicWave -case <caseDir> -dt 1e-3 -ionicModel ventricles -tStart 0.1 -tEnd 0.3

# Also the active tension, from the Land model driven by the templates' Cai
eikonalToionicWave -case <caseDir> -dt 5e-3 -activeTension LandNiedererTWorld
```

Run it in a case that has a converged `activationTime`, by default in its latest
time directory.

## Output

The series goes to `<case>/wave`, a case of its own whose mesh is a link to the
case's mesh: `wave/<t>/Vm`, `wave/<t>/Cai`, and `wave/wave.foam`. The solver's
time directories hold the pseudo-time of the steady solve and are not touched.
Open `wave/wave.foam` in ParaView; the time slider runs through the written
times. Other tools read it the same way, for example
`foamToVTK -case <caseDir>/wave`.

ParaView's OpenFOAM reader leaves out the `0` directory. To see the frame at
`t = 0`, untick "Skip Zero Time" and tick "List timesteps according to
controlDict" in the reader's properties, or start at a `-tStart` above 0.

`Vm` is in V, `Cai` in mM and `Ta` in Pa. Cells that no chosen template covers,
which is every cell of the other blocks with `-ionicModel`, are NaN.

The utility names each template after its block and region, such as
`left.mCells`, or after its block or region alone, and prints the templates in
use. A template with no cells, such as a region whose range of the heterogeneity
field no cell falls in, is listed and left out.

A time directory holds one field per file, so the series is as large as
`nCells x fields x times x 8 bytes` (12 in ascii), plus at least one 4 kB
file-system block per file: on 2.1 million cells, 1 ms frames over 0.8 s are
about 27 GB. The utility prints this estimate first and stops when the files
would take more than 90 % of the free space. Existing time directories in the
output folder stop the run unless `-overwrite` is given.

## Active tension

`-activeTension <model>` adds `Ta`, the active tension in Pa. The model is any
`activeTensionModel` of `src/activeTensionModels`, for example
`LandNiedererTWorld`. It runs once per template, isometric (stretch 1), driven
by the template's `Cai` (or `Vm` for a model that reads it), from the template's
resting state. `Ta` of a cell is that table at `t - τ`, weighted like `Vm` and
`Cai`.

This is the tension that the eikonal electromechanics
(`activeTensionSignal templates` in the electromechanical properties) gives a
cell before the solid stretches it. The model has no stretch feedback here: in a
run with the solid, the fibre stretch and its rate change `Ta`. The model's
output in kPa is multiplied by `-TaScale` (default 1e3, the electromechanics
default). The model keeps its default constants and runs RKF45 with
`absTol 1e-8` and `relTol 1e-6`; `-TaDt` is the largest step of the integration.
Every region uses the same model, so the atria take it with their own `Cai`.

The utility prints, per template, the peak `Ta` and its time after the upstroke.

## Time step

The utility compares `-dt` with each template: its sample step, and the time its
upstroke takes from 10 % to 90 % of the rise, with how many time steps that is.
It warns when `-dt` is below the sample step, which adds no detail because the
template is linear between its samples, and when `-dt` is longer than the
upstroke, because a cell then goes from rest to the plateau between two frames
and the front shows as a band as wide as it travels in `-dt`.

## Options

| Option | Default | Description |
|---|---|---|
| `-dt <s>` | required | Output interval |
| `-tStart <s>` | `0` | First time |
| `-tEnd <s>` | `sampling.end` of the ECG domain, else the latest activation plus the template `duration` | Last time |
| `-time <t>` | latest | Time directory holding `activationTime`; with a range, its last time |
| `-ecgDomain <name>` | first with `personalizedTemplates` | ECG domain whose templates are used |
| `-ionicModel <name>` | all blocks | One block of the templates' `ionicModels` |
| `-fields '(Vm Cai)'` | `(Vm Cai)`, with `-activeTension` `(Vm Cai Ta)` | Fields to write, from `Vm`, `Cai` and `Ta` |
| `-activeTension <model>` | off | Also write `Ta` from this `activeTensionModel` |
| `-TaScale <factor>` | `1e3` | Model units (kPa) to Pa |
| `-TaDt <s>` | `1e-5` | Largest step of the active tension model |
| `-output <dir>` | `wave` | Output case, relative to the case |
| `-ascii` | off | Write ascii instead of binary |
| `-overwrite` | off | Remove the time directories the output folder holds |

## Notes

- Serial only, on a reconstructed case.
- The case declares `ecg yes` in `constant/electroProperties`, and the ECG
  domain in `constant/ecgProperties` needs `personalizedTemplates`; the compiled
  endocardial, mid-myocardial and epicardial templates of `eikonalECG` are not
  used.
- The templates hold `Vm` and `Cai`; `Ta` comes from the active tension model
  run on them.
- A phenomenological ionic model without `Cai`, such as `BuenoOrovio` or
  `AlievPanfilov`, gives `Vm` only. `Cai` and `Ta` stop the utility when a
  chosen template has no `Cai`; the message names each such template and its
  model. Write `-fields '(Vm)'`, or choose a block whose model has `Cai` with
  `-ionicModel`. `Ta` for these models, from a `Vm`-driven model such as
  `NashPanfilov`, is not supported.
- A cell with a negative `activationTime` stays at the first sample of its
  template.
