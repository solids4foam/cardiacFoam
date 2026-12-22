# singleCell tutorial architecture

## What it does

Integrates one ionic model at a single integration point (0-D,
`electroModel singleCell`), with the membrane voltage solved inside the ionic ODE
system (`solveVmWithinODESolver` true). The committed case paces a TWorld
endocardial cell twice at a 1000 ms cycle length, integrates the
`LandNiedererTWorld` active tension, and writes Vm, `cai` and `AV_Ta` traces to
`postProcessing/` over 2 s.

- **Exercises:** `electroModel singleCell`, the TWorld ionic model with the RKF45
  integrator, the `LandNiedererTWorld` active-tension model and the
  single-cell trace writers. Only this case checks a calcium-handling ionic
  model and an active-tension model against reference values in
  `Alltest-regression`.
- **Use it for:** looking at one ionic model's action potential, calcium
  transient and active tension before using the model in tissue; ionic-model
  and tissue sweeps (`setup/sweep_ionic_model_tissue.json`).

## Regression

Tier: `regression` (`Alltest-regression`).

`regression/regressionTest.sh` runs `Allrun --batched` (serial, the committed
2 s run) and compares twelve values in `regression/singleCell.reference` with
frozen values from an earlier run: Vm and `cai` from
`TWorld_endocardialCells_S1_1000.txt`, and `AV_Ta` from
`TWorld_endocardialCells_S1_1000_Ta.txt`, each at 1.0 s and 1.5 s, within
absolute tolerances of 5e-3 (Vm, `AV_Ta`) and 5e-6 (`cai`).

`--batched` runs the cell a second time with the batched models
(`TWorldcompactBatched` and `LandNiedererTWorldBatched`, `RL1` on the CPU).
Its traces (`TWorldcompactBatched_endocardialCells_S1_1000*.txt`) are compared
with the same six scalar reference values and tolerances, so the batched
models must reproduce the scalar ones. Run it on its own from the case root:

```bash
./regression/regressionTest.sh
```

## Folder structure

```text
tutorials/electrophysiologyProtocols/singleCell/
├── constant/
│   ├── electroProperties
│   ├── ionicProperties
│   ├── activeTensionProperties
│   ├── physicsProperties
│   └── sweepCurrents
├── system/
│   ├── controlDict
│   ├── decomposeParDict
│   ├── fvSchemes
│   └── fvSolution
├── setup/
│   ├── singleCellinteractivePlots.py
│   ├── table_summary.py
│   └── sweep_ionic_model_tissue.json
├── regression/
│   ├── regressionTest.sh
│   └── singleCell.reference
├── plotSweep
├── plotVoltage
├── Allrun
├── Allclean
└── README.md
```

## Key dictionary scope

`constant/electroProperties` selects the model, declares the
active-tension dictionary and holds the pacing protocol and the writing
controls:

```cpp
electroModel        singleCell;
activeTension       yes;    // constant/activeTensionProperties

singleCellStimulus
{
    stim_start ...;
    stim_duration ...;
    stim_amplitude ...;
    stim_period_S1 ...;
    nstim1 ...;
    stim_period_S2 ...;
    nstim2 ...;
}

writeAfterTime ...;
writeFrequency ...;
```

`constant/ionicProperties` holds the cell model, its ODE settings and its
outputs:

```cpp
ionicModel ...;
tissue ...;

ODESolver { solver ...; maxSteps ...; }

outputVariables
{
    export (...);
    debug (...);
}
```

Choose the same execution mode for ionic and active-tension models. For
example, pair `TWorld` with `LandNiedererTWorld` or `TWorldcompactBatched`
with `LandNiedererTWorldBatched`. The two models advance together on the
CPU. Set `troponinFeedback yes;` in `constant/activeTensionProperties` to feed
Land binding back to T-World. By default Land receives trial calcium
and T-World uses its own isometric occupancy. Read mechanical state and
tension from the tension model. The native contraction states of
T-World do not drive any output: the batched model advances them as it
does alone, the scalar model keeps them at their initial or restarted
values.

Adaptive components share a solver method and can use different
tolerances. Batched fixed steps require a common substep count.
See [integration settings](../../../src/cellOdeModels/README.md#shared-stages).
The shared reaction writes both models at checkpoint times.

`constant/activeTensionProperties` holds the active-tension model, its ODE
settings and its outputs:

```cpp
activeTensionModel ...;

ODESolver { solver ...; maxSteps ...; }

outputVariables
{
    export (...);
}
```

## Outputs

The single-cell model writes traces to:

- `postProcessing/<ionicModel>_<tissue>_<stimulusSuffix>.txt`

`./Allrun --plot` also runs `plotVoltage` after the solve; `./plotVoltage` plots an existing run.

## Run modes

Manual:

```bash
./Allrun
./regression/regressionTest.sh
```

omnidriver-managed sweeps (this case IS the default -- omnidriver's `singleCell`
tutorial record points at this directory and stages a clone of it for every
case; nothing here is ever written in place):

```bash
omnidriver --plugin cardiacfoam describe --entry singleCell --cases-root <path to tutorials>
omnidriver --plugin cardiacfoam sweep-plan --spec setup/sweep_ionic_model_tissue.json --output-dir <scratch output dir>
omnidriver --plugin cardiacfoam sweep-run  --spec setup/sweep_ionic_model_tissue.json --output-dir <scratch output dir>
```

`setup/sweep_ionic_model_tissue.json` is this tutorial's own study, in omnidriver's
tutorial-record vocabulary: a study name is either a
literal `document:dotted.path` dictionary key
(`constant/ionicProperties:tissue`, set directly)
or this record's one allowed axis, `ionicModel` (a bare model name; derives
`constant/ionicProperties:ionicModel` and this model's catalogued single-cell
`stim_amplitude`). The study does not vary S2 pacing, so there is no
`s1s2Protocol`-style axis here; `stim_period_S1`
(`constant/electroProperties:singleCellStimulus.stim_period_S1`) and
`constant/ionicProperties:outputVariables.export` are set as direct keys.

## Notes on dictionary entries

`constant/ionicProperties` carries a model-neutral `export` list. No list is
valid for every ionic model: `listCellModelsVariables` shows that state names
differ per model (TWorld's voltage is `v`, Gaur's is `cell_v`) and so do the
`AV_*` currents (`AV_Ito_Ito` and `AV_J_SRCarel` exist in TWorld; `AV_ITo_ITo`
and `AV_Jrel` do not). Per-model lists belong in a study's `ionic_export`
override, not in the baseline.

`Vm` must be listed: it is not written unconditionally, so `export (cai)`
produces a trace with the header `time cai` and no `Vm` column, which fails
`regression/singleCell.reference`. `Vm` is the output name of the model's
voltage state (reported as `v` by `listCellModelsVariables`; only `RATES_v`
keeps the internal spelling in the dump), so a name absent from the model
inventory can still be a valid export. An empty `export ();` dumps every
variable (~513 columns).

`constant/sweepCurrents` prints the variables taken from each model's
dependency-map header; `listCurrentsOnly true;` is an optional mode that
prints only the available current names and exits.
