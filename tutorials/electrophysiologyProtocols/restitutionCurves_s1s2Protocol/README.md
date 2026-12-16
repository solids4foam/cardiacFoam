# restitutionCurves_s1s2Protocol tutorial architecture

## What it does

Runs single-cell S1-S2 pacing (`electroModel singleCell`, one integration
point) to
generate action-potential restitution curves. The committed case paces a
Bueno-Orovio epicardial cell ten times at a 2000 ms cycle length, follows
with two S2 stimuli at 250 ms, integrates with the Euler ODE solver, and writes
the Vm trace after 16 s to `postProcessing/`; the
`tworldS1S2Restitution` study sweeps the S2 interval for TWorld.

- **Exercises:** `electroModel singleCell` with the S2 pulses of
  `singleCellStimulus` (`stim_period_S2`, `nstim2`), which no other case
  sets, and the Euler ODE integrator, which no other regression uses.
- **Use it for:** APD and restitution curves of an ionic model across S2
  intervals (`setup/postProcessing_restCurves.py`), before the model is used
  in tissue.

## Regression

Tier: `regression` (`Alltest-regression`).

`regression/regressionTest.sh` runs the tutorial as it is (serial, about
10 s) and checks `Vm` of
`postProcessing/BuenoOrovio_epicardialCells_S1_2000_S2_250.txt` at four
times (`regression/restitutionCurves_s1s2Protocol.reference`, 4 rows,
tolerance 5e-3 mV, values frozen from an earlier run). The first S2 stimulus,
250 ms after the last S1 beat, falls in its refractory tail and does not
capture; the second does. The rows sample the tail of the last S1 beat
(18.25 s), the blocked S2 (18.3 s), and the plateau and repolarisation of the
captured S2 beat (18.6 s, 18.7 s). Run it alone with:

```bash
./regression/regressionTest.sh
```

## Folder structure

```text
tutorials/electrophysiologyProtocols/restitutionCurves_s1s2Protocol/
├── constant/
│   ├── electroProperties
│   ├── ionicProperties
│   ├── physicsProperties
│   └── sweepCurrents
├── system/
│   ├── blockMeshDict
│   ├── controlDict
│   ├── fvSchemes
│   └── fvSolution
├── setup/
│   ├── postProcessing_restCurves.py
│   ├── table_summary.py
│   ├── animate_trace.py
│   └── studies/
│       └── tworldS1S2Restitution/
├── regression/
│   ├── regressionTest.sh
│   └── restitutionCurves_s1s2Protocol.reference
├── plotVoltage
├── Allrun
├── Allclean
└── README.md
```

## Key dictionary scope

`constant/electroProperties` (the model and the pacing protocol):

```cpp
electroModel        singleCell;
activeTension       no;

singleCellStimulus
{
    stim_period_S1 ...;
    nstim1 ...;
    stim_period_S2 ...;
    nstim2 ...;
}
```

`constant/ionicProperties` (the cell model):

```cpp
ionicModel ...;
tissue ...;
```

To run another cell model, set `ionicModel` and `tissue` in
`constant/ionicProperties` and a `stim_amplitude` in `singleCellStimulus` that
excites that model: the committed `0.4` is for Bueno-Orovio.

## Run modes

```bash
./Allrun
```

`setup/studies/tworldS1S2Restitution/sweep.json` is this tutorial's study:
TWorld epicardial cells, S1 at 1000 ms for 10 beats, then S2 from 1500 ms down
to 250 ms (19 cases). It changes only the S1-S2 protocol, `stim_period_S1`,
`nstim1`, `stim_period_S2` and `nstim2` of `singleCellStimulus`
(`s1_interval_ms`, `n_s1`, `s2_interval_ms` and `n_s2` in the file), with
`endTime` and `writeAfterTime`. The file sets no `stim_amplitude`, so each run
needs one that excites TWorld.

## Mesh

`system/blockMeshDict` is one hexahedron, as in `../singleCell`:
the single-cell model integrates one ionic cell whatever the mesh.
