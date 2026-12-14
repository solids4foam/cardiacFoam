# idealizedTorso/shockFromReentry

A biphasic shock applied to the idealized ventricles during re-entry, inside
the idealized torso. The run restarts from a re-entry state at 1.4 s and
solves the bath bidomain: one `phiE` over the heart and the torso, with `Vm`,
every step. A current enters through an anterior pad on the chest and leaves
through a grounded posterior pad.

| | |
|---|---|
| Geometry | `../../mesh/heartTorso` (as `../`), with `padAnterior` and `padPosterior` cut from `torsoSurface` by `system/topoSetDict` and `system/createPatchDict` (spheres of 50 mm radius on the chest and the back) |
| Myocardium | bidomain, ten Tusscher (`TNNPcompactBatched`), sealed wall |
| Conduction system | Purkinje cable network, resistive junctions |
| Start | `../../mesh/heartTorsoReentry` (Git LFS), the state at 1.4 s: `Vm`, `phiE` and the other solved fields, the heart conductivities, the ionic state of the myocardium and of the network |
| Shock | `+I` from 1.41 to 1.415 s, then `-I/2` to 1.42 s, through `padAnterior` (default `I` = 10 A) |
| End | 1.43 s, 10 ms after the pulse |

```bash
./Allrun parallel                 # 4 ranks (system/decomposeParDict)
./Allrun parallel -current 5      # another amplitude
./Allrun parallel -endTime 1.9    # follow the ventricles for 0.5 s after the shock
```

`Allrun` builds the start time from the static fields of the mesh (fibres,
torso regions) and lays the re-entry state over them, with the heart
conductivity tensors of the run that wrote it (those of
[`../constant/heartConductivity`](../constant/heartConductivity)). In
parallel it decomposes that time and moves the ionic state of the myocardium,
one row per cell of the `myocardium` zone, to the processors with
`redistributeRestartState -decompose`. The network's state is read from the
case root on any number of ranks.

The functions of `system/controlDict` write, every step, the highest and lowest
`Vm` of the myocardium and the mean `phiE` of `padAnterior`. The body-surface
ECG is in `postProcessing/torsoECG.dat`.

## The re-entry state

The state was made with this solver on the same mesh: a beat from the Purkinje
root, a premature stimulus that starts re-entry in the monodomain, and the
monodomain state at 1.4 s carried to the heart and torso. In it, 23% of the
myocardial cells are above -40 mV.

## Electroporation

Not included. With a pore current in the cell model, the voltages reached
during the pulse (here above 400 mV) are limited. It becomes an option of this
case once that model is in the solver and checked on this run.

## Regression

Tier: `full`. `regression/regressionTest.sh` runs `./Allrun parallel` to
1.43 s (1500 steps on 4 ranks) and compares `regression/shockFromReentry.reference`:
the pad potential at the end of each phase of the pulse (it follows the
prescribed current, the second about minus half of the first), the highest
and lowest `Vm` during the pulse, and the highest `Vm` 10 ms after it, back in
the action-potential range.

The reference values are provisional: they come from the original run of the
case, made with an earlier build, and are replaced by the first run of this
version.

```bash
./regression/regressionTest.sh
```
