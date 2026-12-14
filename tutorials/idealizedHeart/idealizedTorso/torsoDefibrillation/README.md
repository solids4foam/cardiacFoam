# idealizedTorso: defibrillation during re-entry

## What it does

A biphasic shock applied to the bidomain idealized ventricles during
re-entry, inside the idealized torso, coupled two-way (`torsoCoupling bath`).
The case restarts at 1.4 s from a stored re-entry state,
`../../mesh/heartTorsoReentry` (Git LFS), and passes a current from a pad on
the chest (`padAnterior`) to a grounded pad on the back (`padPosterior`): `+I`
from 1.41 to 1.415 s, then `-I/2` to 1.42 s, with `I` = 10 A by default.

The geometry, the model, the pads, the re-entry state, the options and the
cost are described in [`../README.md`](../README.md). It runs in either build
mode (lightweight or with solids4foam).

## Regression

Tier: `full`. `regression/regressionTest.sh` runs `./Allrun parallel` (1.4 to
1.43 s, 4 ranks) and compares `regression/torsoDefibrillation.reference`: the
potential of `padAnterior` at the end of each phase of the pulse, the highest
and lowest `Vm` of the myocardium during the pulse, and the highest `Vm` 10 ms
after it.

## Execution

```bash
./Allrun parallel                      # 10 A, to 1.43 s
./Allrun parallel -current 5 -endTime 1.9
./Allclean
```
