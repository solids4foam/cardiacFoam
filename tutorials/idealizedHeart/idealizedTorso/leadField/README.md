# idealizedTorso: lead-field ECG

## What it does

The bidomain idealized ventricles inside the idealized torso, heart-only
(`torsoCoupling leadField`): the torso does not feed back, and the nine
body-surface potentials come from lead fields of the heart-torso conductor,
built by `buildLeadFields` before each run and applied to the heart source of
`Vm` every step.

The geometry, the model, the wall rule, the options and the cost are
described in [`../README.md`](../README.md). Needs cardiacFoam built with
solids4foam and PETSc.

## Regression

Tier: `full`, markers `needs-solids4foam` and `no-smoke` (not in `Alltest`: its
lead fields take minutes to build). `regression/regressionTest.sh` runs
`./Allrun sealed parallel -endTime 0.03 -laplacian limited` and compares
`regression/idealizedTorso.reference`.

## Execution

```bash
./Allrun parallel                      # sealed wall, 0.6 s
./Allrun stock parallel -endTime 0.02
./Allclean
```
