# idealizedTorso: bath bidomain

## What it does

The bidomain idealized ventricles inside the idealized torso, coupled two-way
(`torsoCoupling bath`): one `phiE` over the heart and the torso, solved with
`Vm` every step; the nine body-surface potentials are `phiE` of the electrode
cells. The torso `phiERefPoint` pins the global `phiE`.

The geometry, the model, the wall rule, the options and the cost are
described in [`../README.md`](../README.md). It runs in either build mode
(lightweight or with solids4foam).

## Regression

None. Its heart-bath interface is checked by
`manufacturedSolutions/bathBidomain/slab`.

## Execution

```bash
./Allrun parallel                      # sealed wall, 0.6 s
./Allrun stock parallel -endTime 0.02
./Allclean
```
