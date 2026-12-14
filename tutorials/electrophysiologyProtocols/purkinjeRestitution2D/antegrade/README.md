# purkinjeRestitution2D: antegrade

## What it does

A `restitutionEikonalSolver1D` Purkinje network coupled bidirectionally to the
monodomain slab by `eikonalMonodomainPvjCoupler`. There is no stimulus until
the network's escape beat at 1.20247 s; the root is then paced at 1.7, 2.1 and
2.4 s. The first two beats are captured, the second conducting more slowly at
its shorter diastolic interval; the third is blocked at the root. 2.45 s.

The slab, the graph and the restitution constants are described in
[`../README.md`](../README.md).

## Regression

Tier: `full`. `regression/regressionTest.sh` runs `./Allrun parallel` on a
75 x 75 slab and compares the network activation times with
`regression/antegrade.reference`.

## Execution

```bash
./Allrun
./Allrun parallel
```
