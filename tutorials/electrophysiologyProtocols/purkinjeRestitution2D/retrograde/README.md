# purkinjeRestitution2D: retrograde

## What it does

A `restitutionEikonalSolver1D` Purkinje network coupled bidirectionally to the
monodomain slab by `eikonalMonodomainPvjCoupler`, entered from the tissue. A
tissue stimulus on junction 4 at 0.05 and 0.55 s activates the network; the
wave climbs to the root and returns to the tissue through junctions 2 and 3.
The second beat travels up the tree more slowly than the first. There is no
root stimulus. 0.9 s.

The slab, the graph and the restitution constants are described in
[`../README.md`](../README.md).

## Regression

Tier: `full`. `regression/regressionTest.sh` runs `./Allrun parallel` to
0.6 s and compares the network activation times with
`regression/retrograde.reference`.

## Execution

```bash
./Allrun
./Allrun parallel
```
