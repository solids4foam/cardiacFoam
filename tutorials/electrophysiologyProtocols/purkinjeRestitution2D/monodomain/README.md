# purkinjeRestitution2D: monodomain network

## What it does

A `monodomain1DSolver` Purkinje cable, with its own BuenoOrovio cell model in
the `ionic { }` block of its network entry, coupled to the monodomain slab by
`reactionDiffusionPvjCoupler` (unidirectional, network to tissue, implicit
scheme, linear kernel). Current is injected at the root at 0.01 and 0.3 s.
It exports node `Vm` and the junction coupling current.

The slab and the graph are described in [`../README.md`](../README.md).

## Regression

Tier: `full`. `regression/regressionTest.sh` runs `./Allrun parallel`,
compares node `Vm` and the junction current with
`regression/monodomain.reference`, then runs `runPurkinjeGraph -network
purkinjeNetwork` on the network alone and compares
`regression/monodomain.graphUtility.reference`.

## Execution

```bash
./Allrun
./Allrun parallel
runPurkinjeGraph -network purkinjeNetwork    # the network without the tissue
```
