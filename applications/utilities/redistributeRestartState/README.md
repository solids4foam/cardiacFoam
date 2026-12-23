# redistributeRestartState

Moves the restart state files that cardiacFoam's ionic and active-tension
models write, `<time>/<Model>State`, across the processor boundary.
`decomposePar` and `reconstructPar` handle OpenFOAM fields and leave these
files alone, so without this utility a reconstructed case has no ionic state
to restart from, and a serial state cannot start a parallel run.

## What it does

- Default: for every selected time, gathers
  `processor*/<time>/<Model>State` into `<time>/<Model>State` using each
  processor's `constant/polyMesh/cellProcAddressing`.
- `-decompose`: scatters `<time>/<Model>State` into the processor
  directories the same way.
- `-region <name>`: the files of one mesh region, for example `electro` in an
  electromechanics case, which holds the ionic and the active-tension states.

A state file holds one row per cell, in ascending cell order. When the
myocardium is solved on a `cellZone` (`cellZone` in `myocardiumProperties`, as
in a heart inside a torso), its states hold one row per cell of the zone, in
ascending cell order: the order in which `fvMeshSubset` numbers the cells of
the myocardium mesh, in the undecomposed case and on each processor. The
utility reads the zone name through `electroDictionaries`, the zone from the
undecomposed mesh, and chooses each file's layout by its row counts: those of
every processor when it reconstructs, that of the undecomposed file with
`-decompose`. A file that matches neither layout is skipped with a warning; one
that would match both is a fatal error. Every file written here reads back with
the same `restartStateIO` header the models use.

A Purkinje network's ionic state, `<time>/<Model>State.<network>`, holds one
row per graph node and is written once in the case root, where every
processor reads its own block on restart. It needs no redistribution, and a
network restarts on any number of processors.

The restart state of each of the myocardium's `ionicModels` blocks,
`<time>/<Model>State.<block>`, holds one row per cell of the block, and
`<time>/ionicModelCells.<block>` beside it lists the cell of each row. The
utility moves the two together: gathered rows are in ascending cell order,
scattered rows in each processor's cell order, as the block reads them.
Block states with a myocardium `cellZone` are not supported yet: they are
skipped with a warning, and a restart from that time lacks them.

## Usage

```bash
reconstructPar
redistributeRestartState                      # all times
redistributeRestartState -latestTime
redistributeRestartState -region electro      # one region of a multi-region case

decomposePar
redistributeRestartState -decompose -time 0.4 # start a parallel run from a serial state
```

The tutorials' `Allrun parallel` branches call it right after
`reconstructPar`, so a reconstructed tutorial is a complete restart point.
