# runPurkinjeGraph

Diagnostic utility for running a `conductionSystemDomain` (Purkinje graph)
in isolation, without constructing the myocardium mesh or any coupling.

Use this to check that a Purkinje network evolves correctly before integrating
it into a full coupled run.

## What it does

1. Reads the electro dictionaries of the case (`constant/electroProperties`
   and the files it declares) and selects one network entry of
   `constant/conductionSystemProperties`.
2. Constructs a `conductionSystemDomain` from that entry (its graph, its
   `conductionSystemSolver` and, when the solver integrates one, the cell
   model of its `ionic` sub-dictionary).
3. Advances the domain using the time controls in `system/controlDict`.
4. Writes domain output at each `writeControl` interval.

## Usage

```bash
runPurkinjeGraph [options]
```

## Options

| Option | Default | Description |
|---|---|---|
| `-network <name>` | the only entry | Entry of `conductionSystemProperties` to run; required when the file holds more than one |

## Notes

- Requires a valid mesh in `constant/polyMesh` (used by the domain constructor)
  even though no spatial PDE is solved.
- `startTime`, `endTime`, `deltaT`, and write scheduling are read from
  `system/controlDict`.
- Runs in serial only (`noParallel`).
- No myocardium coupling currents are injected; terminal PVJ buffers are zero
  throughout, and the entry's `coupling` sub-dictionary is not read.
- Output fields follow the domain's normal write rules (`conductionSystemDomain`
  writes nodal `Vm1D`, `activationTime`, and Purkinje edge data).
