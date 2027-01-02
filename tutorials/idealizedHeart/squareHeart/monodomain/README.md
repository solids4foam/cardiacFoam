# Square heart: monodomain tissue, eikonal network

## What it does

One beat of the four-chamber square heart with `myocardiumModel monodomain`,
Courtemanche cells in the atria and TNNP cells in the ventricles, and a network
solved by `restitutionEikonalSolver1D`. A stimulus in the roof of the right
atrium starts the atria at t = 0. The atrial wave enters the network at the AV
entry, and the network activates the ventricles through its eight junctions.
Geometry, insulating wall, fibres and network are described in
[`../README.md`](../README.md).

## Regression

Tier: `full`. `regression/regressionTest.sh` runs the first 0.25 s on 4
processors and compares activation times and electrode potentials with
`regression/monodomain.reference`. It also checks, without reference values,
that the network starts when the atrial wave reaches the AV entry, that the
ventricular side of the insulating wall does not activate before the first
ventricular junction, and that the AV delay is the one given by the network
speeds.

## Execution

```bash
./Allrun
./Allrun parallel
```

The full beat of 0.6 s takes about 6 minutes on 4 cores.

## Model

| | Atria | Ventricles |
|---|---|---|
| Ionic model | `CourtemanchecompactBatched`, `myocyte` | `TNNPcompactBatched`, `epicardialCells` |
| Conductivity along / across the fibre (S/m) | 0.89 / 0.245 | 0.306 / 0.0935 |
| Conduction speed (m/s) | 1.20 / 0.60 | 0.84 / 0.42 |

The speeds are those measured on a 20 mm cable with the cell size, time step and
solver of this case. They include the error of this mesh: the conductivities are
fitted to it, and the same values conduct slightly faster on a converged mesh.

`eikonalMonodomainPvjCoupler` works in both directions, so node 0 of the network
is a junction: it starts the network from the atria. Each junction rests at the
voltage of its own tissue.

## Numerics

Implicit diffusion with a time step of 0.02 ms and the `RL1` ionic update.

## Results

First, median and last activation of each chamber (ms):

| RA | LA | RV | LV |
|---|---|---|---|
| 1.2 / 23.7 / 53.7 | 24.5 / 55.7 / 84.0 | 156.9 / 182.9 / 216.4 | 155.4 / 186.5 / 213.7 |

The network starts at 44.8 ms and reaches its first junction at 153.5 ms. Each
junction activates the tissue around it about 2 ms after its own activation.
