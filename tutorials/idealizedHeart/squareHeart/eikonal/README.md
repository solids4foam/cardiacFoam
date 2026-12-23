# Square heart: eikonal tissue, eikonal network

## What it does

One beat of the four-chamber square heart with `myocardiumModel eikonal` and a
network solved by `eikonalSolver1D`. The sinus node, a 3 mm box in the roof of
the right atrium, starts the atria at t = 0. The ventricles start only from the
eight junctions of the network. Geometry, insulating wall, fibres and network
are described in [`../README.md`](../README.md).

## Regression

Tier: `full`. `regression/regressionTest.sh` runs the case serially and on 4
processors and compares both with `regression/eikonal.reference`. It also
checks, without reference values, that both passes converge, that the atrial
times are the same in both passes, that the ventricular side of the insulating
wall does not activate before the first ventricular junction, and that the AV
delay is the one given by the network speeds.

## Execution

```bash
./Allrun
./Allrun parallel
```

## Two passes

The junction coupler `eikonalPvjCoupler` carries activation from the network to
the tissue, not from the atria to the network. `Allrun` therefore solves twice:

1. The first pass gives the atrial activation time at the AV entry, read from
   the first probe and written to `local/avTime`.
2. The second pass starts the network at that time.

The insulating wall makes this exact: nothing in the ventricles changes the
atria, so the time used by the second pass is also the one it computes. The
first pass is kept in `postProcessing.firstPass` and
`log.cardiacFoam.firstPass`.

## Model

| | Atria | Ventricles |
|---|---|---|
| `c0` (s^-1/2) | 49 | 62 |
| Conductivity along / across the fibre (S/m) | 0.841 / 0.210 | 0.26 / 0.065 |
| Conduction speed (m/s) | 1.20 / 0.60 | 0.84 / 0.42 |
| ECG template | `Courtemanche`, `myocyte` | `TNNP`, `epicardialCells` |

`c0` is set per `cellZone`, with the value of the ionic model of that tissue
([`src/ionicModels`](../../../../src/ionicModels/README.md)). The conductivity
then gives the speed, `c0 sqrt(sigma/(chi Cm))`. The ionic models also shape the
ECG: `eikonalECG` shifts each template to the activation time of the cell.

## Numerics

`system/fvSolution` stops the outer iteration at a residual of 1e-8, with
relaxation 0.9 (about 350 iterations). A stop at 1e-5
leaves activation times up to 1 ms early.

## Results

First, median and last activation of each chamber (ms):

| RA | LA | RV | LV |
|---|---|---|---|
| 0.0 / 22.3 / 53.0 | 23.1 / 54.5 / 83.5 | 155.0 / 181.9 / 217.9 | 153.5 / 185.5 / 214.5 |

The AV entry activates at 44.5 ms and the first junction at 153.2 ms. The last
ventricular tissue is the strip under the insulating wall, far from every
junction.
