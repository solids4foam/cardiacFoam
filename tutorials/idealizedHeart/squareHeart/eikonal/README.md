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
| Conductivity along / across the fibre (S/m) | 2.29 / 0.571 | 0.571 / 0.143 |
| ECG template | `Courtemanche`, `myocyte` | `TNNP`, `epicardialCells` |

With `c0` = 29.7 s^-1/2 they give about 1.2 / 0.6 m/s in the atria and 0.6 / 0.3
m/s in the ventricles. The ionic models shape the ECG
only: `eikonalECG` shifts each template to the activation time of the cell.

## Numerics

`system/fvSolution` stops the outer iteration at a residual of 1e-8, with
relaxation 0.9 (about 860 iterations). The residual starts near 2e-4, so a stop
at 1e-5 leaves activation times up to 6 ms early.

## Results

First, median and last activation of each chamber (ms):

| RA | LA | RV | LV |
|---|---|---|---|
| 0.0 / 23.0 / 54.1 | 23.4 / 55.9 / 84.8 | 156.9 / 191.5 / 242.9 | 155.4 / 196.2 / 239.2 |

The AV entry activates at 46.2 ms and the first junction at 154.9 ms. The last
ventricular tissue is the strip under the insulating wall, far from every
junction.
