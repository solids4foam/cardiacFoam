# Idealized heart: eikonal myocardium, eikonal Purkinje network

## What it does

Whole-ventricle activation on the idealized biventricular heart with both
domains eikonal (activation time only): a `myocardiumModel eikonal` myocardium
activated through the grown Purkinje tree solved by `eikonalSolver1D` and
coupled by `eikonalPvjCoupler`, with an eikonal ECG from single-cell
templates weighted by the endo/M/epi region map. The cheapest of the three
solver combinations. It solves one steady problem and writes only time 1.

There is no cell model, so there is no `ionicProperties` and no
`prePacingProperties`; activation is seeded only through the Purkinje root.
The shared mesh, fields, trees, electrodes and probe, and the numerical
stability of the eikonal solve, are described in
[`../README.md`](../README.md).

| File | Holds |
|---|---|
| `constant/electroProperties` | `electroModel` root: no torso, a conduction system, an ECG |
| `constant/myocardiumProperties` | the eikonal tissue (`c0`, the advection-diffusion form) and its `ionicHeterogeneity` region map |
| `constant/conductionSystemProperties` | the Purkinje network: `eikonalSolver1D`, its coupling in `coupling { }` |
| `constant/ecgProperties` | `eikonalECG`, V1-V6, sampled every 0.1 ms |
| `0/activationTime` | `uniform -1` ("not yet activated"), read by the eikonal myocardium |

## Regression

Tier: `full`. `regression/regressionTest.sh` runs `./Allrun human parallel`,
requires `PIMPLE: converged` in the solver log, and compares
`regression/injection.reference`: the probe activates at 15.3 ms, plus three
ECG samples (see `../README.md`).

## Execution

```bash
./Allrun              # human Purkinje tree
./Allrun pig          # pig Purkinje tree
./Allrun parallel
python3 ../setup/plot_pseudo_ecg.py --case-dir . --eikonal
```
