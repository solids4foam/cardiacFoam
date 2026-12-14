# Idealized heart: monodomain myocardium, eikonal Purkinje network

## What it does

Whole-ventricle electrophysiology on the idealized biventricular heart: the
`myocardiumModel monodomain` myocardium of `../monodomain` (same
`myocardiumProperties`, `ionicProperties` and pre-pacing), activated through
the grown Purkinje tree solved by `restitutionEikonalSolver1D` and coupled by
`eikonalMonodomainPvjCoupler`, with a six-lead pseudo-ECG. One stimulus at
the Purkinje root, 40 ms.

The full 3D myocardium with a cheaper 1D Purkinje network: the middle ground
between `../monodomain` and `../eikonal`. It differs from `../monodomain`
only in `constant/conductionSystemProperties`. The shared mesh, fields,
trees, heterogeneity, electrodes and probe are described in
[`../README.md`](../README.md).

| File | Holds |
|---|---|
| `constant/electroProperties` | `electroModel` root: no torso, a conduction system, an ECG |
| `constant/myocardiumProperties` | the monodomain tissue, explicit |
| `constant/ionicProperties` | BuenoOrovio, endo/M/epi regions and the apicobasal `tauSi` gradient |
| `constant/conductionSystemProperties` | the Purkinje network: `restitutionEikonalSolver1D`, its coupling in `coupling { }` |
| `constant/ecgProperties` | `pseudoECG`, V1-V6 |
| `constant/prePacingProperties` | per-region single-cell pre-pacing |

## Regression

Tier: `full`. `regression/regressionTest.sh` runs `./Allrun human parallel`
and compares `regression/injection.reference`: the probe activates at
28.9 ms, plus three ECG samples (see `../README.md`).

## Execution

```bash
./Allrun              # human Purkinje tree
./Allrun pig          # pig Purkinje tree
./Allrun parallel
python3 ../setup/plot_pseudo_ecg.py --case-dir . --monodomain
```
