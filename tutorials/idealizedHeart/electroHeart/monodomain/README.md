# Idealized heart: monodomain myocardium, monodomain Purkinje cable

## What it does

Whole-ventricle electrophysiology on the idealized biventricular heart: a
`myocardiumModel monodomain` myocardium with BuenoOrovio cells, pre-paced per tissue
region, activated through a grown Purkinje tree solved as a full
`monodomain1DSolver` cable and coupled by `reactionDiffusionPvjCoupler`, with
a six-lead pseudo-ECG. One stimulus at the Purkinje root, 40 ms.

It is the healthy baseline of `../../pathos/`. The mesh, the anatomy fields,
the Purkinje trees, the heterogeneity, the electrodes and the injection
probe are shared with `../hybrid` and `../eikonal` and described in
[`../README.md`](../README.md).

| File | Holds |
|---|---|
| `constant/electroProperties` | `electroModel` root: no torso, a conduction system, an ECG |
| `constant/myocardiumProperties` | the monodomain tissue, explicit |
| `constant/ionicProperties` | BuenoOrovio, endo/M/epi regions and the apicobasal `tauSi` gradient |
| `constant/conductionSystemProperties` | the Purkinje network: `monodomain1DSolver`, its cell model in `ionic { }`, its coupling in `coupling { }` |
| `constant/ecgProperties` | `pseudoECG`, V1-V6 |
| `constant/prePacingProperties` | per-region single-cell pre-pacing |

## Regression

Tier: `full`. `regression/regressionTest.sh` runs `./Allrun human parallel`
and compares `regression/injection.reference`: the probe activates at
28.6 ms, plus three ECG samples (see `../README.md`).

## Execution

```bash
./Allrun              # human Purkinje tree
./Allrun pig          # pig Purkinje tree
./Allrun parallel
python3 ../setup/plot_pseudo_ecg.py --case-dir . --monodomain
```
