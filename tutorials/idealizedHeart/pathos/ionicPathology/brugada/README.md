# Ionic pathology: Brugada syndrome type-1

## What it does

The monodomain idealized heart with TNNP tissue cells whose constants model
the Brugada type-1 pattern by `ionicConstantOverrides` in
`constant/ionicProperties`: `g_Na` ×0.2 globally, `g_to` ×6.0 and `g_CaL` ×0.5
in `epicardialCells`. The Purkinje network and the pseudo-ECG are those of the
healthy heart.

The stack, the heterogeneity, the electrodes and the references are described
in [`../README.md`](../README.md).

## Regression

None (tier `none`); see `../README.md`.

## Execution

```bash
./Allrun
./Allrun parallel
python3 ../setup/plot_pseudo_ecg.py --case-dir .
```
