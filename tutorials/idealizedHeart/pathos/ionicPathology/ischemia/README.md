# Ionic pathology: acute ischemia

## What it does

The monodomain idealized heart with TNNP tissue cells whose constants model an
early ischemic zone (10-15 min), applied globally by `ionicConstantOverrides`
in `constant/ionicProperties`: `K_o` 5.4→8.0 mM, `g_Na`/`g_CaL` ×0.6, `g_K1`
×2.0, `P_NaK` ×0.5. The Purkinje network and the pseudo-ECG are those of the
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
