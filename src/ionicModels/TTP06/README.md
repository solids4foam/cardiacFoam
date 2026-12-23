# TTP06

Human ventricular myocyte model of ten Tusscher and Panfilov (2006),
American Journal of Physiology-Heart and Circulatory Physiology 291,
H1088-H1100,
[doi:10.1152/ajpheart.00109.2006](https://doi.org/10.1152/ajpheart.00109.2006),
converted from the
[Physiome CellML files](https://models.physiomeproject.org/workspace/tentusscher_panfilov_2006)
(one file per cell type). It has 19 states.

`TTP06compactBatched` is the batched model, on the host or on a CUDA device.
`TTP06_2006Batch.H` evaluates the scalar equations, `TTP06computeRates` in
`TTP06_2006.H`, for each cell, so that both models share one set of
equations. `RL1` and `RL2` advance the twelve gates (`Xr1`, `Xr2`, `Xs`, `m`,
`h`, `j`, `d`, `f`, `f2`, `fCass`, `s`, `r`) with the exact exponential
update and the other states with the explicit one.

## Cell types

| | `epicardialCells` | `mCells` | `endocardialCells` |
| --- | --- | --- | --- |
| `AC_g_Ks` (nS/pF) | 0.392 | 0.098 | 0.392 |
| `AC_g_to` (nS/pF) | 0.294 | 0.294 | 0.073 |
| `s` gate | epicardial | epicardial | endocardial |

Each cell type starts from the initial states of its CellML file. With
`ionicHeterogeneity`, every cell takes the constants and the initial states
of its region.

## Differences from the published model

| Quantity | Paper (Table 1) | Here | Why |
| --- | --- | --- | --- |
| `AC_V_rel` | 40.8 mM/ms | 0.102 ms⁻¹ | typing error in the paper, listed in the [authors' source code](https://tbb.bio.uu.nl/khwjtuss/SourceCodes/HVM2/Source/Main.cc) |
| `AC_k4` | 0.000015 ms⁻¹ | 0.005 ms⁻¹ | same |
| `V_c`, `V_sr`, `V_ss` | 16.404, 1.094, 0.05468 µm³ | 16404, 1094, 54.68 µm³ | same; written as 0.016404, 0.001094 and 5.468e-5, with `AC_Cm` 0.185 |
| `AC_R`, `AC_F` | 8.3143, 96.4867 | 8314.472, 96485.3415 | digits of the authors' code and of the CellML files; units with `F` in mC/mmol |

`i_K1` carries the factor `sqrt(K_o/5.4)` of the published equation (Eq. 9
of the 2004 paper, which the 2006 paper refers to). The authors' code leaves
it out. The two agree at `K_o` = 5.4 mM.

## Troponin feedback

With `troponinFeedback yes` the tension model's troponin binding rate enters
the cytosolic calcium balance, following Section 2.1.3 of Radisic et al.
(2025), Computer Methods in Applied Mechanics and Engineering,
[doi:10.1016/j.cma.2025.118172](https://doi.org/10.1016/j.cma.2025.118172):
the troponin share `AC_Tn_c_max` leaves the cytosolic buffer `AC_Buf_c`, and
calcium binds to it at the received rate.

```text
Ca_i_bufc = 1/(1 + (Buf_c - Tn_c_max) K_buf_c/(Ca_i + K_buf_c)²)
dCa_i/dt  = Ca_i_bufc (cytosolic calcium fluxes - Tn_c_max rate)
```

`AC_Tn_c_max` is 0.07 mM, the value `TNNP` uses. Neither the 2006
publication nor Radisic et al. gives a value, and `AC_Buf_c` is not
recalibrated for the feedback. The subspace and sarcoplasmic reticulum
buffers do not change. Without the feedback the equations are the published
ones.

## Difference from the CellML files

The time constant of the fast voltage inactivation gate `f2` is the
published one (Eqs. 18-21), which the authors' code also uses:

```text
tau_f2 = 600 exp(-(V + 25)²/170) + 31/(1 + exp((25 - V)/10))
       + 16/(1 + exp((V + 30)/10))
```

The CellML files have 562, 27, 240 and 80 in place of 600, 25, 170 and 16.
These entries in `ionicProperties` give the CellML version:

```foam
ionicConstantOverrides
{
    global
    {
        set
        {
            AC_tauF2GaussAmp    562;
            AC_tauF2GaussShift  27;
            AC_tauF2GaussWidth  240;
            AC_tauF2SigmoidAmp  80;
        }
    }
}
```
