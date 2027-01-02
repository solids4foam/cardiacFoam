# RDQ20MF

The mean-field model of cardiac active tension by Regazzoni, Dedè and
Quarteroni (2020), PLOS Computational Biology 16(10):e1008294,
[doi:10.1371/journal.pcbi.1008294](https://doi.org/10.1371/journal.pcbi.1008294)
(MF-ODE in the paper), with the human body-temperature parameters.

Calcium binds troponin, neighbouring tropomyosin units cooperate to become
permissive, and permissive units recruit crossbridges. The tension depends on
calcium, on the fibre stretch and on its rate.

## Use

```foam
activeTensionModel RDQ20MF;

ODESolver
{
    solver      RKF45;
    maxSteps    1000000000;
}
```

`RDQ20MFBatched` is the batched model, on the host or on a CUDA device
(`batchedBackend`, as for the other batched tension models), with explicit
Euler (`ODESolver { solver euler; substeps 10; }`). It evaluates the same
equations (`RDQ20MFevaluate` in `RDQ20MF_2020.H`) and stops at the same
stretch. Choose `substeps` so that a substep is at most 0.1 ms: explicit Euler
diverges above about 0.3 ms at stretches up to 1.2. Towards the largest stretch
the limit falls to zero with the dissociation constant, as `2 Kd/(Koff Ca)`:
about 0.3 ms at 1.27 and 0.04 ms at 1.279, for 1 uM of calcium.

`constants` and `initialStates` override the values by name. The resting
sarcomere length is `AC_SL0` (2.2 um) at a stretch of 1.

| Constant | Value | Unit |
|---|---|---|
| `AC_LA` | 1.25 | um |
| `AC_LM` | 1.65 | um |
| `AC_LB` | 0.18 | um |
| `AC_SL0` | 2.2 | um |
| `AC_mu` | 10 | - |
| `AC_gamma` | 12 | - |
| `AC_Q` | 2 | - |
| `AC_Kd0` | 0.381 | uM |
| `AC_alphaKd` | -0.571 | uM/um |
| `AC_Koff` | 100 | 1/s |
| `AC_Kbasic` | 13 | 1/s |
| `AC_mu0_fP` | 32.653 | 1/s |
| `AC_mu1_fP` | 0.778 | 1/s |
| `AC_r0` | 134.31 | 1/s |
| `AC_alpha` | 25.184 | - |
| `AC_a_XB` | 22.894e3 | kPa |

| Output | Meaning |
|---|---|
| `AV_Ta` | active tension [kPa] |
| `AV_stiffness` | active stiffness [kPa] |
| `AV_permissivity` | fraction of permissive units |
| `AV_boundTroponin` | fraction of troponin with bound calcium |
| `AV_boundTroponin_rate` | its rate [1/s] |

## Source and differences

The equations and parameters follow the author's code,
[cardiac-activation](https://github.com/FrancescoRegazzoni/cardiac-activation).

| Item | Author's code | Here | Effect |
|---|---|---|---|
| Time integration | explicit Euler for the regulatory units, exponential step for the crossbridges | the `ODESolver` of the case, for all states | the solutions agree as the author's step is refined |
| Stretch rate | not limited | limited by `maxLambdaRate` (20 1/s by default) | none below the limit |
| Stretch above 1.28 | the dissociation constant of calcium becomes negative | the run stops | the published law has no meaning there |

## Troponin feedback

The model publishes `AV_boundTroponin_rate`, the rate of the fraction of
troponin with bound calcium: the net binding flux over all regulatory units.
With `troponinFeedback yes` an ionic model that reads the rate uses it in its
calcium balance.

Radišić et al. (2025),
[doi:10.1016/j.cma.2025.118172](https://doi.org/10.1016/j.cma.2025.118172),
couple RDQ20 to TTP06 in this way. They weigh the troponin inside and outside
the filament overlap separately, and use their own RDQ20 constants. Here one
population stands for both, with the constants above.

The published constants of the two models are not calibrated together:
feedback changes the calcium transient and the tension, also at a stretch of 1.
The first beats are a transient: pre-pace the cells before reading a tension.

## Licence of the author's code

```text
MIT License

Copyright (c) 2020 Francesco Regazzoni

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
