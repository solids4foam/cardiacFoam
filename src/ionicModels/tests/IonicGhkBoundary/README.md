Build with `wmake src/ionicModels/tests/IonicGhkBoundary` against the selected
CUDA-enabled ionic library. Run `testIonicGhkBoundary` inside a Slurm GPU
allocation. `--host-only` checks scalar and host-batched equations without
accessing CUDA; `--cuda-only` checks the CUDA path against host/scalar references.
Backend numbers in the output are 0 (scalar), 1 (host batch), and 2 (CUDA).
All selected paths and both models are attempted even if another check fails.

The independent long-double reference uses `expm1` and the exact zero limit,
without calling the production GHK helper or copying its truncated series.
It checks TNNP's L-type calcium current and all five affected Trovato driving
force/leak expressions. Both TNNP scalar entry points are checked; its
`computeVariables` function updates algebraics, while `computeRates` supplies
the derivatives.

Each backend checks 416 TNNP and 208 Trovato configurations: 26 voltages
(signed zero, tiny signed values, ordinary voltages, and adjacent doubles
around the near-zero switches for both valences), 1/257 cells, prescribed/solved
voltage, resting/activated gates and varied concentrations. TNNP additionally
uses uniform and three native tissue presets distributed across cells.
Trovato has no native heterogeneity fixture. All rates/current are compared
against scalar output; all CUDA support values are compared against host batch,
and host null-support evaluation must return the same rates.

The CUDA check performs an actual Rush–Larsen step of 0.00625 model time units,
requires finite states, and compares every state with the host reference update.
On the original library, this independently demonstrates nonfinite states after
Rush–Larsen at zero voltage. Each configuration starts from its fixture; this is
a boundary regression, not a sustained trajectory or convergence test. Analytic
checks use `2e-12*(1+abs(reference))`; direct implementation comparisons retain
`1e-12*(1+abs(reference))`.

Success prints six per-model/backend markers and `IONIC_GHK_BOUNDARY_PASS`
(four markers in host-only mode; two in CUDA-only mode). Any selected failure
returns a nonzero exit code. Compile against pre-fix headers and load the old
library to reproduce the failures; use corrected headers and library together
for validation. Trovato scalar functions are library exports, so changing test
headers alone is insufficient. Run CUDA-only mode under compute-sanitizer
memcheck and initcheck as separate checks.
