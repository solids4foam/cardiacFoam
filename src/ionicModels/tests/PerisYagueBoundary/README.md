Build with `wmake src/ionicModels/tests/PerisYagueBoundary` and run
`testPerisYagueBoundary` inside a Slurm GPU allocation with the selected ionic
library. Success requires `PERISYAGUE_BOUNDARY failures=0`.

The independent long-double expm1/tanh reference checks sodium m, potassium xr/xs,
calcium d and release w coefficients at six singular centers, adjacent doubles,
small signed offsets and both sides of the production series boundaries.
The existing shared boundary harness checks 1/257 cells, solved/prescribed
voltage, resting/varied gates/calcium, all scalar/host/CUDA rates/current,
CUDA support and actual RL advancement, plus null-support host evaluation.
There is no native heterogeneity feature for this model.

Analytic tolerance remains 2e-12*(1+abs(reference)); backend tolerance remains
1e-12*(1+abs(reference)). Neither is widened for this correction. These local
checks do not certify long physiological trajectories or performance.
See PERISYAGUE_NUMERICAL_BOUNDARIES.md for the original shared failure proof,
per-file rationale and matched native numerical checks.
