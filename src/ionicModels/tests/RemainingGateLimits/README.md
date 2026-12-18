Build with `wmake src/ionicModels/tests/RemainingGateLimits` and run
`testRemainingGateLimits` inside a Slurm GPU allocation. Select the intended
library through FOAM_USER_LIBBIN/LD_LIBRARY_PATH. Success requires
`REMAINING_GATE_LIMITS failures=0`.

Independent long-double expm1/tanh references check Courtemanche sodium,
potassium and calcium/release gate limits; Fabbri dL, sodium, funny-current and
GHK limits; and Gaur late sodium. Samples cover exact centers, adjacent doubles,
small offsets and series boundaries. The shared existing boundary harness
checks complete scalar/host/CUDA rates/current/support, null support and real
Rush–Larsen advances for 1/257 cells, resting/varied states and solved/prescribed
voltage. Gate order follows the support enums, not the order of kernel macros.
These three models have no native spatial heterogeneity feature.

Analytic tolerance remains 2e-12*(1+abs(reference)), backend tolerance
1e-12*(1+abs(reference)). This is local numerical validation, not a long-run
physiological accuracy budget. See ALL_MODEL_NUMERICAL_REVIEW.md for the original
nine-backend failure proof, production file rationale and native checks.
