Build with `wmake src/ionicModels/tests/EstablishedGhkLimits`, then run
`testEstablishedGhkLimits` inside a Slurm GPU allocation against the selected
ionic library. Success requires `ESTABLISHED_GHK_LIMITS failures=0`.

This confirms the unchanged TWorld/ToRORd GHK call sites against independent
long-double expm1 references, including all six channel driving forces and
ToRORd background sodium/calcium. Coverage includes zero, tiny signed voltage,
series boundaries, native tissue presets/mixed cells, 1/257 cells,
solved/prescribed voltage and calcium variation. TWorld runs all three sex
presets. These parameters stay fixed during each evaluation/advance.
The existing harness checks all scalar/host/CUDA rates, support, current,
actual Rush–Larsen advancement at unchanged tolerances. ToRORd also checks
null support. TWorld requires a valid buffer for its current slot: the adapter
checks its production rates-only specialization with scratch support instead
of imposing an unsupported null-buffer call.
This adds tests; it makes no production change or long-trajectory accuracy claim.
