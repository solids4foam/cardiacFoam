Build with `wmake src/ionicModels/tests/RemainingIonicBoundaries` in a CUDA-enabled
OpenFOAM environment. Run `testRemainingIonicBoundaries` on a Slurm GPU allocation.

Two separate adapters exercise Stewart's shifted calcium GHK limit at +15 mV
and five Gaur GHK terms at/adjacent to zero. Independent long-double `expm1`
references check scalar expressions. Complete scalar/host/CUDA rates, compact
support/current, null-support evaluation and real CUDA Rush–Larsen states are
checked across 1/257 cells, solved/prescribed voltage, resting/varied gates and
calcium, ordinary voltages, adjacent doubles and both charge-dependent series
boundaries. Each model/backend runs 360 configurations (2,160 total).

The existing shared GHK harness supplies the references and unchanged tolerances:
2e-12 absolute-plus-relative for analytic comparisons, 1e-12 for backend parity.
The separate AllModelVoltageReuse suite adds these voltages to evolving-state
full/reused kernel checks. See REMAINING_IONIC_NUMERICAL_BOUNDARIES.md for original
failure evidence, file-by-file justification and limits. Corrections are separate
from the optimization timing baseline.
