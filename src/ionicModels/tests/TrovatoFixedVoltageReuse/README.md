Build `src/ionicModels/tests/TrovatoFixedVoltageReuse` against the selected
CUDA-enabled ionic library. Run `testTrovatoFixedVoltageReuse` inside a Slurm
GPU allocation. Success prints `TROVATO_FIXED_VOLTAGE_REUSE_PARITY_PASS`.

Sixteen configurations combine two substep durations (0.0004/0.00625 model ms),
1/257 cells, resting/varied states and two uniform static parameter fixtures.
Trovato has no native heterogeneity or sex setting; the test adds neither.
Varied cells include zero/tiny signed voltages, activated gates, evolving
calcium/sodium concentrations, CaMK and SR calcium. The second parameter fixture
changes sodium-gate parameters and extracellular potassium to exercise static
inputs to the reusable roots.

Each configuration runs twelve outer updates with four Rush–Larsen substeps
and an endpoint evaluation. Full RHS and first-full/subsequent-reuse paths
are compared for all 46 rates/states, 61 support outputs and extracted current.
Both RyR release pairs and `nca` must remain fresh. Before every outer update,
candidate support is poisoned with NaNs; its first full evaluation must replace
all values. Voltage, static parameters and dynamic states are separately
replaced between selected updates, exercising refresh rather than requiring
production changes to static parameters during a run. Intrinsic stimulus is
active during part of the trajectory.

The full evaluation is compared with the scalar model exported by the ionic
library, default host-batched evaluation and null-support host/CUDA evaluation.
Direct comparisons retain `1e-12 + 1e-12*abs(reference)`; bit identity is recorded
separately. CUDA memcheck and initcheck are separate required checks. Existing
lifecycle tests cover actual wrapper dispatch for empty batches, Euler,
solved/predicted voltage, state replacement and restart. This regression does
not establish physiological fidelity, convergence or performance; matched
native timing is recorded separately in `TROVATO_FIXED_VOLTAGE_REUSE.md`.
