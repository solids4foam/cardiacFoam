Build with `wmake src/ionicModels/tests/TnnpFixedVoltageReuse` against the
selected CUDA-enabled ionic library. Run `testTnnpFixedVoltageReuse` inside a
Slurm GPU allocation. Success prints `TNNP_FIXED_VOLTAGE_REUSE_PARITY_PASS`.

The test compares original full RHS evaluation with first-full/subsequent-reuse
evaluation for 12 outer steps with four Rush–Larsen substeps each, including
the final current evaluation. All 17 rates/states, 21 support values and
extracted currents are checked throughout. Sixteen configurations combine
two substep durations (0.0004 and 0.00625 model ms), 1/257 cells, resting/varied
states and uniform/native/blended heterogeneous constants. Varied cells include
exact/adjacent -40 and -60 mV branches, signed tiny voltages and zero voltage.

Each outer step starts with poisoned support; its first evaluation must replace
every value. Voltage changes at outer step 6, static-parameter tables are replaced
at step 8 and concentrations/gate states at step 10. Parameter replacement is
a cache-refresh regression between updates, not a requirement to update static
heterogeneity during a run. Calcium-dependent `fCa` and `g` rates remain fresh.
An intrinsic stimulus is active during part of the trajectory.

The full evaluation is also compared with independent scalar rates/algebraics,
default host-batch evaluation and null-support host/CUDA evaluation. Direct
comparisons use the existing `1e-12 + 1e-12*abs(reference)` tolerance; bit identity
is recorded separately. This is an implementation regression rather than a
physiological accuracy or performance claim. Existing lifecycle tests separately
exercise the production dispatch for empty batches, solved/predicted voltage,
Euler, state replacement, restart and heterogeneous initialization.
