Build with `wmake` in a CUDA-enabled OpenFOAM environment, then run
`testAllModelVoltageReuse` on a Slurm GPU allocation. Link to the candidate
`libionicModels.so` through `FOAM_USER_LIBBIN` and `LD_LIBRARY_PATH`.

Seven separate model adapters share a direct evaluator regression. Each uses
1/257 cells, two unchanged timesteps in ms, uniform/varied states and two static
parameter fixtures. Fabbri adds an internal-clamp fixture crossing both time
transitions: even an explicit reuse request must evaluate fresh coefficients.
Bueno–Orovio's second fixture uses its native three tissue presets and blends.
The other six models do not define native spatial heterogeneity.

Every case performs twelve outer updates with four real CUDA Rush–Larsen
advances each. The first RHS must refresh poisoned support. Later RHS and endpoint
evaluations compare full/reused complete rates, support, states and current,
including host and scalar references. Bueno–Orovio uses an independent
scalar rate-form reference with the existing batched smoothing (width 1e-4);
its original sharp-switch scalar is also checked wherever switches saturate.
Near thresholds those preexisting formulations are different, so this suite
does not claim unconditional Bueno scalar/batched equivalence. Inputs change between outer updates:
voltage, constants and a dynamic gate/calcium state. Null-support full evaluation
is checked separately. Existing parity tolerance is `1e-12 + 1e-12*abs(reference)`;
bitwise equality is reported independently for CUDA full/reused outputs.
Aliev–Panfilov retains full evaluation: eight checks cover host/scalar/CUDA and
show its recovery tau changes with recovery state at fixed voltage.

Run compute-sanitizer memcheck and initcheck on this executable. This direct test
does not replace wrapper lifecycle tests (Euler, solved voltage, predictors,
state replacement) or matched native timing. See `ALL_MODEL_FIXED_VOLTAGE_REUSE.md`
for per-file rationale, evidence, timing and limits. Earlier model-specific reuse
regressions cover TWorld, ToRORd, TNNP and Trovato.
