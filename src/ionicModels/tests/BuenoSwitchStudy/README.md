The production Bueno–Orovio host/CUDA evaluator now uses the original sharp
Heaviside convention, H(0) = 0. Build with `wmake` against the candidate
library and run `testBuenoSwitchStudy` inside a Slurm GPU allocation;
`STUDY_SHARP` defaults to 1. The executable checks its compiled formulation.

The archived sharp/smooth experiment remains documented in
[the comparison](../../../../BUENO_SWITCH_COMPARISON.md). Reproducing its smooth
variant requires the archived smooth source/library, its original helper name
in the test driver, and `STUDY_SHARP=0`; setting the macro alone does not change
the production equations. See [the sharp adoption](../../../../BUENO_SHARP_IMPLEMENTATION.md)
for the current production change and validation.

The direct test covers 80 configurations: 1/257 cells, prescribed/solved voltage,
Euler/Rush–Larsen, two identical timesteps across formulations, all three native
tissue presets, blended constants and mixed cells. It checks all rates/support,
actual production CUDA state advances, current and null support, against original
scalar rate-form references. Fixed-voltage RL uses the real reused kernel after
its first full RHS. Samples include exact thresholds, adjacent doubles, signed
zero and points inside the smoothing width. Existing 1e-12 absolute-plus-relative
backend tolerance is unchanged. Differences between formulations are measured;
backend parity is required separately within each formulation.

`--cells OUTPUT` also runs GPU cell protocols using the actual production RHS
inside a test-only integration kernel: eight beats at BCL 1000/500/300/200 ms,
six S1 beats followed by S2 intervals 200–500 ms, and an Euler sentinel, across
three native tissues plus a fixed blend. Output sampling is 0.05 ms; integration
is 0.00625 ms for both forms. A 22-iteration bisection brackets resting-cell
excitation amplitude for a two-ms pulse and sustained post-pulse response.
These are finite conditioning protocols, not proof of steady-state restitution.
The test-only long kernel is not used for production timing; actual separate
production kernels are checked independently. Full native solver timings and
long tissue trajectories are separate controls in BUENO_SWITCH_COMPARISON.md.

`--cells-fine OUTPUT` repeats the cell-only protocols at 0.003125 ms with
the same 0.05 ms sampling for numerical-refinement evidence. Neither timestep
contributes to the matched native timing comparison, which keeps its existing
25 us outer step and four substeps.
