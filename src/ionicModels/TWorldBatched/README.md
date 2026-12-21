# TWorld 2025, batched and CUDA

`TWorldcompactBatched`: the batch header `TWorld_2025Batch.H` (shared by the
host loop and the CUDA kernels), the fast-state derivatives
`TWorld_2025FastStates.H`, the state tables `TWorldStateTables.H`, the model class
and `TWorldBatched_cuda.cu`.

## Fast states in `RL1` and `RL2`

Forward Euler runs TWorld at a 1 µs step and fails at 10 µs. Nine states that are not
gates are fast: junctional, subsarcolemmal and SR calcium (`caj`, `casl`,
`casr`), calsequestrin (`buffers_Csqn`) and the IKr Markov chain (`C0`, `C1`,
`C2`, `O`, `I`). `RL1` and `RL2` give each an exponential update from its
rate and its analytic self-derivative, except SR calcium and calsequestrin,
which are advanced together.

The table shows why. One epicardial cell, one beat, `RL1` at a 1 µs step,
peak Ca_i against forward Euler at 0.25 µs (4.570e-4 mM); every other state
is updated as in the first row.

| Exponential update applied to | Peak Ca_i error |
|---|---|
| no fast state (gates only) | +0.01% |
| the five IKr states | +0.01% |
| `caj` or `casl` alone | −0.05%, 0.00% |
| `casr` alone, or `buffers_Csqn` alone | +2.45%, +2.44% |
| `casr` and `buffers_Csqn`, separately | +4.82% |
| `casr` and `buffers_Csqn`, advanced together | −0.06% |

SR calcium and calsequestrin exchange calcium at more than 100 per ms. A
separate update scales the step of each by its own factor, so what leaves one
no longer enters the other, and the SR calcium drifts. With the plain
explicit update for either of them, the model fails at a 10 µs step. The two therefore take one linearly
implicit Euler step, `(I − dt J) Δy = dt r`, with the analytic 2×2 Jacobian
`J` of their rates (`coupledPairStep`, declared by `coupledPairSupport`).

## Accuracy against the step

Same cell with `LandNiedererTWorld`, endocardial, peak Ca_i against the
scalar model (4.263e-4 mM, peak tension 19.58):

| Step | `RL1` | `RL2` |
|---|---|---|
| 1 µs | 0.0% | – |
| 10 µs | −0.8% | −0.1% |
| 50 µs | −4.5% | −1.2% |
| 100 µs | – | −3.2% |

Host and CUDA device give the same values. Check the step against the scalar
model before using it for another tissue or protocol.

## Approximation in the self-derivatives

In `TWorld_2025FastStates.H` (`TWorldFastStateSelfDerivatives`, `d.caj` and
`d.casl`), the self-derivatives of `caj` and `casl` leave out the dependence of the
sarcolemmal calcium currents (ICaL, NCX, pump, background) on the state, and
are up to 40% (`caj`) and 4% (`casl`) from the full derivative. The update is
consistent for any value of the self-derivative, and the result does not
depend on this: with the full derivative (finite differences) peak Ca_i
changes by less than 0.03% of its value at steps up to 50 µs and by 0.2% at
100 µs with `RL1`. The other seven self-derivatives and the two
cross-derivatives of the pair agree with finite differences to 1e-8.
