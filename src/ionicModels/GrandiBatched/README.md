# Grandi 2011, batched and CUDA

`GrandicompactBatched`: the batch header `Grandi_2011Batch.H` (shared by the
host loop and the CUDA kernels), the fast-state derivatives
`Grandi_2011FastStates.H`, the state tables `GrandiStateTables.H`, the model class
and `GrandiBatched_cuda.cu`.

## Fast states in `RL1` and `RL2`

Four states that are not gates are fast: junctional, subsarcolemmal and SR
calcium (`Ca_jn`, `Ca_sl`, `Ca_sr`) and calsequestrin (`Csqn`). `RL1` and
`RL2` give `Ca_jn` and `Ca_sl` an exponential update from the rate and the
analytic self-derivative. SR calcium and calsequestrin are advanced together.

SR calcium and calsequestrin exchange calcium much faster than the step. A
separate update scales the step of each by its own factor, so what leaves one
no longer enters the other, and the SR calcium drifts. The two therefore take
one linearly implicit Euler step, `(I − dt J) Δy = dt r`, with the analytic
2×2 Jacobian `J` of their rates (`coupledPairStep`, declared by
`coupledPairSupport`). `TWorldcompactBatched` does the same; its
[README](../TWorldBatched/README.md) has the study that isolates the pair.

## Accuracy against the step

One cell (`myocyte`), one beat, peak Ca_i against the scalar model
(4.650e-4 mM, action potential duration 316 ms):

| Step | `RL1`, separate updates | `RL1`, pair | `RL2`, separate updates | `RL2`, pair |
|---|---|---|---|---|
| 1 µs | +2.1% | 0.0% | +0.1% | 0.0% |
| 10 µs | +21% | −0.2% | +6.5% | −0.1% |
| 50 µs | +84% | −1.4% | +49% | −0.7% |
| 100 µs | +114% | −2.9% | +84% | −1.5% |

With the pair, the action potential duration stays within 2 ms of the scalar
model at every step. Host and CUDA device give the same values. Check the
step against the scalar model before using it for another protocol.

## Approximation in the self-derivatives

In `Grandi_2011FastStates.H` (`GrandiFastStateSelfDerivatives`, `d.Ca_jn` and
`d.Ca_sl`), the self-derivatives of `Ca_jn` and `Ca_sl` leave out the
dependence of the sarcolemmal calcium currents on the state, and are up to 6%
(`Ca_jn`) and 1% (`Ca_sl`) from the full derivative. The update is consistent
for any value of the self-derivative, and the result does not depend on this:
with the full derivative (finite differences) peak Ca_i changes by less than
0.01% of its value at steps up to 100 µs with `RL1`. The self-derivatives of
`Ca_sr` and `Csqn` and the two cross-derivatives of the pair agree with
finite differences to 1e-9.
