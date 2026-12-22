# Gaur

Pig ventricular myocyte model of Gaur et al. (2021), PLOS Computational
Biology, [doi:10.1371/journal.pcbi.1009137](https://doi.org/10.1371/journal.pcbi.1009137),
converted from the published CellML. `Gaur` is the scalar model and
`GaurBatched` (`GaurcompactBatched`) the batched one; both use the same
equations, and the CUDA path uses the batched kernel.

## Tissue types

The CellML equations (`GaurinitConsts`) give one porcine baseline for any
`tissue`. Differences between endocardial, mid-myocardial, epicardial or
named regions come only from `ionicConstantOverrides`.

## Two cytosolic calcium regions

The model splits the cytosol into two regions, each with its own calcium
state:

| State | Region | Volume | Calcium source |
| --- | --- | --- | --- |
| `cai` | t-tubular | `vmyo1 = vmyo1frac·vmyo`, `vmyo1frac = 0.4` | subspace `cass` (`Jdiff`), fed by the fast junctional release |
| `cai2` | non-t-tubular | `vmyo2 = vmyo − vmyo1` | slower release `Jrel2` from `cacsr`, triggered by `Rel2` |

The regions exchange calcium through `Jgap = (cai − cai2)/tau_gap`, with
`tau_gap = 3` ms. Each region buffers calcium on calmodulin and troponin
(`trpnmax = 0.07` mM, `kmtrpn = 0.0005` mM) in rapid equilibrium (`Bcai`,
`Bcai2`). With `troponinFeedback yes` and a Land tension model,
troponin leaves both rapid buffers and binds at the rate Land returns; the
bound calcium (`trpnmax` times that rate) is taken from `cai` and `cai2` in
proportion to `cai_k/cai_avg`. The two-step calcium transient of pig
myocytes comes from the two releases.

## Published calcium

Troponin, at the same concentration in both regions, holds 40 % of the
cell's troponin in `cai` and 60 % in `cai2`. Gaur therefore publishes as
`Cai` the volume average `cai_avg = vmyo1frac·cai + (1 − vmyo1frac)·cai2`
(the published model's `cai_avg`, compared there with fura-2 transients),
on the host and on the device. A tension model with one troponin state
then binds the calcium of the whole cell: its troponin is closer to the
volume mix of two regional troponin pools than with `cai` or `cai2` alone.
Pig calcium is lower than human, so the tension of a human-calibrated Land
model is lower too; calibration for pig is not part of the model.

## Differences from the published model

### Gap flux into `cai2`

In the published model `d(cai)/dt` loses `Jgap` while `d(cai2)/dt` gains
`Jgap·vmyo2/vmyo1`. The brackets of the two balances are rates of total
(free and buffered) calcium per region volume, so total cytosolic calcium
changes through the gap at

    vmyo1·(−Jgap) + vmyo2·(Jgap·vmyo2/vmyo1) = Jgap·(vmyo2² − vmyo1²)/vmyo1

which is `0.5·vmyo·Jgap` for `vmyo1frac = 0.4`. Calcium is created whenever
`cai` exceeds `cai2` and destroyed whenever `cai2` exceeds `cai`, and the
sarcolemmal fluxes must remove that excess at steady state.

Here the gap flux enters `cai2` as `Jgap·vmyo1/vmyo2`, so the calcium that
leaves one region arrives in the other. No other term is changed. The
release trigger `Rel2`, the net calcium influx that opens `Jrel2`, keeps
`Jgap` unscaled as published, so it does not equal the bracket of the
`cai2` balance. Gaur results therefore
differ from those of the published model.
