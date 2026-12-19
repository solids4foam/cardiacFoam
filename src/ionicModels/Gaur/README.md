# Gaur

Pig ventricular myocyte model of Gaur et al. (2021), PLOS Computational
Biology, [doi:10.1371/journal.pcbi.1009137](https://doi.org/10.1371/journal.pcbi.1009137),
converted from the published CellML. `Gaur` is the scalar model and
`GaurBatched` (`GaurcompactBatched`) the batched one; both use the same
equations, and the CUDA path uses the batched kernel.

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
`Bcai2`). The two-step calcium transient of pig myocytes comes from the two
releases.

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
`cai2` balance. With troponin feedback it also leaves out the
troponin flux of the region. Gaur results therefore
differ from those of the published model.

### Calcium signal

The calcium that tension models, ionic templates and `eikonalToionicWave`
read (`Cai`) is the volume average of the two regions,

    Cai = vmyo1frac·cai + (1 − vmyo1frac)·cai2

the quantity the paper compares with measured [Ca²⁺]ᵢ. Each cell uses its
own `vmyo1frac`, so `ionicConstantOverrides` apply. The t-tubular `cai`
alone is not the calcium of the cell.

## Troponin feedback

Gaur takes the troponin binding rate of one Land model driven by the
averaged `Cai`, as `TNNP` does. In `constant/activeTensionProperties`:

    activeTensionModel  LandNiederer;
    troponinFeedback    yes;

- Troponin leaves the rapid buffers `Bcai` and `Bcai2`.
- The calcium bound, `trpnmax·dTRPN/dt` over the whole cytosol, is taken
  from each region in proportion to its calcium:

      J_trpn,k = trpnmax · dTRPN/dt · cai_k / cai_avg

  Since `vmyo1frac·cai + (1 − vmyo1frac)·cai2 = cai_avg`, the volume
  average of the two fluxes is `trpnmax·dTRPN/dt`, the bound calcium of
  the published buffer and of `TNNP`.

Why the split: during the upstroke `cai` rises while `cai2` is still at
rest. The same flux taken from both regions would take from `cai2` calcium
it does not hold; the split takes almost none from a region at rest.
Without feedback the rapid buffers are the published ones.

This runs in a shared cell system with the ionic model, with `Gaur` or the
per-cell host path of `GaurBatched`; the whole-batch and CUDA kernels of
`GaurBatched` do not take the rate.

Land 2017 is fitted to human data. Its troponin binding (`ca50 = 0.805` µM,
Hill coefficient 2) differs from Gaur's rapid buffer (`kmtrpn = 0.5`
µM, Hill coefficient 1), so with feedback the diastolic calcium and the
transient change: pre-pace the coupled cell and compare its averaged
transient with the published one before using it.
