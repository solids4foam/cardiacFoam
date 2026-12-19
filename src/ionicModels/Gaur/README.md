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

Gaur takes the troponin binding rates of a Land model with one Land state
set per calcium region. In `constant/activeTensionProperties`:

    activeTensionModel  LandNiederer;
    calciumRegions      2;
    troponinFeedback    yes;

- Land region 1 reads `cai`, Land region 2 reads `cai2`; both read the same
  fibre stretch and stretch rate.
- Troponin leaves `Bcai` and `Bcai2`, and each balance subtracts
  `trpnmax·dTRPN_k/dt` of its own Land region inside the bracket.
- The active tension of the cell is
  `vmyo1frac·Ta1 + (1 − vmyo1frac)·Ta2`, with each cell's own `vmyo1frac`.

This runs with the scalar `Gaur` and `LandNiederer` in a shared cell system
(`activeTensionSignal electro` or `localCells`). `LandNiedererBatched` has one
region and stops at set-up with `calciumRegions 2`; `troponinFeedback yes`
with a one-region tension model stops at set-up for Gaur. The whole-batch and
CUDA kernels of `GaurBatched` do not take the rates. With `calciumRegions 2`
and `troponinFeedback no`, each Land region is driven by its own calcium and
Gaur keeps its rapid troponin buffers. Without `calciumRegions 2`, one Land
model is driven by the averaged `Cai`.

Why this coupling: troponin binds the calcium of its own region, and
thin-filament activation and crossbridge cycling are local to each
sarcomere. The myofibrils of the two regions work in parallel at the same
cell length, so their forces add by volume. With `cai = cai2` it reduces to
a single Land model.

Two alternatives were rejected:

- One Land model driven by the averaged `Cai`, returning one binding flux to
  both regions. During the upstroke `cai` rises while `cai2` is still at
  rest; the binding flux taken from `cai2`, after its calmodulin-only buffer
  factor (about 0.05), empties `cai2` within about 1 ms.
- One Land model with a troponin state per region and one set of
  crossbridges driven by the averaged troponin occupancy. It binds calcium
  locally, but averaging the occupancy before the nonlinear tropomyosin and
  crossbridge activation makes every crossbridge sense the troponin state
  of the whole cell.

Land 2017 is fitted to human data. Its troponin binding (`ca50 = 0.805` µM,
Hill coefficient 2) differs from Gaur's rapid buffer (`kmtrpn = 0.5`
µM, Hill coefficient 1), so with feedback the diastolic calcium and the
transient change: pre-pace the coupled cell and compare its averaged
transient with the published one before using it.
