# electroCouplers

The couplers that pass data between electrical domains, and the interfaces the domains expose to them.

## What's available

- Coupling endpoints (`electroDomainCouplingEndpoints.H`): `tissueCouplingEndpoint`, implemented by the myocardium; and `networkCouplingEndpoint`, implemented by the Purkinje network.
- `electroDomainCoupler`: the base class for couplers. A coupler is selected by `type` in the `coupling` sub-dictionary of a network entry of `conductionSystemProperties`, independently of the network's `conductionSystemSolver`; the fields it writes are named after that entry (`lastObservedTissueActivation.<network>`, `vmTemplateOffset.<network>`).
- The Purkinje–muscle junction (PVJ) family, which links the Purkinje network to the myocardium:
  - `pvjCoupler`, the family's base class, and `pvjMapper`, which finds the tissue cells at each junction and moves sources between the network and the tissue mesh;
  - `eikonalPvjCoupler`, `eikonalMonodomainPvjCoupler` and `reactionDiffusionPvjCoupler`. The last passes a resistive current,
    `(V_network − V_tissue) / R_pvj` in amperes with `R_pvj` in ohms, at each junction. In `couplingMode bidirectional` the
    network node loses that current from its volume `π ρ² L`, where `ρ` is `purkinjeFibreRadius` (default 20 µm) and `L` the node's control
    length, and the tissue receives the same current, so charge is conserved by construction. The
    [equations](#pvj-coupling-equation-reactiondiffusionpvjcoupler) are below.
  - `reactionDiffusionPvjCoupler` injects the current explicitly into `myocardiumDomain::sourceField_` or, with
    `pvjCouplingScheme implicit`, puts each cell's own tissue-voltage term on the myocardium `Vm` matrix diagonal,
    with either tissue `solutionAlgorithm`. In `couplingMode bidirectional` the tissue receives the current the
    network solved, so the scheme is explicit there.
  - `eikonalMonodomainPvjCoupler` takes the same `pvjCouplingScheme` choice; its anterograde transfer drives the
    junction current from a voltage template. Under `couplingMode bidirectional` it also gathers myocardial
    activation times back onto the network terminals (retrograde 3D-to-1D), as `eikonalPvjCoupler` does.
  - `pvjDelay` (s, default 0): the anterograde junction delay. `eikonalPvjCoupler` adds it to the terminal's activation time
    before seeding the tissue; `eikonalMonodomainPvjCoupler` starts the Purkinje action-potential
    template that much later. `reactionDiffusionPvjCoupler` refuses a non-zero value: its delay comes from `rPvj` and
    the junction load. Measured delays are about 3–13 ms (rabbit, dog).
  - `eikonalPvjCoupler` seeds the activation times of an eikonal myocardium and needs `myocardiumModel eikonal`.
    It drives no current, so a monodomain or bidomain myocardium uses `eikonalMonodomainPvjCoupler` or
    `reactionDiffusionPvjCoupler`.
  - `seedProfile` (`eikonalPvjCoupler`, default `front`): the seed time of the support
    cells. `flat` holds them at the terminal time; `front` adds `rho/c0` and `curvedFront`
    the source-free radial solution, with `rho` the metric distance to the terminal and
    `c0` that of the cell. A time away from the terminal depends on `pvjRadius` linearly for `flat`, through a
    logarithm for `front`, and not at all for `curvedFront`. The eikonal myocardium holds
    a seed until the equation reaches the cell earlier (first arrival), from the second
    outer iteration on, so it needs PIMPLE `nOuterCorrectors` of at least 2.

The bath has no coupler: `extracellularPotentialDomain` shares `phiE` with the myocardium directly.

## Coupling examples

The `coupling` sub-dictionary of a network entry of `conductionSystemProperties`:

```cpp
coupling
{
    type                    reactionDiffusionPvjCoupler;
    couplingMode            unidirectional;
    pvjCouplingScheme       implicit; // optional: explicit | implicit
    pvjRadius               6e-4;
    rPvj                    500.0;
}
```

```cpp
coupling
{
    type                    eikonalPvjCoupler;
    couplingMode            unidirectional;
    pvjRadius               6e-4;
}
```

`eikonalPvjCoupler` also implements `bidirectional`: it gathers myocardial activation times onto the network terminals.

## PVJ coupling equation (`reactionDiffusionPvjCoupler`)

Junction `i` at network node `k`:

```text
<Vm_3D>_i = sum_c w_c V_c Vm_c / V_s,i     V_s,i = sum_c w_c V_c over cells within pvjRadius [m³]
I_pvj,i   = (Vm_1D,k − <Vm_3D>_i) / R_i    [A], R_i = rPvj or pvjResistances [Ω]
tissue source_c  += w_c I_pvj,i / V_s,i    [A/m³]
network source_k -= I_pvj,i / (π ρ² L_k)   [A/m³], bidirectional mode only
```

`w_c` is the `pvjKernel` weight, `ρ` is `purkinjeFibreRadius` (default 20 µm,
the order of a Purkinje cell's radius) and `L_k` is half the length of the
edges meeting at node `k`. In bidirectional mode the network takes `Vm_1D,k`
at the new time level on its tree-solver diagonal against the tissue average
before the tissue solve, and the tissue receives that same current whatever
`pvjCouplingScheme` says, so the network node loses exactly the charge the
tissue gains every step. In unidirectional mode the network does not respond,
and `pvjCouplingScheme implicit` gives cell `c` the term
`w_c (Vm_1D,k − Vm_c) / (R_i V_s,i)` with its own new `Vm_c` on the myocardium
`Vm` matrix diagonal.

`pvjMapper` finds, for each PVJ location, all 3D cells within `pvjRadius`,
gathers the tissue `Vm` as a volume-weighted average and scatters the coupling
current back to those cells.

`pvjKernel` weights the cells within `pvjRadius` (`R`) of a terminal,
normalised by the discrete sum of `w|K|` over them:

```text
uniform   w = 1
linear    w = 1 - r/R
gaussian  w = exp(-4.5 r^2/R^2), truncated at R
cosine    w = (1 + cos(pi r/R))/2     (value and slope vanish at R)
```

`eikonalMonodomainPvjCoupler` shifts its voltage template at each junction to
the resting potential of the tissue there, so a quiescent node drives no
junction current, also where the junctions of one network meet different ionic
models. The shift is `<Vm_3D>_i` at the first time step of a cold start, after
any pre-pacing, and is kept for the whole run: start from tissue at rest, and
pre-pace an ionic model whose initial states are not settled. A restart reads it
from `vmTemplateOffset.<network>` and stops if that file is missing. With
`pvjCouplingScheme implicit`, `reactionDiffusionPvjCoupler` writes the junction
current the tissue received, `G (Vn' - <V'>)`, from the solved voltages.

## Folders

```text
src/electroModels/electroCouplers/
├── electroDomainCouplingEndpoints.H
├── electroDomainCoupler.{H,C}
└── pvjCoupler/
    ├── pvjCoupler.{H,C}
    ├── pvjMapper.{H,C}
    ├── eikonal/
    ├── eikonalMonodomain/
    └── reactionDiffusion/
```
