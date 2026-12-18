# NiedererEtAl2011verification

The Niederer et al. (2011) slab benchmark, one tutorial per solver. The three
tutorials are siblings: each is a complete case with its own `Allrun`,
dictionaries, regression and README, on the same 20 x 3 x 7 mm slab with the
benchmark's corner stimulus, probe points and probe diagonal.

| tutorial | myocardium model | what it computes |
|---|---|---|
| [`monodomain`](monodomain/README.md) | `myocardiumModel monodomain`, TNNP (`TNNPcompactBatched`, `ODESolver { solver rushLarsen; }`) | `activationTime` from a published ionic model, with the benchmark's space/time convergence grid |
| [`bidomain`](bidomain/README.md) | `myocardiumModel bidomain`, same ionic model | the same, with the published intracellular and extracellular tensors or an equal-anisotropy set that reproduces the monodomain run |
| [`eikonal`](eikonal/README.md) | `myocardiumModel eikonal` | one steady solve of the activation time, with fibres along x or rotating across the slab and three wall treatments |

Every tutorial writes `activationTime` at the nine `system/Niedererpoints`
probes and along the `system/Niedererlines` diagonal, so the three solvers can
be compared point by point.

```bash
cd monodomain    # or bidomain, eikonal
./Allrun
```

Each tutorial has a `full`-tier regression:

```bash
CARDIAC_REGRESSION_BUILD_MODE=lightweight \
    ./tutorials/Alltest-full --only 'benchmarks/NiedererEtAl2011verification/*'
```
