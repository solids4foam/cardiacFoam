# bathBidomainInterfaceMetrics

Compute manufactured heart, bath, interface, and exterior-boundary diagnostics
from a serial or reconstructed bath-bidomain result.

```bash
bathBidomainInterfaceMetrics -latestTime
```

The case must contain `phiE`, `VmGlobal`, and `sigmaTotal` at the selected time plus
`myocardium` and `bath` cellZones. Output is written to:

```text
postProcessing/bathBidomainInterfaceMetrics.csv
```

Cell norms are volume weighted and interface/boundary norms are area weighted.
One-sided interface fluxes are reconstructed independently on each side from
a quadratic fit to same-material cell values;
the reported flux jump therefore tests constitutive reconstruction rather than
merely restating the conservative assembled face flux.
The utility also reconstructs the intracellular interface leakage
`Gi*grad(Vm + phiE).n`, whose manufactured value is zero.

The assembled current density is the face flux of
`fvm::laplacian(Sef, phiE)`, with `Sef` the face conductivity of the
heart+bath conductor (`passiveConductor`) and the standard cell gradient of
`phiE` in its corrections: the flux of the `distanceWeightedHarmonic`
operator. Under `conormalHarmonic` the solver's corrections use the
jump-aware gradient, which the utility does not apply, so the CSV carries no
interface option.
Under `electrodePair` no Dirichlet patch fixes the level of `phiE`, so the
computed and exact fields are compared after removing each one's
volume-weighted mean; under `groundElectrode` they are compared as they are.
Gradients are fitted on two point-neighbour layers next to the interface.

## Options

- `-writeFaceErrors`: also write the signed per-face error of the assembled
  flux to `postProcessing/bathBidomainFaceErrors.csv`.
- `-exactFields`: replace `phiE`, in cells and on boundary faces, by the
  manufactured solution before the diagnostics, which separates the interface
  discretisation from the solve and coupling error. The boundary conditions
  are not re-evaluated, so that the exterior-boundary columns use the exact
  values too. `VmGlobal` stays the solved field: the assembled face current,
  flux jump and regional potentials are exact-field results, the intracellular
  leakage columns are not. The output files end in `ExactField.csv`.
