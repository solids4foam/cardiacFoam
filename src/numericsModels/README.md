# numericsModels

The discretisation pieces the tissue solvers share: how a sealed heart wall and a heart-bath interface are treated on the mesh. They depend only on OpenFOAM's finite-volume library, so they carry no knowledge of monodomain, bidomain or bath; the solvers call them.

## What's available

| File | What it does |
|---|---|
| `sealedWall/sealedWallPolicy` | which patches of a potential are sealed, the per-patch wall-gradient states (stock, sealed, value) a field's owner publishes, and the sealed-wall conormals it may publish for `hybrid` |
| `sealedWall/insulatedFaceConductivity` | face conductivity with zero values on sealed walls, so no current crosses them |
| `sealedWall/sealedWallLeastSquaresGrad` | gradient scheme `sealedWallLeastSquares`: least squares on the point-neighbour stencil without sealed-face values in wall cells, `leastSquares` elsewhere; with `hybrid`, tet and poorly conditioned cells also use the point-neighbour stencil, with the sealed condition `m.g = 0` as a fit row for each sealed face |
| `sealedWall/sealedWallLeastSquaresVectors` | the wall-cell least-squares vectors of one field, cached on its mesh |
| `boundaryCorrection/nonOrthogonalFixedValueFvPatchScalarField` | boundary condition `nonOrthogonalFixedValue`: a fixed value whose face normal gradient carries the boundary non-orthogonal correction, the cell value moved to the foot of the face normal with the registered cell gradient `grad(<field>)`; pair it with a wall-cell gradient that takes the wall values at the face centres, such as `sealedWallLeastSquares` or `correctedGauss` |
| `boundaryCorrection/correctBoundaryGradient` | wall values of a cell gradient, as Gauss gradients set them, with the correction of a `nonOrthogonalFixedValue` wall taken from the new gradient rather than the registered one, so that they do not lag one evaluation behind; used by `sealedWallLeastSquares` and `correctedGauss` |
| `gradient/correctedGaussGrad` | gradient scheme `correctedGauss`: Gauss with skewness-corrected face values (Syrakos et al. 2017), normalised by the tensor sum over faces of the area vector times the centre offset, with wall values at the face centres; by default it starts from the stored gradient, so one correction per outer iteration converges with the outer iteration to a gradient exact for linear fields |
| `interface/extracellularFaceConductivity.H` | face conductivity across the heart-bath interface: linear, harmonic, distance-weighted harmonic and conormal harmonic (header-only) |
| `interface/exposedPhiETrace` | value of the extracellular potential on a heart-bath face from two-sided flux continuity, and its use as the heart's boundary trace |
| `interface/interfaceGradient` | cell gradient of a potential whose normal derivative jumps across the heart-bath interface |
| `pureNeumann/compatibilityImbalance` | reports the discrete imbalance of a pure-Neumann potential equation, which its reference cell absorbs; the equation is not changed |
| `probedOperator/probedOperator` | a linear cell-to-cell operator stored as a sparse matrix by graph-coloured probing of the function that applies it, with its transpose |
| `diffusion/conormalStabilisation` | term added to a tensor Laplacian that makes the face-conormal magnitude its implicit coefficient, so the correctors converge when the conductivity is oblique to the faces; zero at convergence |
| `diffusion/boundedCorrectionGaussLaplacianScheme` | Laplacian scheme `boundedCorrectionGauss` (optional, chosen in `laplacianSchemes`): the two-point flux of `Gauss linear corrected` with its explicit tensor and non-orthogonal correction limited face by face, and scaled to zero near local extrema, so diffusion does not deepen a minimum or raise a maximum |
| `advection/facePeclet` | face Peclet number of an advection-diffusion operator with a tensor face diffusivity, and its log line |

## Folders

```text
src/numericsModels/
├── sealedWall/
├── boundaryCorrection/
├── gradient/
├── interface/
├── pureNeumann/
├── diffusion/
├── probedOperator/
└── advection/
```

## What this does not own

- The equations and their coupling: the solvers and domains in [electroModels](../electroModels/README.md).
