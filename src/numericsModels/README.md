# numericsModels

The discretisation pieces the tissue solvers share: how a sealed heart wall and a heart-bath interface are treated on the mesh. They depend only on OpenFOAM's finite-volume library, so they carry no knowledge of monodomain, bidomain or bath; the solvers call them.

## What's available

| File | What it does |
|---|---|
| `sealedWall/sealedWallPolicy` | which patches of a potential are sealed, the per-patch wall-gradient states (stock, sealed, value) a field's owner publishes, and the sealed-wall conormals it may publish for `pointNeighbours` |
| `sealedWall/insulatedFaceConductivity` | face conductivity with zero values on sealed walls, so no current crosses them |
| `sealedWall/sealedWallLeastSquaresGrad` | gradient scheme `sealedWallLeastSquares`: least squares on the point-neighbour stencil without sealed-face values in wall cells, `leastSquares` elsewhere; with `pointNeighbours`, tet and poorly conditioned cells also use the point-neighbour stencil, with the sealed condition `m.g = 0` as a fit row for each sealed face |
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
| `diffusion/limitedCorrectionGaussLaplacianScheme` | Laplacian scheme `limitedCorrectionGauss` (optional, chosen in `laplacianSchemes`): the two-point flux of `Gauss linear corrected` with its explicit tensor and non-orthogonal correction limited face by face, and scaled to zero near local extrema, so diffusion does not deepen a minimum or raise a maximum |
| `advection/facePeclet` | face Peclet number of an advection-diffusion operator with a tensor face diffusivity, and its log line |

## Details

### Sealed-wall states (`sealedWallPolicy`)

Which boundary patches of a potential are sealed walls, and the per-patch
wall-gradient states the field's owner publishes for the
sealedWallLeastSquares gradient scheme.

The states live on the field's mesh as the labelIOList
`wallGradientPatches_<field>`, one entry per boundary patch:

- stock:  the patch takes no part in the wall-cell treatment;
- sealed: no current crosses the patch; its face values carry no data;
- value:  the patch value is a boundary datum of the potential.

The gradient scheme finds the states from its gradient name:
`grad(<field>)` and `grad(<field>.component(N))` both give `<field>`.

The owner may also publish the unit conormals `sigma n/|sigma n|` of the sealed
patches, as the volVectorField `wallConormals_<field>`; the `pointNeighbours`
option of `sealedWallLeastSquares` imposes the sealed condition with them.

### `sealedWallLeastSquares`

Least-squares gradient of a potential with sealed walls.

Cells without a sealed or value face use OpenFOAM's face-neighbour least
squares. A wall cell uses the point-neighbour least squares of
sealedWallLeastSquaresVectors, in which no sealed face value enters, so
the gradient takes no data from the walls the current cannot cross.

The per-patch states come from the field's owner through
sealedWallPolicy; the field is the one named in the gradient name. With
no sealed or value patch the result is leastSquares.

The `pointNeighbours` option is for tet and mixed meshes. A tet cell has only
four face neighbours, and on tets the face-neighbour fit can leave a Newton
solve unconverged in a few cells (cf. Syrakos et al., Int. J. Numer. Meth.
Fluids 83, 2017). With `pointNeighbours`, every tet cell, and every cell whose
face-neighbour fit has a condition number above `maxCondition` (default 100),
uses the point-neighbour fit. In such a cell each sealed face in the stencil
adds the sealed condition itself as a row of the fit, `m.g = 0` with `m` the
unit conormal the field's owner publishes; dropping those faces without the row
costs order of accuracy on tets. Other cells are as without `pointNeighbours`,
so on a mesh with no tet or poorly conditioned cell the result is the same.

Usage in gradSchemes:

```text
grad(Vm)                sealedWallLeastSquares;
grad(Vm.component(0))   sealedWallLeastSquares;
grad(activationTime)    sealedWallLeastSquares pointNeighbours;
grad(activationTime)    sealedWallLeastSquares pointNeighbours 50;   // maxCondition
```

### Wall-cell vectors (`sealedWallLeastSquaresVectors`)

Least-squares vectors of the wall cells of one field, cached on the mesh
under the field's name.

A wall cell has a face on a sealed or value patch. Its stencil is
OpenFOAM's point-neighbour stencil (centredCPCCellToCellStencilObject):
every cell sharing a vertex with it and every non-coupled boundary face
sharing a vertex with it. Faces of sealed patches are dropped; every
other entry is a row with weight 1/|d|^2, as in pointCellsLeastSquares.

Empty directions of a 1-D or 2-D mesh get unit weight. A wall cell is
numerically rank deficient when lambda_min <= 3 eps lambda_max.

### `nonOrthogonalFixedValue`

Fixed value whose face normal gradient carries the non-orthogonal
correction of the boundary face.

OpenFOAM's fixedValue takes the normal gradient of a boundary face as
(q_b - q_P)/(n.d), with d = C_f - C_P. That is the derivative along d,
not along n, unless d is normal to the face: on a boundary face whose
owner centre is not on the face normal through the face centre, the
flux carries an O(1) relative error, of random sign from face to face.
In a convergence study this gives an O(h) error confined to the first
cell layer, so about h^1.5 in L2 and h in Linf.

This condition corrects the cell value to the foot of the face normal,
P' = C_P + k with k = (I - n n).d:

```text
snGrad = (q_b - (q_P + k.grad(q)_P))/(n.d)
```

with grad(q)_P the cell gradient registered on the mesh under gradName
(default `grad(<field>)`), lagged to its last evaluation. The implicit
coefficient is that of fixedValue; the correction is explicit. Until the
gradient is registered (in the first evaluation of the gradient itself)
the correction is zero. A gradient scheme that sets the wall values of the
gradient from snGrad should use `correctBoundaryGradient`;
`sealedWallLeastSquares` and `correctedGauss` do.

The correction is only as good as the wall-cell gradient: with
leastSquares, which pairs the face-centre value with the normal vector
delta(), the wall-cell gradient is itself inconsistent. Use it with a
gradient that takes boundary values at the face centres, such as
sealedWallLeastSquares with the field's wall states published.

Usage:

```text
wall
{
    type        nonOrthogonalFixedValue;
    value       uniform 0;
    gradName    grad(activationTime);  // optional
}
```

### Wall values of a gradient (`correctBoundaryGradient`)

Sets the wall values as `gaussGrad::correctBoundaryConditions` does: the
tangential part from the patch values of the gradient, the normal part from
the patch normal gradient of the field. On a `nonOrthogonalFixedValue` patch
the correction `k.grad(q)_P` uses the gradient just computed, whatever the
patch's `gradName`; the registered one lags one evaluation behind.

When the scheme computes that gradient from the field alone, as
`sealedWallLeastSquares` does, the wall values are a function of the field
alone too, which a Newton solve of a residual that contains them needs.
`correctedGauss` starts by default from the stored gradient, so its result
stays a function of the previous one; with `start gauss` it is a function of
the field, equal to the converged corrected gradient only when `nCorr` is
large enough.

### `correctedGauss`

Gauss gradient with skewness-corrected face values, iterated towards the
consistent (converged) gradient, after Syrakos et al. (2017),
doi:10.1016/j.compfluid.2017.09.005.

The Gauss gradient (1/V) sum_f S_f q_f with linearly interpolated face
values is inconsistent (zeroth order) on skewed meshes, where the face
centre c_f is not on the line between the cell centres. Correcting the
face value with the interpolated gradient,

```text
q_f = q_f' + (c_f - c_f').(w grad(q)_P + (1 - w) grad(q)_N),
```

c_f' the point of the face plane on the line P-N, makes the gradient an
implicit function of itself. The fixed point is consistent (first-order
gradient, second-order operators built on it); a finite number of
iterations from the uncorrected Gauss gradient is not.

Three choices make the fixed point consistent on general meshes:

- normalisation: by the tensor T_P = sum_f S_f (c_f - c_P), which is exact
  for linear fields with exact face values, rather than by the volume;
  the two agree where the faces are planar (tensor, the default) or by
  V_P (volume)
- boundary values: a value patch (fixesValue) gives its face-centre
  value; any other non-coupled patch, whose patch value is not the field
  value at the face centre, gives the value its condition implies there,
  q_P + snGrad (n.d) + grad(q)_P.(d - n (n.d)) with d = c_f - c_P. Pure
  extrapolation q_P + grad(q)_P.d is not offered: a cell with fewer
  interior faces than dimensions then has no unique fixed point
- start: the stored gradient of the same name, when there is one (lagged,
  the default), so that one correction per call in an outer iteration
  converges with the outer iteration (Syrakos et al., eq. 22); or the
  uncorrected Gauss gradient (gauss)

Coupled patches (processor, cyclic) are corrected as internal faces.

Usage:

```text
gradSchemes
{
    // nCorr relax [tolerance] [keyword value ...]
    grad(q)     correctedGauss 1 0.5;
    grad(T)     correctedGauss 50 0.5 1e-8;
    grad(U)     correctedGauss 2 0.5 normalisation volume start gauss;
}
```

nCorr corrections per call, each under-relaxed by relax (0.5 is robust;
1 can diverge on tetrahedra), stopping early when the relative change
max|g_new - g|/max|g_new| falls below tolerance (default 0: never).

### Exposed-face trace (`exposedPhiETrace`)

Heart phiE exposed-face trace from the global phiE.

useExposedPhiETrace gives the heart patches that hold exposed faces the
fixedValue type; its owner calls it once, when it constructs the heart
phiE and before any gradient of it is evaluated, so that the
wall-gradient states and stencils are built from the final patch types.
setExposedPhiETrace writes the heart cells from the global phiE and, on
those patches, the two-sided flux-continuous face value.

### Interface gradient (`interfaceGradient`)

Cell gradient of a potential whose normal derivative jumps across the
heart-bath interface (the faces between cells with and without sigmaI).
Cells next to the interface use least squares on their own side, with the
face value from two-sided flux continuity (interfaceValue) on interface
faces; the face values use the tangential part of gradPrev. Every other
cell keeps fvc::grad.

### Probed operator (`probedOperator`)

A linear cell-to-cell operator C, given as a function x -> C x on the
cells of a mesh, stored as a sparse matrix by graph-coloured probing.

The sparsity pattern is a composition of cell-to-cell hops, outermost
first:

- face:  the cell and its face neighbours, across internal faces and
         every coupled patch;
- point: the cell and the cells that share a point with it; with a
         point-row set, only for the cells in the set, the face row
         for every other cell (a gradient whose point stencil is
         confined to some cells, e.g. the wall cells of
         sealedWallLeastSquares).
Columns that share no row get the same colour (distance-2 colouring of
the pattern), and C x_c with x_c the indicator of colour c gives every
entry of that colour. An operator whose stencil exceeds the pattern, or
that is not linear, is not reproduced: apply() then differs from the
operator, which the caller checks on a test field (applyAbs() gives the
scale of the difference).

Rows are stored on their owning processor with global column ids. The
pattern and the colouring are built on the master, in global cell order,
so the master holds nCells times the row length labels.

apply() and applyTranspose() exchange off-processor column values and
contributions with the processors that own them.

### Pure-Neumann potentials (`compatibilityImbalance`, `referenceCell`)

Discrete imbalance of a pure-Neumann potential equation: the sum of its
source and of its non-coupled boundary coefficients, which must vanish
for the singular system to have a solution. The equation is not changed.

The continuum problem is compatible. For a conservative operator with
insulated walls the imbalance is round-off; a non-zero value comes from
a non-conservative source, a wall that is not insulated, or unbalanced
surface currents. The reference cell of the solve absorbs it, so it is
reported, relative to the sum of the magnitudes of the same terms, every
time the equation is assembled.

`referenceCell` is the cell holding the reference point of a pure-Neumann
potential: the cell of mesh that contains p, on the one processor whose cell
contains it (-1 on the others). Fatal unless exactly one processor has such a
cell. Used by the heart-only bidomain phiE and by the heart+torso conductor.

### Conormal stabilisation (`conormalStabilisation`)

Term added to the Laplacian of a potential with a tensor face
conductivity Gf so that its non-orthogonal and cross-diffusion correctors
converge when the conductivity is oblique to the faces:

```text
fvm::laplacian(dk, psi) - fvc::laplacian(dk, psi),
dk = |Gf & n| - n & Gf & n
```

The implicit face coefficient of the stabilised operator is the conormal
magnitude |Gf & n|. The term vanishes at convergence of the correctors,
and dk is zero on faces whose normal is a principal direction of Gf.

### `limitedCorrectionGauss`

Gauss Laplacian of a scalar with a tensor (or scalar) face conductivity
whose explicit correction is limited so that a local extremum of the
field is not deepened by diffusion.

The face flux of the stock scheme (Gauss linear corrected) is

```text
F_f = alpha_f (psi_N - psi_P) + c_f & grad(psi)_f,

alpha_f = (S_f & gamma_f & n_f) deltaCoeffs_f,
c_f     = S_f & gamma_f - (S_f & gamma_f & n_f) (n_f - k_f),
```

with k_f the non-orthogonal correction vector (zero with an uncorrected
snGrad) and grad(psi)_f the linear interpolate of the cell gradients.
The first term is the implicit two-point flux; c_f & grad(psi)_f holds
both explicit corrections (tensor and non-orthogonal).

This scheme keeps the two-point flux and replaces the explicit correction
with a limited value of the two one-sided values

```text
q_P = c_f & g_P,  q_N = c_f & g_N,
```

where g is the cell gradient (gradSchemes entry grad(psi)) scaled by

```text
phi_P = min(1, r_P/band),
r_P   = min(psi_P - min_S psi, max_S psi - psi_P)/(max_S psi - min_S psi)
```

over the cell-point-cell stencil S of P (boundary faces included):
zero at a local minimum or maximum, one away from it, continuous in psi
for band > 0. band = 0 (the default) only zeroes it at extrema. The
limiter is zero when q_P q_N <= 0:

```text
MC       sign(q_P) min(2|q_P|, 2|q_N|, |w q_P + (1-w) q_N|)
vanLeer  2 q_P q_N/(q_P + q_N)
minmod   sign(q_P) min(|q_P|, |q_N|)
linear   w q_P + (1-w) q_N with no extremum test: the stock
         correction, for checking
```

with w the linear interpolation weight; MC returns the stock value where
q_P/q_N lies between about 1/3 and 3. On a non-coupled boundary face
the correction is c_f & g_P.

At a local extremum every correction flux of the cell is zero and the
two-point fluxes point towards it, so diffusion does not deepen it. With
band = 0 the switch is discontinuous and a cell next to an extremum can
still pass it in one step; band > 0 makes the correction go to zero
continuously as the cell approaches the extremum
(after Sharma and Hammett, J. Comput. Phys. 227 (2007) 123, who limit
the transverse flux only). With implicit Euler and converged correctors
the global minimum and maximum of psi are not exceeded by diffusion;
with a lagged correction or a two-step time scheme this is not proved.

Selected in fvSchemes:

```text
laplacianSchemes
{
    default         limitedCorrectionGauss linear corrected MC 0.25;
}
```

The last number is the band, in [0, 0.5]; it may be left out (0).

The snGrad scheme must be corrected or uncorrected.

Like the snGrad scheme limited corrected, it limits only the explicit
correction; unlike it, the limit depends on the field's local extrema.
It is unrelated to the bounded convection schemes (bounded Gauss), which
subtract the continuity error and limit nothing.

The face-flux correction is stored as a raw pointer or a unique_ptr
depending on the OpenFOAM version (v2412).

### Face Peclet number (`facePeclet`)

Face Peclet number of an advection-diffusion operator with face
advective flux phi and tensor face diffusivity Gf:
    Pe = |phi|/(gamma |Sf| nonOrthDeltaCoeffs),  gamma = n & Gf & n
the ratio of the advective to the stock implicit diffusive face coefficient
n & Gf & n; conormal stabilisation raises the implicit coefficient above it.
Above 2 a centred or higher-order convection scheme is no longer bounded
by the diffusion, and the solution is under-resolved on that face.
reportFacePeclet logs its maximum, mean and the share of internal faces
above 2.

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
