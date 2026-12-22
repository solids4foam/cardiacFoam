# verificationModels

Built-in verification: verifiers that compare a run with a manufactured solution and report the error. They are runtime-selected like every other model, so verification runs in the normal solver.

## What's available

| Folder | Verifiers |
|---|---|
| `monodomainVerification/` | `manufacturedFDAMonodomainVerifier`, `manufacturedGraphVerifier`, `manufacturedAnisotropicMonodomainVerifier`, `manufacturedShellMonodomainVerifier` |
| `bidomainVerification/` | `manufacturedFDABidomainVerifier`, `manufacturedShellBidomainVerifier` |
| `bathBidomainVerification/` | `manufacturedFDABathBidomainVerifier`, `manufacturedShellBathBidomainVerifier` |
| `eikonalVerification/` | `manufacturedEikonalVerifier`, `manufacturedShellEikonalVerifier`, `manufacturedRadialEikonalVerifier` |
| `ecgVerification/` | `manufacturedPseudoECGVerifier`, `manufacturedEikonalECGVerifier`, `manufacturedLeadFieldECGVerifier`, `manufacturedShellLeadFieldECGVerifier` |
| `coupledVerification/` | `coupled1D3DMonodomainVerifier` |
| `electromechanicsVerification/` | `manufacturedElectromechanicsVerifier` |

Cases that run them are in [tutorials/manufacturedSolutions](../../tutorials/manufacturedSolutions/README.md). The `manufactured*Reference.H` headers are generated from the sympy generators of the [cardiac-mms](https://github.com/svcHeidi/cardiac-mms/blob/v1/README.md) repository; edit the generator, not the header ([overview](../../docs/manufactured-solutions.md)).

## Verifiers

### `manufacturedAnisotropicMonodomainVerifier`

Boundary-compatible manufactured reference solution for the monodomain
equation with a constant, fully populated anisotropic conductivity tensor.

The spatial factor

```text
F = sin^2(pi*x) sin^2(pi*y) sin^2(pi*z)
```

has zero gradient on every face of the unit cube.  It therefore satisfies
the homogeneous-flux boundary condition for any constant tensor.  The
continuous PDE source is evaluated from the analytic Hessian; no discrete
finite-volume operator is used to manufacture the source.

The solver adds +source to the right-hand side and the FDA ionic model
contributes -Cm dV/dt + beta V/chi, so the source is beta V - div(K grad V).

### `manufacturedShellMonodomainVerifier`

Manufactured monodomain verifier on the spherical shell r1 < |x| < r2,
sealed on both spheres: V = sqrt(1 + t) F with n.G grad(F) = 0 on each
sphere, G full and rotating through the wall (written cell-wise as
0/Conductivity by setManufacturedFields), and the FDA ionic closure.
Fields from manufacturedShellMonodomainReference.H.

The FDA ionic model contributes -Cm dV/dt + beta V/chi, so the source is
beta V - div(G grad V).

### `manufacturedFDABidomainVerifier`

Manufactured FDA bidomain reference solution: phi_e = -k V_m + c and
phi_i = V_m + phi_e on the FDA monodomain field V_m = sqrt(1 + t) F_d
(monodomainVerification/manufacturedFDAReference.H), with
c = phi_e,ref + k V_m(x_ref, t).

### `manufacturedShellBidomainVerifier`

Manufactured heart-only bidomain verifier on the spherical shell
r1 < |x| < r2, sealed on both spheres: phiI = sqrt(1 + t) Fi and
phiE = sqrt(1 + t) Fe with n.Gi grad(Fi) = 0 and n.Ge grad(Fe) = 0 on each
sphere, Gi and Ge full, unequal and rotating through the wall (written
cell-wise as 0/ConductivityIntracellular and 0/ConductivityExtracellular
by setManufacturedFields), Vm = phiI - phiE and the FDA ionic closure.
The phiE equation takes the manufactured source, sampled at cell centres
with its volume-weighted mean removed so that the pure-Neumann phiE
system is compatible on the mesh; the solver applies no projection of
its own. Fields from manufacturedShellBidomainReference.H.

The source is beta V - div(Gi grad phiI). phiE is fixed up to a constant: the
exact field is shifted by the volume mean of the error.

### `manufacturedFDABathBidomainVerifier`

Manufactured FDA bath bidomain reference solution: a heart slab
0 <= x <= 1 between bath slabs, grounded on x = -1, with the current
alpha into x = 2.

The `fdaBathVariant` key selects the boundary variant and the error metric:
`groundElectrode` (phiE = 0 at x = -1, I_E = +alpha at x = 2) or
`electrodePair` (I_E = -alpha at x = -1, +alpha at x = 2). With the electrode
pair the exact phiE is defined up to an arbitrary C(t), so phiE and phiI are
compared after shifting both fields to zero volume-weighted mean. The keys k
and alpha are read from the `verificationModel` dictionary.
It pairs with the ionic model `bathBidomainFDAManufactured`, selected by
name (there is no `bath` switch). Its state `u3 = -alpha*x/se` carries the
extracellular surface current along the bath boundary: `preProcess` sets the
initial `u1`, `u2` and `u3`, and the model keeps the rate of `u3` at zero.

### `manufacturedShellBathBidomainVerifier`

Manufactured bath bidomain verifier on the bath shell: the heart shell
r1 < |x| < r2 (cellZone myocardium) coupled every step (torsoCoupling
bath) to the bath ball bloodPool and the outer bath r2 < |x| < r3
(cellZones bloodPool and bath). The intracellular space is sealed on both
spheres and the extracellular current is continuous through Ge on the
heart side; Gi and Ge are full, unequal and rotating through the wall,
the bath conductivity varies in each bath zone. The outer sphere is
insulated or grounded at c0. Fields from
manufacturedShellBathBidomainReference.H
(bath_shell_bidomain_mms.py).

Keys of verificationModel:

```text
N               24;          // cells per unit length, for the file name
outerClosure    insulated;   // insulated or grounded
parameterSet    default;     // default, or alternate (common mode on)
electrodePositions           // required; surface* are the body surface
{
    surface1    (1.2228 0.8015 -0.1527);
    pool        (0.1131 -0.0733 0.2117);
}
```

The Vm equation takes the applied current beta Vm - div(Gi grad phiI) and
the phiE equation the manufactured source of each zone at the cell
centres; with the outer sphere insulated their volume-weighted mean over
heart and bath is removed, so the pure-Neumann system is compatible on
the mesh, and phiE is compared after removing the volume mean of its
error. With the outer sphere grounded the source is used as it is and
phiE is compared as it is. At each electrode the solved phiE of the cell
that holds it is compared with the exact phiE at the cell centre (rows
`phiE*_electrode_<name>`, and `phiE*_bodySurface` over the `surface*`
electrodes); the exact value at the point is written beside it.

The verifier needs sealedHeartBoundary true, the 3D
monodomainFDAManufactured ionic model, the conductivities written by
setManufacturedFields, and the outer patch insulated (no fixedValue
patch of phiE) or grounded at c0 (every non-coupled patch of phiE
fixedValue c0).

### `manufacturedEikonalVerifier`

`writeErrorField` (default off) writes the signed cellwise activation-time
error as a volScalarField into the current time directory, for correlation
with the mesh-quality fields of `checkMesh -writeAllFields`. The bulk and
boundary-adjacent error norms are both normalised by the total mesh volume, so
total^2 = bulk^2 + boundary^2.

### `manufacturedShellEikonalVerifier`

Manufactured eikonal verifier on the spherical shell r1 < |x| < r2, sealed
on both spheres: activation time psi with n.M grad(psi) = 0 on each sphere,
M = G/(chi Cm) with G full and rotating through the wall (written cell-wise
as 0/Conductivity by setManufacturedFields), and the manufactured source
that makes psi the solution of
-div(M grad psi) + c0 sqrt(grad psi . M grad psi) = 1 + S.
The sealed problem fixes psi up to a constant, so the cells whose centre
lies within rPin of the stimulus point are pinned to the exact psi (the
nearest cell when none lies within rPin); no patch imposes an exact value.
With initialiseExact the nonlinear iteration starts from the exact field,
and pinnedRadius replaces rPin. Fields from
manufacturedShellEikonalReference.H.

### `manufacturedRadialEikonalVerifier`

Eikonal verifier with an exact solution and no manufactured source: a held
ball of radius R inside a sealed sphere of radius Ro = L + R, with a constant
conductivity sigma Q diag(a^2) Q^T that stretches both into ellipsoids (Q is
a rotation by angle about (1, 1, 1)). The first-arrival release stays on for
the deposited junction seeds, so the case exercises the production path.

Entries of the verificationModel dictionary: wallThickness (L), ballRatio
(R/L), terminalTime, sigma, axes and angle. A conduction network whose coupling
is an eikonalPvjCoupler seeds the ball at terminalTime with its seedProfile
(flat, front or curvedFront), and needs a pvjRadius equal to R, no pvjDelay and
axes (1 1 1). Without a coupler the verifier holds the ellipsoid with its own
seedProfile: flat (at terminalTime) or exact (at the exact field, stopping at
half its radius where the field is singular towards the centre).

Exact source-free eikonal solution around a held ball in a sealed sphere,
in s = r/L with L = Ro - R, a = R/L, b = a + 1 and Pe = c0 L/sqrt(m):
(w' + 2 w/s)/Pe = w - 1, w(b) = 0, where w = V dpsi/dr and V = c0 sqrt(m).
The generator radial_eikonal_mms.py of the cardiac-mms repository
(<https://github.com/svcHeidi/cardiac-mms>) derives it and tests these
samples.

### `manufacturedPseudoECGVerifier`

Pseudo-ECG manufactured verifier.

domain cube (default): the manufactured field on the unit cube with the
uniform conductivity of the first cell, tensor-product Gauss-Legendre.

domain shell: the sealed spherical-shell field of
manufacturedShellMonodomainReference.H on r1 < |x| < r2 with its
conductivity G(x), spherical tensor rule of order q: q Gauss-Legendre
nodes in r (Jacobian r^2), q in mu = cos(theta), 2q trapezoid nodes in
phi. Electrodes must lie outside the outer sphere.

### `manufacturedEikonalECGVerifier`

Manufactured verifier for eikonal template-surrogate ECG.

domain cube (default): Vm = U(t - psi) with psi = exp(k.x) on the unit
cube and the uniform conductivity of the first cell, tensor-product
Gauss-Legendre.

domain shell: Vm = U(t - psi) with psi, grad psi and the conductivity
G(x) of manufacturedShellEikonalReference.H on r1 < |x| < r2, spherical
tensor rule of order q: q Gauss-Legendre nodes in r (Jacobian r^2), q in
mu = cos(theta), 2q trapezoid nodes in phi. psi, G grad psi and the
kernel are evaluated once per order; each sample is then the sum over
the nodes of the kernel weight times U'(t - psi). Electrodes must lie
outside the outer sphere.

psi scales as 1/c0; the shell family is exact for any c0.

### `manufacturedLeadFieldECGVerifier`

Lead-field ECG verifier against the slab, layered and wallCurrent references
(manufacturedLeadFieldECGReference.H), with the channels of
leadFieldECGVerifierBase.

Keys of verificationModel:

```text
reference   slab;    // required: slab, layered or wallCurrent
layerInterfaces (-0.5 1.5);  // layered only, required: xL < 0, xR > 1
```

slab and wallCurrent need an insulated conductor: no ground or surface-current
patches. wallCurrent is the slab with Vm given a wall slope, so that the wall
layer n.Gi grad(Vm) of the source is non-zero; the myocardium solver does not
solve its Vm, so only the static rows (exact Vm) verify it. layered is pinned
(no ground patches); it takes alpha from the surface-current patches of the
conductor (faces normal to x, current times n_x equal to alpha on every face,
no net current; none for alpha = 0) and the layer conductivities from its torso
cells, which must each lie in one layer with one isotropic value per layer. All
prescribe no fields: their conductivities are those of the case.

Exact passive-conductor references of manufacturedLeadFieldECGVerifier.

slab: heart 0 < x < 1 between torso slabs, insulated outer boundary,
Gi and Ge uniform with no xy or xz components, and
    Vm  = sqrt(1+t) cos(pi x)                      (heart)
    phi = -k sqrt(1+t) cos(pi x) + C               (heart)
    phi = -k sqrt(1+t) + C   (x < 0),   k sqrt(1+t) + C   (x > 1)
with k = Gi_xx/(Gi_xx + Ge_xx) and C = k sqrt(1+t); the verifier's gauge
removes C.

layered: the slab with each torso side split at x = xL < 0 and
x = xR > 1 into two layers of isotropic conductivity, and the current
density -alpha along x entering through the surface currents -alpha on
the x = min face and alpha on the x = max face. The potential is the
slab's plus the piecewise linear
    alpha R(x),   R(x) = integral from 0 to x of dx'/sigma(x')
with sigma = (Gi + Ge)_xx in the heart and the layer conductivity in
the torso: continuous, with current -alpha in every layer. Vm is the
slab's.

wallCurrent: the slab with Vm = sqrt(1+t) (cos(pi x) + x/2), so that
n.Gi grad(Vm) is non-zero on both walls; phi = -k Vm + C in the heart
and the wall values in the insulated torso slabs (zero total current).

### `manufacturedShellLeadFieldECGVerifier`

Lead-field ECG verifier on the spherical shell (heart shell between the
bath zones bloodPool and bath), with the channels of
leadFieldECGVerifierBase, against one of two solutions (key solution):

- transmission (default): the lead-field conductor transmission solution
  of shell_mms.py, Vm sealed on both spheres;
- bathShell: the bath shell of bath_shell_bidomain_mms.py with the outer
  sphere insulated. Its Vm is the bath-coupled one, whose intracellular
  wall current n.Gi grad(Vm) = -n.Gi grad(phiE) is non-zero, and its phiE
  is the potential of the two-way torsoCoupling bath solve: with phi_i
  sealed, the lead-field conductor (Gi + Ge in the heart) with the source
  Vm and the solution's phiE source has the same solution. The static
  channels therefore compare the lead field on the bath shell's exact Vm
  with the exact potentials the bath solve is verified against.

The conductor must be pinned, with no ground or surface-current
patches, and its zones, Gi, Ge and torso conductivity
must be those of the solution at the cell centres.
writeManufacturedFields (setManufacturedFields) writes them:
0/ConductivityIntracellular, 0/ConductivityExtracellular and
0/bodyAndOrgansConductivity (the outer-bath formula in the myocardium,
where the conductor does not read it), each cell with the formula of its
cellZone. The phiE source of the solution and its exact outward current
on the outer boundary enter both static channels as one extra source,
without its volume mean: the direct solve adds it to b, the lead field
adds sum z_e V s.

### Lead-field channels (`leadFieldECGVerifierBase`)

The channels and error norms shared by the lead-field ECG verifiers
(manufacturedLeadFieldECGVerifier: slab and layered;
manufacturedShellLeadFieldECGVerifier: the spherical shell). At each
sample and electrode it compares:

- leadField: the lead-field channel of the torsoECG domain with
  torsoCoupling leadField (z_e^T b(Vm_h) + c_e);
- direct: a direct forward solve A phi = b of the same conductor on
  Vm_h, with the same boundary values and reference, with the assembled
  matrix through PETSc (conductorLinearSolve, fvSolution entry
  leadFieldDirect), sampled in the electrode cell; b is the residual of
  the system assembled at phi = 0 (heart source, surface currents, ground
  values, pin) and the true residual of the system assembled at the
  result is fatal above the residualTolerance of leadFieldDirect;
- exactPoint, exactCentroid: the exact potential of the reference at the
  electrode and at its cell centroid, for the exact Vm;
- leadFieldStatic, directStatic: the lead field and the direct solve
  applied to the exact Vm at the heart cell centres;
- phiStatic: the error of the directStatic potential field against the
  exact potential at the cell centres, over the whole mesh, the heart,
  the torso, the interface band (verificationUtils::interfaceBandCells)
  and the surface (verificationUtils::boundaryAdjacentCells): mean |e|
  and volume-weighted RMS over the volume of the region (not of the
  mesh, as verificationUtils::computeMaskedNorms) and maximum, the
  largest over the samples; the cell of the largest error is logged.

With a pinned reference the exact potential is shifted to equal the
reference value at the centroid of the pinned cell.

Writes postProcessing/`manufacturedLeadFieldECG_<domain>.dat` (samples)
and `manufacturedLeadFieldECGSummary_<domain>.dat` (rows name L1 L2 Linf
over samples, per electrode and as the per-sample maximum over the
electrodes).

The direct solve uses the fvSolution entry leadFieldDirect (solver
petsc, residualTolerance, options), set up once for the run.

### ECG error statistics (`ecgErrorStatistics`)

Per-electrode error statistics of a manufactured ECG verifier: the error
of the numeric trace against a quadrature reference, against each coarser
quadrature check, and the distance between each check and the reference.
Each is accumulated as L1 sum, L2 sum of squares and L-infinity over the
samples, and written as the per-electrode table of the summary file.

Used by manufacturedPseudoECGVerifier and manufacturedEikonalECGVerifier.
The lists are sized for the number of checks and electrodes the verifier
reports, and add() must be given that number of checks.

### `coupled1D3DMonodomainVerifier`

Verifier for the coupled 1D-3D manufactured monodomain problem. The
tissue field is V3 = sqrt(1 + t) F3 (tissueField box: the FDA cube
field; shell: the sealed-shell field) and the graph field is
V1 = sqrt(1 + t) cos(pi (x - xOrigin)).

reference discrete (self-consistency check): the junction
forcing is built with a second pvjMapper, so map errors cancel and only
the feedback of the discretisation error through the junction is seen.

reference continuum: the junction forcing is the continuum source of
pvjContinuumReference, normalised over the tissue part of the support
and averaged over each cell; the graph forcing uses the continuum
gathered voltage. The discrete map's error then reaches the solution.
The forcing is evaluated at the new time level t0 + dt of each phase,
so the staggered lag between graph and tissue is not reproduced.

Both references write, under verification/, the map and local files
below; continuum mode also writes the steps file:

  coupled1D3DMonodomain_map.csv      discrete map vs continuum map of
                                     every diagnostic kernel at t = 0
  coupled1D3DMonodomain_steps.csv    per step: junction charge leaving
                                     the graph (from its own budget) and
                                     entering the tissue (from the
                                     deposited source), and the
                                     terminal currents
  coupled1D3DMonodomain_local.csv    final-time errors local to each
                                     support and at each terminal

The charge leaving the graph over a step follows from its own budget,
chi Cm A sum l (V' - V) = -dt chi Cm A sum l Iion + dt A sum l Iapp

- (junction charge), and the imbalance is relative to the charge crossing all
junctions. Network node volumes (pi rho^2 L/2 per segment end) come from the
graph inputs, not from the network under test.

### Continuum PVJ map (`pvjContinuumReference`)

Continuum definition of the PVJ map, independent of pvjMapper. A
terminal at t with support radius R and radial kernel w exchanges with
the tissue through

```text
W      = int_{Omega cap B} w dx                (normalisation)
<f>    = int_{Omega cap B} w f dx / W          (gathered value)
S(x)   = I w(|x - t|) / W                      (deposited source)
```

over the part of the ball B = {|x - t| <= R} inside the true tissue
Omega. The kernels are written here from their definitions, not taken
from pvjMapper, so a kernel defect there is not reproduced here.

supportIntegral() integrates over Omega cap B in spherical coordinates
about t with Gauss-Legendre in r and in mu = cos(theta) and the periodic
trapezoidal rule in phi. Omega cap B is exact for three support kinds:
interior (B inside Omega), plane (t on a flat wall, mu >= 0 about the
inward normal) and cavitySphere (t on a sphere of radius rho with the
tissue outside it, mu >= -r/(2 rho) about the outward radius).

cellIntegrals() integrates w and w f over K cap B for each mesh cell K:
K is split into tetrahedra (cell centre, face centre, face edge), tets
cut by the sphere |x - t| = R are subdivided down to cutSize and then
clipped by the linear interpolant of |x - t| - R, and each piece is
integrated with a collapsed (Duffy) Gauss rule, 4x4x4 points on whole
tets and 2x2x2 on clipped pieces. The cell average
of the continuum source is then I*omega_K/(W*|K|).

### `manufacturedElectromechanicsVerifier`

The manufactured fields are imposed once, as the initial condition
(`initializeFields`), and not rewritten during the run, so the reported errors
are those of the numerical solution. `D.oldTime()` is initialised so that the
solids4foam d2dt2 scheme has the correct initial velocity and acceleration.

### Shared utilities (`verificationUtils.H`)

Error norms are L1 = int |e| dV / int dV and L2 = sqrt(int e^2 dV / int dV), so
they are unchanged on equal-volume meshes; Linf is unweighted. The unweighted
overload serves graph data without control volumes; it is fatal on a size
mismatch and returns zero for a zero global cell count.

A cell is boundary-adjacent if it has a face on a non-empty, non-coupled patch,
so the split does not depend on the decomposition. Parts are normalised by the
total mesh volume: L2_total^2 = L2_bulk^2 + L2_boundary^2. On a cellZone
sub-mesh the exposed-faces patch is a physical patch.

Rows of a potential on the heart-and-bath mesh are split into the interface
band, the outer boundary and the bulk. The exact field has a normal-derivative
jump across the interface, so the reconstruction-only rows exclude the band.
`exactFieldGradient` applies the reconstruction operator alone to the exact
values, with no boundary condition of the solved field and no solve.
`centralDifferenceGradient` uses a step of 1e-4, with truncation error below
1e-12 for the smooth manufactured fields. `errorTable` is the layout of the FDA
monodomain, anisotropic, FDA bidomain, FDA bath, graph and electromechanics
verifiers; study summarisers parse the row labels and file names.

**Deep dive:** [ARCHITECTURE.md](ARCHITECTURE.md) explains how this library is built inside.

## What this does not own

- The abstract verifier bases. They live in `electroModels/core/verificationModels`, which is why this library builds after `electroModels`.
- The manufactured cell models: [ionicModels](../ionicModels/README.md).
