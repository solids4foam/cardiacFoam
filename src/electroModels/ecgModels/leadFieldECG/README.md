# leadFieldECG

The lead-field evaluation of `torsoECG`: the ECG of a heart+torso passive
conductor from lead fields precomputed by `buildLeadFields`. Each channel is
the sum, over the heart cells, of the electrode's lead field times the heart
source of the current `Vm`, plus the constant term of the conductor's
boundary data and reference. No elliptic problem is solved per step, and
one build serves every run on the same heart, torso, conductivities and
electrodes. The boundary data are therefore constant: a surface current
that varies in time stops the run (`passiveConductor`); the bath
(`torsoCoupling bath`) takes it.

- `leadFieldConductor` builds the heart+torso conductor (`passiveConductor`,
  shared with the bath) for an ECG domain, with its electrodes and the
  signature that ties the lead fields to the case.
- `leadFieldAdjoint` transposes the explicit part of the conductor's
  operator for `buildLeadFields`.
- `leadFieldECG` loads and evaluates the lead fields. At load the signature
  must match the case, and each lead field's fingerprint (sums of `z V f`
  over the cells) must match the one `buildLeadFields` recorded in
  `leadFieldBuildRecord`. A renumbered or redistributed mesh keeps the
  signature's totals but fails the fingerprint.

The lead field of electrode `e` is the discrete adjoint `z_e = A^-T e_e` of
the finite-volume operator `A` of the conductor, with its explicit
non-orthogonal, cross-diffusion and interface corrections transposed. The
channel then equals the electrode value of the converged forward solve
`A phi = b` of the same conductor on any mesh; `A` is not symmetric on
general meshes, so the lead field of `A` itself would not.

Electrodes lie in the torso: an electrode outside the mesh or in a
myocardium cell stops the run with a fatal error. A bidomain myocardium
whose heart potential takes the bath's trace on the heart wall is not
supported: the conductor's heart companion is zeroGradient.

## Files and requirements

`phi_e = sum over heart cells of z_e V b(Vm) + c_e`, with `z_e` written by
`buildLeadFields` in `constant/[region/]leadField_<e>` (per processor in
parallel), `b` the forward heart source of `passiveConductor` and `c_e` the
constant contribution of ground values, surface currents and the reference.
The signature is in `leadFieldSignature`, the fingerprints in
`leadFieldBuildRecord`, both beside the lead fields.

`leadFieldConductor` requires `torsoCoupling leadField` and a monodomain or
bidomain myocardium with `sealedHeartBoundary` and a `Vm` that is zeroGradient
on every non-coupled patch. `Gi` and `Ge` are read from `myocardiumProperties`,
or taken from a running bidomain myocardium; for monodomain, `conductivity`
must equal `Gi (Gi+Ge)^-1 Ge` in every cell. A bidomain case needs
`bathHeartPhiETrace zeroGradient`. The conductor's base-mesh fields and the
`Gi`, `Ge` it reads are not registered.

The signature covers the operator, global cell counts, volume and volume-centre
sums, the cell counts of the myocardium and torso zones, conductivity sums, the
myocardium solver, interface option, seal flag and patch types, the heart
trace, the geometry and `fvSchemes` entries of `phiE`, the electrodes, the
ground and surface-current patches and the reference. Numbers match to a
relative 1e-10.

## Adjoint solve

`leadFieldAdjoint` stores the explicit part `C` of `A = M + C` by coloured
probing of `passiveConductor::assemble`, on the pattern
`face o face^p o S` (`passiveConductor::explicitStencil`): `p` is the number of
jump-aware gradient passes and `S` the face stencil when every gradient scheme
is `leastSquares` or `Gauss linear`, the point stencil otherwise. With
`sealedWallLeastSquares` only the wall cells take the point stencil. Gradient
caching of the conductor's gradient fields is fatal.

Checks, each fatal above its tolerance: linearity and reproduction of `C`
(1e-11), transpose `<z, C psi> = <C^T z, psi>` and symmetry of `M` (1e-12), and,
after each lead field, the residual `e - M z - C^T z` and the pinned-cell value
`z_r d_r = 1` (`residualTolerance` of the solver entry). The probe fields are a
hash of the cell centres, the same in serial and parallel.

`conductorLinearSolve` uses a `fvSolution` solver entry with `solver petsc;`
and `options` including `snes_type ksponly`. The first solve forms the matrix
and the preconditioner; later solves reuse them. Floating-point traps are
masked around PETSc calls. Cyclic patches are not supported, and the class
needs PETSc and the full solids4foam.

## The heart wall

The forward problem is the extracellular problem for a given `Vm`:
`div((Gi + Ge) grad phi) = -div(Gi grad Vm)` in the heart,
`div(sigma grad phi) = 0` in the torso, and `phi` and the total current
continuous at the heart wall. The heart side of the heart-torso faces
carries `Gi + Ge`, and the heart source moves the wall current
`q = n.Gi grad(Vm)` of each wall face to the torso cell
(`passiveConductor::transferWallLayer`).

The bath (`torsoCoupling bath`) solves the same problem but writes the wall
with `Ge`. It solves `Vm` and `phi` together, so the pair satisfies
intracellular insulation and only extracellular current crosses the wall.
A `Vm` given to the lead fields does not satisfy that identity with the
torso's `phi`, so only the total-current form holds. For the bath's own `Vm`
the two forms are the same equation.

With `Ge` and a given `Vm` the wall flux is wrong by `n.Gi grad(phi)`, a
first-order error wherever current crosses the wall.

The wall layer `q|S|` of a face is moved to the torso cell with the share
`w = kT/(kH + kT)`, `k = n.sigma.n/d`. `grad(Vm)` at the face comes from a
least-squares quadratic about the heart cell, fitted to the values of its
cell-point-cell stencil and the gradients of the stencil cells without boundary
faces; a fit that does not determine the quadratic is fatal.
