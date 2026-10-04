# Independent GPU implementation reviews, 2026-10-04

Three independent reviews covered NeoFOAM/NeoN, PETSc/solids4foam, and other
OpenFOAM GPU implementations. They inspected current primary project sources
and local integration code. No external packages were installed and no
production installations were changed. These are feasibility assessments;
none of the external backends has yet been validated with cardiacFoam here.

The immediate implementation scope is Euler ionic integration with Godunov
coupling. Keep the existing discretization while improving device execution
and information exchange. Higher-order integration and electromechanics are
later work. Existing host/CUDA parity checks remain necessary when moving
computation, even though a numerical-order study is outside this scope.

## Comparison and recommended experiments

| Route | GPU work | Required change | Recommendation |
|---|---|---|---|
| PETSc via maintained petsc4foam | Sparse solves/preconditioning | Isolated GPU PETSc build and runtime solver adapter | First scalar Vm experiment |
| AmgX via CINECA foamExternalSolvers | Sparse solves/preconditioning | CUDA library and OpenFOAM adapter | Compare against PETSc on NVIDIA |
| OGL/Ginkgo | Sparse solves/preconditioning | Adapter/Ginkgo build; verify v2412 | Portability comparison |
| OpenCFD GPU development branch | Field operations and framework linear algebra | Separate newer framework build and application audit | Investigate alongside SPUMA |
| SPUMA | Broader OpenFOAM GPU execution/unified memory | Separate v2412-derived framework and custom-code audit | Bounded full-framework prototype |
| NeoFOAM/NeoN | GPU finite-volume assembly and solve | Port monodomain operators and device field ownership | Longer-term experimental backend |

This priority is an integration-cost judgement, not a measured speed ranking.
Solver adapters retain CPU finite-volume assembly and generally transfer data
at their solve boundaries. They do not make the whole PDE GPU-resident.
Broader framework routes can address assembly and field operations too, but
need substantially more compatibility work. The first ionic optimization
does not depend on selecting one of these external frameworks.

## PETSc and the current solids4foam installation

The PETSc-owned [petsc4foam adapter](https://gitlab.com/petsc/petsc4foam/-/raw/main/README.md)
advertises OpenCFD v1912 or newer, PETSc 3.23 or newer, GPU execution and
matrix/preconditioner caching. It exposes a runtime `petsc` solver and
converts OpenFOAM LDU matrices into PETSc CSR. Our v2412 is in the documented
range, but an actual build is still required.

PETSc has CUDA, HIP and Kokkos matrix/vector backends. A CUDA experiment needs
CUDA vectors, cuSPARSE matrices and GPU-compatible preconditioning. Start with
Jacobi to prove device execution, then test GAMG and appropriately built
HYPRE BoomerAMG. GPU capability depends on the build and selected options;
an installed CPU PETSc library is insufficient.
[PETSc GPU support](https://petsc.org/release/overview/gpu_roadmap/),
[HYPRE configuration](https://petsc.org/release/manualpages/PC/PCHYPRE/).

Local inspection found `/opt/petsc/3.24` reporting 3.24.1, with HYPRE/MUMPS but
no CUDA/HIP/Kokkos capability definitions. `/usr/lib/petsc` reports 3.15.5 and
is also CPU-only. The isolated EP benchmark solids4foam library has no PETSc
dependency. No external-solver adapter was found in the installed v2412
module directory.

Existing solids4foam mechanics is a separate path: its SNES helper calls
`MatSetFromOptions(jac)` and subsequently forces `MATMPIAIJ` in
`src/solids4FoamModels/numerics/foamPetscSnesHelper/foamPetscSnesHelper.C`
(lines 797–801 in `/home/simao/solids4foam-pr528-validation`). Thus a GPU
matrix option alone is overridden. Residual/Jacobian callbacks access host
arrays. PETSc documents that [VecGetArray](https://petsc.org/release/manualpages/Vec/VecGetArray/)
can synchronize CUDA data to the CPU. Mechanics would need helper changes and
appropriate elasticity/block preconditioning; it is deferred.

## NeoFOAM/NeoN: plausible, with an important operator gap

[NeoFOAM](https://github.com/exasim-project/NeoFOAM/blob/16d3dde7939ae16370269e4664bf4cf7a9a22009/README.md)
provides OpenFOAM mesh/field converters and GPU solver examples through NeoN.
It advertises OpenFOAM 2406+, CPU/GPU execution and MPI. It is a framework for
porting solver implementations, rather than a runtime replacement for
`fvMatrix::solve()`.

[NeoN](https://github.com/exasim-project/NeoN/blob/f5a8f643fef13c27d9c1c25d8341b57f48286ecb/README.md)
uses Kokkos and Ginkgo; the inspected development version needs GCC 13+ or
Clang 19+, Kokkos 5.0.2 and CUDA 12+. Our established CUDA 11.5/GCC10 build
therefore requires an isolated toolchain and ABI compatibility assessment.

The reviewed [Laplacian API](https://github.com/exasim-project/NeoN/blob/f5a8f643fef13c27d9c1c25d8341b57f48286ecb/include/NeoN/finiteVolume/cellCentred/operators/laplacianOperator.hpp)
and [Gauss-Green implementation](https://github.com/exasim-project/NeoN/blob/f5a8f643fef13c27d9c1c25d8341b57f48286ecb/src/finiteVolume/cellCentred/operators/gaussGreenLaplacian.cpp)
take scalar face conductivity. CardiacFoam uses a volume tensor conductivity
for anisotropic diffusion. Equivalent tensor/nonorthogonal flux support is
a concrete porting requirement. A scalar face-normal projection alone does
not establish equivalence for tangential tensor fluxes.

Current [distributed Ginkgo code](https://github.com/exasim-project/NeoN/blob/f5a8f643fef13c27d9c1c25d8341b57f48286ecb/src/linearAlgebra/ginkgo/ginkgoDistributed.cpp)
contains processor couplings and GPU-aware MPI/host-buffer paths. Older MPI
website statements may lag the implementation. Existence of this code does
not establish multi-GPU performance or cardiac operator compatibility here.

A bounded prototype should begin with fixed-mesh isotropic diffusion, then
tensor conductivity on rotated/nonorthogonal meshes. Only then connect the
existing CUDA ionic buffers to NeoN fields, explicitly handling streams,
allocation lifetime and synchronization. Keep voltage/current resident;
host roundtrips every timestep would defeat much of the reason for the port.

## Other maintained candidates

[NVIDIA AmgX](https://github.com/NVIDIA/AMGX) supplies CUDA sparse algebra,
AMG/Krylov solvers, MPI and scalar/block matrix support. The relevant adapter
is [CINECA foamExternalSolvers](https://gitlab.hpc.cineca.it/exafoam/foamExternalSolvers/-/blob/main/README.md),
which documents AmgX4Foam support for OpenFOAM and SPUMA. The small similarly
named GitHub mirrors should not be mistaken for a validated integration.
The NVIDIA library is BSD-3-Clause; verify adapter build and licence
requirements independently. Its GPU scope is the solve, not CPU assembly.

[OGL](https://github.com/hpsim/OGL) provides OpenFOAM solver adapters to
[Ginkgo](https://github.com/ginkgo-project/ginkgo), with CUDA/HIP/SYCL
executors, caching and MPI controls. CG, BiCGStab and GMRES are candidates
for scalar Vm. Its README excludes AMI and block-coupled matrices; coupled
mechanics cannot be assumed supported. The inspected development
[CI matrix](https://github.com/hpsim/OGL/blob/dev/.github/workflows/test_matrix.json)
tests v2512, so broad README compatibility claims still need a v2412 build.

The official [OpenCFD v2606 infrastructure announcement](https://www.openfoam.com/news/main-news/openfoam-v2606/infrastructure)
describes GPU offloading with standard C++ execution policies and Umpire.
It says the GPU code is on a separate development track, with integration
intended for v2612 after further testing. Existing v2412 binaries do not gain
this through a dictionary setting. It also flags serial DIC/DILU/Gauss-Seidel
as unsuitable GPU routines and discusses GPU-friendly alternatives.

[SPUMA](https://gitlab.hpc.cineca.it/exafoam/spuma) is a broader OpenFOAM GPU
port using unified memory, including v2412-based versions and NVIDIA/AMD
builds. Its [documented support and build requirements](https://github.com/sbryngelson/spuma)
make it a relevant independent framework experiment. Not all functionality
is ported. CardiacFoam/solids4foam custom loops, boundary conditions and
memory migration need actual compilation and profiling before claiming
whole-application GPU support.

[ROCm OpenFOAM_HMM](https://github.com/ROCm/OpenFOAM_HMM) is an AMD/HMM research
reference. [RapidCFD](https://github.com/SimFlowCFD/RapidCFD-dev) has legacy
CUDA8/Ubuntu16 build guidance; avoid making it the first investment.
[VTT gpuFoam](https://github.com/vttresearch/gpuFoam) targets chemistry ODE
offloading and offers batching ideas rather than a ready cardiac PDE backend.

## Experiment gates

1. Finish the matched Euler/Godunov ionic execution experiment first.
2. Build PETSc/petsc4foam and AmgX separately from the working installation.
   Compare native OpenFOAM, adapter CPU and adapter GPU on identical Vm
   operators and equivalent convergence requirements.
3. Measure assembly, conversion, uploads, preconditioner setup, solve,
   downloads, synchronization and total diffusion time. A fast standalone
   GPU solve may lose once adapter overhead is included.
4. Prove safe reuse of topology, coefficients and preconditioners separately.
   Start with automatic cache validation; constant conductivity alone does
   not prove an unchanged matrix when timestep or boundary data changes.
5. Keep full-framework prototypes bounded and isolated. Require anisotropic
   diffusion and boundary parity before porting the full EP application.
   Integrate mechanics after electrophysiology gains are established.
