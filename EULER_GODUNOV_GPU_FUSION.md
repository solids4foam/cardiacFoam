# TNNP Euler/Godunov kernel fusion, 2026-10-04

This is the first electrophysiology efficiency change after profiling
preparation commit `44593ca6`. It targets TNNPcompactBatched Euler execution.
No integration order, timestep, substeps or physical parameters change.

## Implementation

Each GPU thread evaluates one cell's original TNNP RHS and immediately
applies its Euler state update. The final evaluation writes current directly
instead of launching a separate current extraction kernel. Rates and support
remain materialized in their original buffers for output/access semantics.
Voltage is updated only when solveVmWithinODESolver is enabled.

With five ionic substeps, the Godunov update requires six launches instead of
twelve. Constants uploads, Vm inputs, current downloads, device-state
ownership and checkpoint layout are unchanged. The existing Rush--Larsen
execution retains its separate kernels. SBDF2's extrapolation operations
remain in their original order; a short Euler/SBDF2 regression was checked,
but SBDF2 optimization is outside the current scope.

The original separate Euler launch functions remain as a reference for the
GPU regression test. This avoids testing only against a duplicated fused
implementation.

## Validation

Build job 9985 produced an isolated CUDA-enabled libionicModels. Benchmark
jobs 9983/9986 ran sequentially, using separate baseline and fused libraries,
on xenosim/RTX 4000 Ada with OpenFOAM v2412 and system CUDA 11.5. Each slab
used Euler/Godunov, dt 2 us, five substeps and 250 tissue updates (0.5 ms).
One initial pair was discarded; two further host/CUDA repetitions were timed.
A separate 100-update Nsight run and an unprofiled control checked profiling.

- All twelve host/CUDA field comparisons across the baseline/fused campaigns
  passed for Vm, ionicCurrent and activationTime.
- All six baseline-versus-fused CUDA saved-state files were byte-identical:
  25,500 doubles per small slab and 892,500 per large slab (17 states/cell).
- All four traced-versus-control field comparisons were identical.
- Short small-slab Euler/SBDF2 and Rush--Larsen/Godunov checks passed.
- GPU test job 9988 compared separate and fused kernels at every one of 100
  updates with 257 cells, including a partial CUDA block. It covered uniform
  and heterogeneous tissue constants, internal/external voltage integration,
  a host-state roundtrip halfway through the sequence, and the final current
  evaluation. All state, rate, support and current differences were zero.

Build/run the kernel test with a CUDA-enabled libionicModels selected:

```bash
wmake src/ionicModels/tests
"$FOAM_USER_APPBIN/testTNNPEulerFusion"
```

Set CUDA_HOME and the library/application paths consistently with the build.
Run device tests in a GPU-visible allocation. This test does not replace a
long physiological simulation or a real restart run.

## Measured component effect and limits

| Mesh | Baseline launches / 100 steps | Fused launches | Baseline kernel seconds | Fused kernel seconds |
|---|---:|---:|---:|---:|
| 1,500 cells | 1,200 | 600 | 0.147585 | 0.136437 |
| 52,500 cells | 1,200 | 600 | 0.743571 | 0.711233 |

The single traced kernel totals decreased by 7.6% and 4.3%, respectively.
These include the final current evaluation and exclude CPU diffusion.

| Mesh | Baseline CUDA wall median seconds | Fused CUDA wall median seconds |
|---|---:|---:|
| 1,500 cells | 1.1893 | 1.2156 |
| 52,500 cells | 11.5281 | 12.0991 |

There is **no demonstrated whole-solver wall-time improvement** in these
short shared-node runs. Startup, CPU diffusion, final IO and contention are
included; only two measured repetitions were retained. For example, the
large traced diffusion phase changed from 3.307 to 3.416 seconds while ionic
advance changed from 0.901 to 0.878 seconds. The launch reduction is exact;
the measured component improvement requires longer controlled profiling
before claiming a sustained throughput gain.

Compact evidence, metadata/library hashes and comparison JSON are retained
under `/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`.
Raw generated fields/meshes and Nsight databases can be removed after
exporting the comparison and CSV reports.

## Next efficiency steps

First obtain longer uncontended Euler/Godunov timing and investigate constants
residency and RHS throughput; apply successful patterns to additional ionic
models only after their own parity checks. For the substantial CPU diffusion
cost, test an isolated PETSc/petsc4foam or AmgX adapter including conversion,
setup and transfers. `OPENFOAM_GPU_OPTIONS_REVIEW.md` records independent
reviews of those routes, NeoFOAM/NeoN, OGL/Ginkgo, SPUMA and upstream GPU work.
