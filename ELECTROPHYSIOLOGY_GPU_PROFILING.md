# Electrophysiology GPU profiling preparation

The source baseline is `fa49cfa9`, which commits the preceding Land CUDA
corrections and optional iterative coupling work. This preparation continues
on `GPU-electrophysiology-characterization`. Electrophysiology is the current
scope; electromechanics follows after measuring and improving this path.

The current implementation focus, selected on 2026-10-04, is Euler with
Godunov coupling. SBDF2 measurements below remain diagnostic evidence for
later work; they are not the immediate optimization target. Independent
framework/linear-solver options are recorded in
`OPENFOAM_GPU_OPTIONS_REVIEW.md`.

## What is measured

`tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/setup/benchmark_gpu.py`
prepares independent TNNPcompactBatched host and CUDA cases. Both use the same
integrator, substeps, timestep, stimulus, conductivity and coupling scheme.
Only the device visibility changes: host runs set `CUDA_VISIBLE_DEVICES=-1`.
The script requires the expected backend dispatch and a successful solver exit.
The PDE remains on the CPU.

Use `--ionic-model TWorldcompactBatched` or `--ionic-model GaurcompactBatched`
for additional myocardial checks. TNNPcompactBatched remains the default.

The two meshes refine the same 20 mm by 3 mm by 1 mm slab:

| Name | Cells | Purpose |
|---|---:|---|
| small | 1,500 | Launch/transfer overhead and functional smoke checks |
| large | 52,500 | Ionic throughput and CPU diffusion cost |

These are 2-D slabs, not the older 3-D Niederer mesh. Results from different
geometries or integration methods must not be treated as matched speedups.

Unprofiled repeated runs alternate backend order, discard repetition zero,
and record each remaining wall time and its median. Wall time excludes
blockMesh but includes process startup, CUDA initialization and final output.
Discarding an earlier process does not remove initialization from later ones.
The short separate profiling run measures phases and CUDA activity. A second
unprofiled CUDA run at the same end time checks that profiling preserves
Vm, ionicCurrent and activationTime. Host/CUDA pairs check those same fields
with quantity-specific tolerances. These short checks do not establish full
wave-propagation, action-potential, restart or all-model validity.

OpenFOAM COM builds have optional scopes, enabled by
`profiling { active true; }` in controlDict:

| Scope | Work |
|---|---|
| cardiac::ionic.advance | Ionic integration, including device transfers/waits |
| cardiac::ionic.refresh | Current re-evaluation after diffusion, for SBDF2 |
| cardiac::diffusion.implicit | Each implicit diffusion correction |
| cardiac::diffusion.explicit | Explicit diffusion update |

The harness exports call counts and inclusive/child CPU times to
`cuda-profile/phase-summary.json`. Diffusion may execute multiple corrections
per tissue step, so its call count must not be interpreted as timestep count.
Nsight exports kernel, CUDA API, transfer duration and transfer size CSVs.
CUDA API durations can include waits for previous kernels; they cannot be
added to kernel durations to obtain solver time. Inclusive CPU scopes also
overlap their child scopes.

## GPU workflow

The established workflow was checked against the old
`cardiacFoAM_GPU_backup/tutorials/benchmarkGPU/GPU_RUNTIME_NOTES.md` and
`BENCHMARK_ANALYSIS_2026-06-28.md`. On xenosim, use Slurm on the dev partition,
OpenFOAM v2412, the validated CUDA-enabled libraries and `FOAM_SIGFPE=false`.
CUDA initialization can fail under OpenFOAM's floating-point traps. The
validated build here uses system CUDA 11.5 and an isolated library/application
directory; source the OpenFOAM environment before overriding those paths.
Do not assume the default installed solver contains the current changes.

The old notes document Slurm without GPU GRES reservations and cases where a
plain shell could not see the GPU. Verify the current node configuration and
device-selection log before counting a GPU result. Do not modify driver
device nodes merely because a sandbox cannot see them: this session's Slurm
jobs already access the RTX 4000 Ada and Nsight successfully.

After loading the selected build environment inside the allocation, run:

```bash
export FOAM_SIGFPE=false
export OMP_NUM_THREADS=1
python3 tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/setup/benchmark_gpu.py \
    --output /path/to/new/results-directory \
    --time-coupling-scheme godunov --meshes small large \
    --duration 0.002 --dt 2e-6 --substeps 5 --repeats 3 \
    --profile-steps 250 --run --nsys
```

Repeat with `--time-coupling-scheme sbdf2` and a different output directory.
Without `--run`, only dictionaries and metadata are prepared. Existing result
directories are never overwritten. Metadata records source revision, dirty
state, script and diff hashes, ionic-library hash, GPU/driver, environment and
initial node load. Set `CARDIAC_BENCH_ALLOCATION` to identify the allocation.
Shared-node smoke timings are not controlled performance evidence.

## Bottlenecks to resolve next

The coupling scheme must be explicit. The base case defaults to Godunov;
implicit diffusion alone does not imply SBDF2. SBDF2 re-evaluates current on
the host after diffusion. That code path requests full ionic state/support
from the device, then evaluates the per-cell RHS on the CPU. It can undo much
of the benefit of device integration. Godunov avoids this refresh.

The initially profiled TNNP CUDA update uploaded constants every tissue step,
uploaded Vm, launched an RHS and a state-update kernel per substep, computed
the final RHS, scales current and downloads current. SBDF2 additionally
uploads Vm extrapolation inputs and launches extrapolation kernels. With
five substeps, that original Godunov path launched twelve kernels per tissue
update. The Euler fusion in `EULER_GODUNOV_GPU_FUSION.md` reduced this to six.
Uniform constant residency is described in `IONIC_GPU_CONSTANT_RESIDENCY.md`.
Initialization
must be separated from the repeated kernel/transfer cost when interpreting
short runs.

Proceed in this order:

1. Collect matched Euler/Godunov baselines and compare ionic advance,
   diffusion and device kernel/transfer costs.
2. Optimize constants residency, kernel launches/RHS throughput, and
   information exchange before selecting a GPU PDE route.
   Preserve restart, output and heterogeneous-parameter ownership semantics.
3. Re-run matched backend and execution parity checks after each device-path
   change; broaden to TWorld and Gaur. Higher-order integration is later work.
4. Measure MPI CPU-diffusion scaling against one shared GPU before selecting
   a multi-rank strategy. The older campaign showed that more ranks could
   reduce PDE cost while increasing ionic time through GPU contention.
5. Introduce electromechanics only after this electrophysiology baseline and
   optimization are established.

No ionic kernels or numerical methods are changed in this preparation.
