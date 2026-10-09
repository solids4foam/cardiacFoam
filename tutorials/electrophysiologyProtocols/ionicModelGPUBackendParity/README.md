# Ionic-model GPU backend parity

This is a small 2-D monodomain case for comparing a physiological ionic model
in its scalar, batched-host, and batched-CUDA forms. The tissue PDE remains on
the CPU; CUDA applies only to the batched ionic update.

The checked-in base case is a TNNP epicardial-cell slab. The study definition
in [`setup/studies/modelMatrix/sweep_scalar_batched.json`](setup/studies/modelMatrix/sweep_scalar_batched.json)
lists the 11 myocardial models, their tissue choices, and the matched scalar,
host-batched, and CUDA-batched execution modes. Fabbri is included in the
single-cell study only because it is an AV-node model, not a myocardial slab
model.

The JSON is deliberately declarative: it contains case inputs and comparison
settings, but no scheduler, machine, or orchestration-tool commands. Generated
cases, fields, logs, and result tables remain local and are not committed.

## Base case

The slab is 20 mm by 3 mm with 1,500 cells and a stimulus at one end. Its
baseline uses `deltaT = 2e-6 s`, five ionic substeps, and the batched
Rush--Larsen/Euler integrator. For a scalar reference, select the scalar
ionic-model name and remove `batchedIntegrator` and `batchedSubsteps` from
`constant/electroProperties`; keep the mesh, stimulus, tissue timestep, and
written times unchanged.

Run the checked-in base case directly with:

```bash
cd tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity
./Allrun
```

With CUDA compiled into `libionicModels`, `<Model>compactBatched` uses
`batchedBackend auto` by default. Set `batchedBackend host` or `cuda` for matched
comparisons in one build. An explicit CUDA request fails if the build/device is
unavailable. The device-selection line in `log.cardiacFoam` is emitted on the
first nonempty CUDA solve.

For repeated host/CUDA timings and separate CPU-phase/Nsight profiling, use
[`setup/benchmark_gpu.py`](setup/benchmark_gpu.py). The workflow, coupling
schemes, limitations and optimization sequence are documented in
[`ELECTROPHYSIOLOGY_GPU_PROFILING.md`](../../../ELECTROPHYSIOLOGY_GPU_PROFILING.md).

To keep the global workload fixed while several MPI ranks share one GPU,
use [`setup/benchmark_single_gpu_mpi.py`](setup/benchmark_single_gpu_mpi.py).
The optional [`MPS runner`](setup/run_single_gpu_mpi_mps.sh) manages a private
CUDA MPS service. The launcher explicitly binds each rank to a reserved CPU,
records its affinity and checks the assignment. It requires a single-node
Slurm allocation and a readable daemon `hwloc_topo_whole.xml`; unsupported
CPU mappings fail rather than produce unverified timings. See the
[placement correction](../../../GPU_CPU_PLACEMENT_FIX.md) for the limitation
of earlier timing campaigns. Measurements, validation and timing definitions are in
[`ONE_GPU_MPI_SCALING.md`](../../../ONE_GPU_MPI_SCALING.md).
The subsequent [48-rank study](../../../SINGLE_GPU_48_CHARACTERIZATION.md)
uses [`setup/summarize_single_gpu_profiles.py`](setup/summarize_single_gpu_profiles.py)
to break down elapsed time on the same critical rank, including nested
CPU matrix-solver scopes.

## Post-processing

Compare two matching case directories after their outputs are written:

```bash
python3 tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/setup/postprocess_backend_parity.py \
    /path/to/reference-case /path/to/candidate-case \
    --times 0.005 0.01 0.015
```

It reports voltage error, activated-cell counts and masks, and activation-time
differences. It is appropriate for scalar-versus-batched or
host-batched-versus-CUDA comparisons. A moving wavefront can make direct
voltage error large for a small activation-time shift, so interpret the field
metrics together.

TWorld Euler now fuses RHS/state advancement and final RHS/current output.
See [the measured results](../../../TWORLD_GPU_EULER_FUSION.md) for numerical
validation and mesh-specific timing limitations. The MPI trace checker detects
fusion capability from the loaded library rather than assuming all historical
builds use the same launch count.

[RHS state-load scheduling](../../../TWORLD_GPU_RHS_SCHEDULING.md) includes paired
Godunov/Euler measurements on two meshes at 1/24/48 ranks. For that study,
`--stimulus-upper-bound 0.001500001` avoids small-mesh cell centres exactly on the
stimulus boundary; both builds use the same recorded forcing. This is an explicit
benchmark override. Serial references with different bounds are rejected.
`--skip-warmup` is for outer campaigns that own warmup/discard decisions; ordinary
runs keep run-0, and tracing requires that separate discarded run.

The resident calibration now includes Bueno–Orovio (4 states), TNNP (17),
Gaur (29) and TWorld (93). Gaur uses its existing separate CUDA kernels;
TWorld is measured with both separate and fused Euler execution.
`setup/summarize_ionic_scaling.py` exports a cross-model timing plot and
descriptive fits from one campaign. See
[the four-model study](../../../GPU_IONIC_FOUR_MODEL_STUDY.md) for the
per-mesh/per-rank results and their limits.
