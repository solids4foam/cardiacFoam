# Ionic models on a GPU

The batched ionic models and the batched active tension models can advance
their ODEs on an NVIDIA GPU. Everything else stays on the CPU: the diffusion
solve, the coupling between domains, input and output. One time step sends the
membrane voltage of the rank's cells to the device, advances the cell states
there, and brings the ionic current back; the states stay on the device until
something on the host asks for them (a write, a restart file, a coupling
signal).

## Build

```bash
export CARDIAC_ENABLE_CUDA=1
export CUDA_HOME=/usr/lib/cuda        # the toolkit: bin/nvcc, include, lib64
export CUDA_HOST_CXX=/usr/bin/g++-10  # optional: host compiler nvcc drives
export NVARCH=86                      # optional: -arch=sm_<NVARCH> of the device
./Allwmake
```

`CARDIAC_ENABLE_CUDA` adds the kernels listed in `Make/files-gpu` to
`libionicModels` and `libactiveTensionModels` and defines `HAS_CUDA`. It uses
OpenFOAM's `wmake/rules/General/cuda` rule, which exists in OpenFOAM.com only.
`nvcc` compiles the model equation headers, which include OpenFOAM headers, so
the host compiler has to be one the toolkit accepts: CUDA 11.5 needs GCC 10 or
older, hence `CUDA_HOST_CXX`. Without `CARDIAC_ENABLE_CUDA` the same sources
build a CPU-only library and nothing else changes.

## Run

Select a batched model by its `<Model>compactBatched` name in
`constant/ionicProperties`:

```foam
ionicModel          TNNPcompactBatched;
tissue              epicardialCells;
ODESolver
{
    solver      RL1;   // euler | RL1 | RL2
    substeps    5;            // ionic substeps in one time step
}
batchedBackend      auto;         // auto (default) | host | cuda
```

| Keyword | Default | Meaning |
| --- | --- | --- |
| `batchedBackend` | `auto` | `host`: CPU. `cuda`: device, and a fatal error without a CUDA build or a device. `auto`: device when there is one, otherwise CPU without a message |
| `ODESolver/solver` | none | `euler`, `RL1` (first-order Rush–Larsen) or `RL2` (second order), on the host and on the device |
| `ODESolver/substeps` | `1` | substeps of the ionic update inside one time step |
| `batchedEulerFusion` | `false` | Bueno-Orovio: one kernel for rates and update (TNNP and TWorld always fuse) |
| `batchedRushLarsenFusion` | `false` | TWorld: one kernel for rates and Rush-Larsen update |
| `batchedParallelCells`, `batchedParallelMinCells` | `false`, `256` | OpenMP over cells on the host backend |
| `batchedCudaDetailedProfiling` | `false` | TWorld: extra `cardiac::ionic.cuda.*` profiling scopes; diagnostic runs only |

The first device solve prints `<model>: rank <r> using CUDA device <d> of <n>`.
Rank `r` takes device `r % n`. Several ranks can share one device; start the
CUDA MPS daemon for that, otherwise the ranks' kernels take turns.

The batched active tension models (`NashPanfilovBatched`,
`LandNiedererBatched`, `LandNiedererTWorldBatched`, `RDQ20MFBatched`) read the same
`batchedBackend` keyword from `activeTensionProperties`, with the same rules
(`auto`, `host`, `cuda`);
`batchedCUDAProfile true` prints their transfer and kernel times at the end of
the run.

In electromechanics the ionic and the tension model of a domain form one cell
system. It runs on the device when both models are there and their methods
are fixed (`euler`, `RL1`, `RL2` for the ionic model, `euler` for the tension
model): the monodomain and bidomain reaction step,
`eikonalIonic` (each cell evaluated in its pulse window at its own trial
time) and the single-cell solver. The single cells of pre-pacing run on the
host, since one cell does not fill a device. Each model keeps its states on the device and runs its
own kernels; the system holds the signal rows they exchange. The log states
`Shared cellular reaction: ... on the device`. With `troponinFeedback yes`
the ionic kernels read the troponin binding rate the tension model computes
in the same evaluation, as on the host.

With `profiling { active true; }` in `system/controlDict`, the run reports the
time in `cardiac::ionic.advance` (the ionic update, on either backend),
`cardiac::ionic.refresh` and `cardiac::diffusion.implicit` or `.explicit`.

## What runs where

- Every model has the three forms: scalar, host-batched and CUDA. The
  host-batched and the CUDA form of a model share `<Model>Batch.H`. TNNP and
  TWorld evaluate the scalar header on the host, so for these two the tests
  below are what ties host to device. `TTP06_2006Batch.H` calls the scalar
  equations of `TTP06` for each cell, on the host and on the device.
- `monodomainFDAManufacturedBatched`, the ionic model of the monodomain
  manufactured solutions, takes the same device steps as the others; its
  manufactured source is added to the returned current on the host. With this
  model and `batchedBackend cuda`, the case
  [`manufacturedSolutions/monodomain/cube`](../tutorials/manufacturedSolutions/monodomain/cube/README.md)
  checks the device steps against an exact solution.
- Per-cell constants (tissue regions, gradients) work for every batched model.
  They are uploaded once and stay on the device.
- With a prescribed voltage and Rush-Larsen, the gate coefficients that depend
  on voltage alone are computed in the first substep and reused in the others.
  Aliev-Panfilov has no such coefficient; TTP06 evaluates them in every
  substep, as the scalar equations do.
- With `solutionAlgorithm implicit` and the SBDF2 scheme the solver asks for
  the ionic current at the new voltage. For a model on the device, the
  manufactured one included, that evaluation runs on the device: one voltage
  row goes up and the current comes down; the device states and their rates
  are left as they are.
- A model's cell count is fixed when it is built. A mesh that changes during
  the run (adaptive refinement, load balancing) is not supported by the batched
  models, on either backend.
- Cells are indexed with 32-bit integers on the device:
  `states x cells` and, with per-cell constants, `constants x cells` must stay
  below 2^31 for one rank (TWorld: 23 million cells, 7.8 million with per-cell
  constants).
- Double precision only.

## Check that it works

`tutorials/configurationChecks` runs a 5 ms slab with two ionic models (TNNP
and Gaur, each with heterogeneity and overrides) on the host backend and on
CUDA and compares the voltage (relative 1e-8, absolute 1e-10). The CUDA checks carry `needs=cuda` and are
skipped unless `libionicModels` has the kernels and `nvidia-smi` lists a
device:

```bash
cd tutorials/configurationChecks
./Allrun monodomainIonicModelsHeterogeneityBatchedHost \
         monodomainIonicModelsHeterogeneityBatchedCuda
```

`electroMechanicalBatchedCuda` runs the electromechanics slab with both
models on the device and is compared with `electroMechanicalBatchedHost`
(relative 1e-8, absolute 1e-10).

The other batched checks of `configurationChecks` and the tutorial
[`batchedBackends`](../tutorials/electrophysiologyProtocols/batchedBackends/README.md)
compare scalar, host and CUDA runs; the `singleCell` regression runs the
batched TWorld and tension models against the scalar ones.

Whether the device is faster depends on the model, the number of cells per
rank and the machine: a small model on a few thousand cells is quicker on the
CPU, and with many ranks on one device the ionic time stops falling while the
CPU diffusion time keeps falling. Measure on the case at hand, with profiling
on.

## Reference measurement

One RTX 4000 Ada (20 GB), one CPU core, OpenFOAM v2412, CUDA 11.5, double
precision; 20 mm x 3 mm monodomain slab, time step 2 us, Rush-Larsen with five
substeps.

Time in the ionic update (`cardiac::ionic.advance`) for 52,500 cells and 1000
time steps, and the largest difference between the host and the CUDA voltage
after 15 ms on 1500 cells, relative to the largest voltage:

| Model | States | Host, 1 core (s) | CUDA (s) | Ratio | Host against CUDA |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bueno-Orovio | 4 | 46.7 | 0.83 | 56 | 8e-13 |
| TNNP | 17 | 247.6 | 5.40 | 46 | 1e-13 |
| Gaur | 29 | 364.7 | 5.29 | 69 | 2e-13 |
| TWorld | 93 | 874.3 | 14.68 | 60 | 2e-13 |

In the same runs the implicit diffusion solve took 34 to 45 s on the one core,
so a serial run on the device is limited by the CPU: the whole run is 2.3
(Bueno-Orovio) to 17 (TWorld) times shorter. The other seven myocardial models
agree between host and CUDA to 3e-13 or better on the 1500-cell case.
