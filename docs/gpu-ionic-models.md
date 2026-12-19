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
    solver      rushLarsen;   // euler | rushLarsen | rushLarsen2
    substeps    5;            // ionic substeps in one time step
}
batchedBackend      auto;         // auto (default) | host | cuda
```

| Keyword | Default | Meaning |
| --- | --- | --- |
| `batchedBackend` | `auto` | `host`: CPU. `cuda`: device, and a fatal error without a CUDA build or a device. `auto`: device when there is one, otherwise CPU without a message |
| `ODESolver/solver` | none | `euler`, `rushLarsen` (first order, RL1) or `rushLarsen2` (second order, RL2) run on the host and on the device. An adaptive solver such as `RKF45` runs on the host only, and `batchedBackend cuda` then stops |
| `ODESolver/substeps` | `1` | substeps of the ionic update inside one time step |
| `batchedEulerFusion` | `false` | Bueno-Orovio: one kernel for rates and update (TNNP and TWorld always fuse) |
| `batchedRushLarsenFusion` | `false` | TWorld: one kernel for rates and Rush-Larsen update |
| `batchedParallelCells`, `batchedParallelMinCells` | `false`, `256` | OpenMP over cells on the host backend |
| `batchedCudaDetailedProfiling` | `false` | TWorld: extra `cardiac::ionic.cuda.*` profiling scopes; diagnostic runs only |

The first device solve prints `<model>: rank <r> using CUDA device <d> of <n>`.
Rank `r` takes device `r % n`. Several ranks can share one device; start the
CUDA MPS daemon for that, otherwise the ranks' kernels take turns.

The batched active tension models (`NashPanfilovBatched`,
`LandNiedererBatched`, `LandNiedererTWorldBatched`) read the same
`batchedBackend` keyword from `activeTensionProperties`, with the same rules
(`auto`, `host`, `cuda`);
`batchedCUDAProfile true` prints their transfer and kernel times at the end of
the run.

With `profiling { active true; }` in `system/controlDict`, the run reports the
time in `cardiac::ionic.advance` (the ionic update, on either backend),
`cardiac::ionic.refresh` and `cardiac::diffusion.implicit` or `.explicit`.

## What runs where

- All twelve models have the three forms: scalar, host-batched and CUDA. The
  host-batched and the CUDA form of a model share `<Model>Batch.H`. TNNP and
  TWorld evaluate the scalar header on the host, so for these two the tests
  below are what ties host to device.
- Per-cell constants (tissue regions, gradients) work for all twelve models.
  They are uploaded once and stay on the device.
- With a prescribed voltage and Rush-Larsen, the gate coefficients that depend
  on voltage alone are computed in the first substep and reused in the others.
  Aliev-Panfilov has no such coefficient.
- An ionic and an active tension model integrated together
  (electromechanics) advance in the same stages on the device, with the
  coupling signals, among them the troponin binding rate of
  `LandNiedererTWorld` with `troponinFeedback yes`, kept there; see
  [`cellOdeModels`](../src/cellOdeModels/README.md). This needs fixed
  methods (`euler`, `rushLarsen`); ionic heterogeneity and several ionic
  models over regions (`ionicModels`) run on the device.
- With `solutionAlgorithm implicit` and the SBDF2 scheme the solver asks for
  the ionic current at the new voltage. That evaluation runs on the host and
  brings all states back every time step.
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

`electroMechanicalBatchedCuda` and `electroMechanicalTroponinFeedbackCuda`
do the same for a shared ionic and tension system (Bueno-Orovio with Nash-Panfilov,
T-World with Land and troponin feedback): voltage, tension and displacement
against the host runs. `electroMechanicalIonicModelsCuda` and
`electroMechanicalIonicModelsFeedbackCuda` repeat this with two ionic models
over the two halves of the slab (TNNP and Bueno-Orovio; T-World epicardial
and endocardial with feedback) sharing one tension model.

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
