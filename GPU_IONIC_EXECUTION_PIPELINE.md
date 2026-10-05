# Ionic execution calibration — 2026-10-05

Scope: GPU efficiency and batched parity. Euler/Godunov, float64, model
parameters and forcing stay fixed. No model-fidelity, scalar RKF45 or
SBDF2-accuracy study is part of this work.

## Changes

Bueno–Orovio now offers the same Euler fusion pattern as TNNP: calculate every
old-state derivative before updating any state, then combine the final RHS and
ionic-current calculation. Five substeps require six launches instead of twelve.
Enable it with `batchedEulerFusion true;` in the Bueno model's solver
coefficients. The default is **false**, retaining separate kernels, because
full-solver measurements found a larger-mesh 48-rank worst-rank regression.
The pipeline now compares both settings within one build. The current
conversion remains `85.7*Iion`; normalized voltage `u` is advanced
only when requested. Full compact support and rates remain available. Existing
Rush–Larsen evaluation/update paths are retained.

The new Bueno test compares separate/fused GPU states, rates, support and
current, with heterogeneous tissues, solveVm on/off, a partial block and state
roundtrip. It also compares every step with CPU batched Euler across voltage
thresholds. Existing TNNP fusion tests are run alongside it.

Static sm_86 compiler resource declarations on the current build:

| Model/kernel | States | Registers/thread | Stack bytes |
|---|---:|---:|---:|
| Bueno RHS | 4 | 92 | 0 |
| Bueno fused advance | 4 | 97 | 0 |
| Bueno fused final RHS/current | 4 | 94 | 0 |
| TNNP fused advance | 17 | 232 | 0 |
| TNNP fused final RHS/current | 17 | 199 | 0 |
| Gaur RHS | 29 | 254 | 0 |
| TWorld fused advance, previous work | 93 | 255 | 840 |

State count is not a complete predictor of registers, intermediate lifetimes
or throughput. These declarations are not achieved occupancy or measured stall
causes. The counter-access restriction documented in
[hardware research](GPU_EP_HARDWARE_RESEARCH.md) still applies.

## Repeatable selection pipeline

Selection is performed separately for each requested model; the pipeline does
not replace one physiological model with another or change production settings.

1. **Resident screening.** Build `testTNNPEulerPerformance` and
   `testBuenoEulerPerformance`, `testGaurEulerPerformance` and
   `testTWorldEulerCalibration` from the corresponding `src/ionicModels/tests`
   directories. `setup/benchmark_ionic_execution.py` compares CPU batched Euler,
   separate CUDA and, where implemented, fused CUDA at 32/1,094/2,188/52,500/210,000 cells. A case
   represents cells per client, not necessarily a complete global mesh. CPU is
   pinned to one reserved core. Host execution timings select configurations;
   CUDA-event timings are retained to distinguish device work. Transfers, PDE,
   process initialization and checkpoint output are outside this scope.
2. **Solver confirmation.** `setup/benchmark_execution_pipeline.py` runs each
   model on both mesh sizes with host/CUDA backends at 1/24/48 ranks and both
   Bueno fusion settings. It uses a
   private MPS service and recorded Slurm CPU affinity, with an outer discarded
   pair followed by three retained pairs. The solver workload is 200 updates,
   five Euler substeps, dt=2e-6 s, Godunov coupling. The 1 nm benchmark stimulus
   boundary adjustment is identical for every configuration.
3. **Parity gate.** Resident states/rates/support/current are checked against
   CPU batched Euler. Solver MPI states are mapped back to serial cells; saved
   states and Vm/current/activation fields are compared across backends. Bueno's
   normalized voltage is converted correctly when applying voltage tolerances.
4. **Decision.** Per-model/per-size recommendations require at least a 3%
   median margin and a win in every retained pair against alternatives. Near
   ties and inconsistent ordering remain unresolved. Solver recommendations use
   maximum-rank second-half elapsed time; critical ionic phase times are
   reported separately. A kernel improvement is not labelled a whole-solver
   speedup. Startup/full wall times also remain in the evidence.
5. **Retention.** Export state hashes/errors, full per-rank phase summaries,
   metadata and CSVs, then prune generated meshes and result fields after each
   completed solver pair. Keep logs, inputs and profiling snapshots. Recalibrate
   after changing GPU/CPU, driver, library, model, workload or decomposition.

Resident records include GPU identity/driver, CPU model, executable/library
hashes and actual affinity. Solver records contain library/GPU identity,
model/mesh/ranks, source status and CPU bindings. These are measured execution
choices, not a cache that is silently reused on another machine. Resident
choices remain provisional until the full-solver stage is run.

### Commands

Run within an appropriate Slurm allocation with the isolated CUDA library and
OpenFOAM environment selected. In the parity tutorial's `setup` directory:

```bash
python3 benchmark_ionic_execution.py --output /path/to/fresh/resident-results \
    --bin-dir "$FOAM_USER_APPBIN"

bash run_single_gpu_mpi_mps.sh --execution-pipeline \
    --output /path/to/fresh/solver-results \
    --models TNNPcompactBatched BuenoOroviocompactBatched \
        GaurcompactBatched TWorldcompactBatched \
    --meshes small large --ranks 1 24 48
```

The optional `--baseline-lib` adds a CUDA control build for every requested
model. Bueno retains its `cuda-before-fusion` label; the other models use
`cuda-baseline`. Cross-build states and fields pass the same parity gate. `benchmark_single_gpu_mpi.py --bueno-euler-fusion on`
selects fusion; `off` retains separate kernels. Existing `benchmark_single_gpu_mpi.py` now also accepts `--backend host`
(default remains CUDA), and the case generator includes Bueno's compact model.
The MPS wrapper refuses to alter an existing service and stops only its own.

## Current machine study

Evidence: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-reduced-20261005`.
Timing library: `lib-reduced` (fused Bueno path); reference: previous
`lib-late-state-loads` (separate path). Final selectable implementation is
`lib-configurable`. The timing study preceded the dictionary selector; its
corresponding kernel algorithms are unchanged.
Normal installed library and the other checkout were not rebuilt or changed.

Job 10073 built the candidate and passed TNNP/Bueno fusion checks. Every Bueno
separate/fused state, rate, support and current comparison had zero maximum
error. Job 10074 was stopped after partial calibration to shorten the CPU
reference workload for large batches; its results are excluded. Job 10075 is
the complete resident campaign: 100 updates for batches below 50,000 cells,
20 updates for larger batches, three rotating-order pairs, one discarded warmup
and three retained repetitions per process. Work length is identical across
execution modes for each size, and explicitly recorded.

All resident checks pass; largest CPU/GPU state/rate/support/current difference
is 1.14e-13. Quiet prescribed voltages are used, not a propagated cardiac
waveform. The separate/fused comparisons therefore provide screening results;
full-solver measurements are the confirmation stage.

Resident median host-execution milliseconds per update:

| Model | Cells/client | CPU | Separate CUDA | Fused CUDA | Fused vs separate |
|---|---:|---:|---:|---:|---:|
| TNNP | 32 | 0.0819 | 0.4054 | 0.3901 | +3.77% |
| TNNP | 1,094 | 2.8002 | 1.3882 | 1.3804 | +0.56% |
| TNNP | 2,188 | 5.5984 | 1.3876 | 1.3774 | +0.73% |
| TNNP | 52,500 | 135.0104 | 6.8846 | 6.9077 | -0.34% |
| TNNP | 210,000 | 562.4300 | 25.7311 | 24.7650 | +3.75% |
| BuenoOrovio | 32 | 0.0144 | 0.0859 | 0.0760 | +11.48% |
| BuenoOrovio | 1,094 | 0.4877 | 0.2076 | 0.1972 | +5.05% |
| BuenoOrovio | 2,188 | 0.9757 | 0.2079 | 0.1973 | +5.10% |
| BuenoOrovio | 52,500 | 23.5149 | 1.1849 | 0.9726 | +17.92% |
| BuenoOrovio | 210,000 | 94.3633 | 3.4099 | 3.3749 | +1.03% |

CPU wins the 32-cell isolated batches for both models. CUDA wins the larger
batches relative to one CPU core, but the best kernel organization depends on
size: Bueno fusion gains about 18% at 52,500 cells, while TNNP fusion is flat
there and improves about 3.8% at 210,000 cells. These percentages describe
resident execution including dispatch/synchronization; they do not establish
MPI backend choices or whole-solver improvements.


### Full-solver results

Job 10076 completed 120 model/mesh/backend/rank configurations: one discarded
and three retained outer pairs. Every CPU/GPU, previous/fused and MPI state/field
check passed; largest serial cross-configuration state error was 1.71e-13.
GPU-only choices are reported alongside the all-configuration comparison.
These results apply to this 200-update slab workload and machine.

Median critical ionic seconds in the second half (100 updates), Bueno only:

| Global cells | MPI clients | Separate CUDA | Fused CUDA | Change |
|---:|---:|---:|---:|---:|
| 1,500 | 1 | 0.023411 | 0.022861 | +2.35% |
| 1,500 | 24 | 0.026553 | 0.018276 | +31.17% |
| 1,500 | 48 | 0.072648 | 0.042048 | +42.12% |
| 52,500 | 1 | 0.110375 | 0.107725 | +2.40% |
| 52,500 | 24 | 0.107917 | 0.091890 | +14.85% |
| 52,500 | 48 | 0.092143 | 0.129792 | -40.86% |

Positive change denotes lower critical ionic time. Small-mesh 24/48-rank
improvements occur in every pair, but the 48-rank magnitude varies. On the
larger mesh the 48-rank **typical rank** still improves about 9%; a few slow ranks
increase the critical time and whole-solver elapsed time. Thus the default
remains separate, with fusion available for measured beneficial configurations.
The 24-rank larger-mesh critical improvement is also variable across pairs.

Full-solver maximum-rank second-half elapsed medians (seconds):

| Model | Global cells | Host/1 | Host/24 | Host/48 | Fused CUDA/1 | Fused CUDA/24 | Fused CUDA/48 |
|---|---:|---:|---:|---:|---:|---:|---:|
| TNNP | 1,500 | 0.596860 | 0.094745 | 0.167887 | 0.283935 | 0.142174 | 0.205413 |
| TNNP | 52,500 | 19.588801 | 1.005310 | 0.658263 | 4.049394 | 0.882065 | 0.896467 |
| BuenoOrovio | 1,500 | 0.221783 | 0.077579 | 0.152383 | 0.189499 | 0.104041 | 0.187064 |
| BuenoOrovio | 52,500 | 6.165382 | 0.450884 | 0.332650 | 3.369834 | 0.360559 | 0.389410 |

More ranks do not guarantee higher GPU throughput. For this TNNP workload,
24 GPU clients are faster than one, while 48 provide no demonstrated benefit
over 24 on the large mesh. The fastest overall tested configuration uses CPU
batched execution: 24 ranks on the small mesh, 48 on the larger TNNP mesh.
This compares the node's CPU resources with **one** shared GPU; it does not
invalidate measured improvements within the GPU implementation. Bueno's exact
all-configuration and GPU-only decisions are retained in `pipeline/results.json`.

Job 10077 separately verified 120 actual TNNP/Bueno fused kernel launches for
20 updates (six each). Trace timings are excluded from performance conclusions.
Job 10078 rebuilt the final selectable library and passed both fusion tests.
Job 10080 verified the dictionary selector separately on two meshes at
1/24/48 ranks: on/off serial states were byte-identical, and all fields matched
exactly; MPI parity passed for both settings. Separate class-dispatch traces
confirmed 240/120 launches for 20 updates with fusion off/on. Those short runs
validate dispatch/parity, not fresh performance conclusions. Job 10079 stopped
before launching a service because the copied experiment wrapper used the
wrong script directory; 10080 corrected it and completed the validation.

All jobs finished and private MPS services stopped. The monitor captured all
48 concurrent clients. All 120 configuration runs passed allocation/affinity
checks. About 2.25 GB of generated meshes, fields and raw traces were removed
after exporting compact evidence. Final state/rate/support checks and 18 Python
pipeline/binding/reference tests pass. Keep the existing separate Bueno default;
use measured configuration choices for opt-in fusion. The next GPU work should
compare dispatch/synchronization strategies for reduced models alongside RHS
resource optimization for TWorld, using this pipeline to detect rank tails and
size-dependent behavior.

## Four-model extension

The resident runner now also supports Gaur (29 states, separate kernels) and
TWorld (93 states, separate/fused), alongside Bueno–Orovio (4) and TNNP (17).
`testTWorldEulerCalibration` uses the common CPU/GPU interface; the older
TWorld timing executable retains its original interface for reproducibility.
The solver pipeline already accepts these two additional models explicitly.

`summarize_ionic_scaling.py results.json --output /fresh/path` exports CSV,
plots with retained-pair ranges and descriptive linear fits for common CPU
and separate-CUDA execution. Four different models do not identify a causal
state-count law: equations, support arrays and register pressure also vary.
Use per-model calibration for execution decisions. The four-model campaign
and its conclusions are recorded in [the scaling study](GPU_IONIC_FOUR_MODEL_STUDY.md).
