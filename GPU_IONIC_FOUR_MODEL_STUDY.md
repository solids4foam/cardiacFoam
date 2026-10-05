# Four-model ionic GPU study — 2026-10-05

Scope: batched CPU/GPU parity and execution cost with Euler/Godunov, float64.
Physiological fidelity, scalar RKF45 and higher-order splitting accuracy remain
outside this study. The production model implementations are unchanged here;
new code extends calibration and result exports.

## Models and implementation resources

| Model | States | Scalar algebraics | Compact support | GPU execution | RHS/advance registers | Stack bytes |
|---|---:|---:|---:|---|---:|---:|
| Bueno–Orovio | 4 | 12 | 7 | separate / fused | 92 / 97 | 0 |
| TNNP | 17 | 70 | 21 | separate / fused | fused 232 | 0 |
| Gaur | 29 | 193 | 31 | separate | 254 | 0 |
| TWorld | 93 | 326 | 89 | separate / fused | fused 255 | 840 |

Gaur supplies the intermediate model requested for the comparison. Static
register/stack declarations are from the sm_86 build, not measured occupancy
or stall causes. Its 29-state evaluator is already close to TWorld's register
limit; state count alone cannot explain GPU cost. Scalar algebraic counts
come from the model enums; compact support counts describe the saved batched
layout, not the number of arithmetic or transcendental operations executed.

Machine: one RTX 4000 Ada, AMD EPYC 9684X, driver 575.57.08. Use the recorded
CPU bindings, GPU UUID, executable/library hashes and workload when reproducing
this study. The node is shared; repeated paired measurements reduce variation
but do not establish results for other machines.

## Full-solver confirmation

Job 10081: TWorld and Gaur, 1,500/52,500 cells, 1/24/48 ranks, host and CUDA.
One discarded pair followed by three retained pairs; 200 updates at dt=2e-6 s,
five Euler substeps, Godunov. Private MPS served up to 48 concurrent clients on
the one GPU; all 96 configurations had verified allocated CPU bindings.
The identical benchmark stimulus bound is 0.001500001 m in both directions.

All 64 parallel-to-serial checks and 16 serial cross-backend checks pass.
Largest serial CPU/GPU state difference: 2.56e-13. This is numerical parity,
not a model-fidelity measurement. About 4.03 GB of generated meshes/fields were
removed after state/field errors, hashes and phase summaries were exported.

Larger mesh: median maximum-rank second-half elapsed seconds (100 updates),
with critical ionic-phase time reported separately. Initialization and the
first half are excluded from this metric; full wall times remain in the logs.

| Model | Ranks | CPU elapsed | GPU elapsed | CPU ionic | GPU ionic |
|---|---:|---:|---:|---:|---:|
| Gaur | 1 | 27.2673 | 4.1094 | 23.6704 | 0.6561 |
| Gaur | 24 | 1.2968 | 0.8158 | 1.0407 | 0.5345 |
| Gaur | 48 | 0.7965 | 0.8156 | 0.5299 | 0.5459 |
| TWorld | 1 | 60.9182 | 5.3360 | 57.3534 | 1.7605 |
| TWorld | 24 | 2.9197 | 1.7541 | 2.6295 | 1.4508 |
| TWorld | 48 | 1.6085 | 1.7980 | 1.3012 | 1.5060 |

On the small mesh, both models select CPU/24 overall and CUDA/24 among GPU
configurations. On the larger mesh, TWorld selects CPU/48 overall; CUDA/24 is
2.44% faster than CUDA/48, below the 3% selection threshold. For Gaur, the
larger-mesh all-configuration and GPU-only choices remain unresolved.

For TWorld at one GPU client, a representative retained large-mesh profile
has 1.76 s ionic advancement and 3.11 s implicit diffusion. At 24 clients it
has 1.45 s ionic advancement and 0.30 s diffusion. Improving the ionic kernel
alone therefore has different whole-solver limits at different decompositions.

## Resident scaling and regression checks

Job 10083: all four models in one campaign with the same frozen library,
one reserved CPU core and the same GPU. Five substeps at 0.0004 ms; prescribed
quiet voltage with model-specific initialization. Fifty updates at 32/1,094/2,188
cells; ten at 52,500/210,000. Every mode for a size uses identical work length.
Three rotating-order pairs, one discarded warmup and three retained repetitions
per process. These durations are screening workloads, not propagated waveforms.
Transfers, diffusion, process setup and final output are excluded from timing.

All 105 CPU/GPU comparisons of states, rates, compact support and current pass;
largest absolute difference is 1.14e-13. There are 165 process runs and 495
retained timings. Raw arrays were removed immediately after parity/hashes were
exported. CUDA events are also retained; their intervals can include submission
gaps and should not be interpreted as kernel-only execution time.

Median host-execution milliseconds per update (CPU uses one core):

| Model | Cells/client | CPU | Separate CUDA | Fused CUDA |
|---|---:|---:|---:|---:|
| BuenoOrovio | 32 | 0.0146 | 0.0895 | 0.0792 |
| BuenoOrovio | 1,094 | 0.4888 | 0.2160 | 0.2052 |
| BuenoOrovio | 2,188 | 0.9762 | 0.2163 | 0.2053 |
| BuenoOrovio | 52,500 | 23.5143 | 1.1875 | 1.0159 |
| BuenoOrovio | 210,000 | 94.5269 | 3.5337 | 3.3821 |
| TNNP | 32 | 0.0824 | 0.4052 | 0.3904 |
| TNNP | 1,094 | 2.8055 | 1.3878 | 1.3805 |
| TNNP | 2,188 | 5.6131 | 1.3875 | 1.3773 |
| TNNP | 52,500 | 135.4345 | 6.8933 | 6.9195 |
| TNNP | 210,000 | 574.8966 | 25.7153 | 24.7850 |
| Gaur | 32 | 0.1064 | 0.4330 | — |
| Gaur | 1,094 | 3.6627 | 1.2594 | — |
| Gaur | 2,188 | 7.3812 | 1.2826 | — |
| Gaur | 52,500 | 187.4451 | 6.3127 | — |
| Gaur | 210,000 | 784.9261 | 24.1245 | — |
| TWorld | 32 | 0.2719 | 1.1558 | 1.1034 |
| TWorld | 1,094 | 9.3133 | 3.3387 | 3.3294 |
| TWorld | 2,188 | 18.7739 | 3.3399 | 3.3297 |
| TWorld | 52,500 | 475.8266 | 18.0474 | 16.9090 |
| TWorld | 210,000 | 1969.3323 | 66.2496 | 60.7136 |

All four models prefer CPU at the measured 32-cell resident batch. Larger
resident batches favor CUDA over one CPU core, but this does not establish a
whole-solver backend or MPI choice. TWorld fusion has consistent gains of 6.31%
at 52,500 and 8.36% at 210,000 cells; the 1,094/2,188-cell improvements are only
about 0.3%. Gaur's 52,500-cell separate execution is faster than TNNP's despite
having more states and scalar algebraics. Its GPU implementation has no fused
Euler mode; no fused timing is inferred for it.

The descriptive fit `milliseconds/update = a + b*states` uses common CPU and
separate-CUDA modes, four models per batch. At 52,500 cells, CPU R² is 0.987 and
separate-CUDA R² is 0.957. Those four-point fits are dominated by the broad cost
range and hide model-specific residuals: the separate-CUDA TNNP residual is
+2.08 ms/update while Gaur's is -0.61 ms/update. They are not a performance law
or an extrapolation to other ionic models, meshes, drivers or GPUs. CSV, all fit
coefficients/residuals and a marker-only plot with retained-pair ranges are
exported by `setup/summarize_ionic_scaling.py`.

## Consequences for the next optimization

Keep selection per model, mesh and decomposition. Resident 1,094/2,188 cells
approximate the large mesh's 48/24-rank local sizes; 32 approximates the small
mesh's 48-rank local size. The 210,000-cell results are resident screening only,
not full-solver confirmation on a third mesh. The one-client resident result
cannot predict 24/48 concurrent MPS clients.

The next solver improvement should target ionic execution and synchronization
at 24/48 clients while preserving batched parity; validate against the critical
rank and total solver time on multiple meshes. At one client, implicit diffusion
is also a large cost. Keep TWorld's current fusion and Bueno's opt-in selector;
this study makes no automatic production configuration changes. Counter access
is still restricted, so register declarations and timing trends cannot establish
measured GPU stall causes.

Evidence root:
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-tworld-calibration-20261005`.
`resident/results.json`, `pipeline/results.json`, `solver-audit.json`,
`build-manifest.json` and `scaling/{timings.csv,regression.json,ionic-scaling.svg}`
retain compact evidence and machine/library identities. Library: the previous
campaign's `lib-configurable`; its SHA256 is
`8632b13101df7cfe3ccb7e6f9fa325400af63e0288b9f1710dde2a0319327983`.
Both jobs finished and their private MPS service stopped. The normal install
and the other checkout were not rebuilt or modified.
