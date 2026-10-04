# Initial electrophysiology GPU profiling validation, 2026-10-04

Slurm job 9982 validated the benchmark preparation on xenosim with OpenFOAM
v2412, an RTX 4000 Ada, driver 575.57.08 and Nsight Systems 2025.5.2.
The isolated CUDA-enabled build uses system CUDA 11.5. The profiler scopes
compiled successfully in libelectroModels; ionic kernels were unchanged from
the previously validated build. Source baseline: `fa49cfa9`, plus this
profiling preparation. Build and run provenance are recorded locally under
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`.

## Checks

Both 1,500-cell and 52,500-cell slabs ran with explicit Godunov and SBDF2
coupling, dt 2 microseconds, five Rush--Larsen substeps and 100 tissue steps
(0.2 ms). Each configuration ran an initial discarded host/CUDA pair, one
measured pair, a separately traced CUDA run and an unprofiled CUDA control.
All selected their expected backend and reached `End`.

All host/CUDA comparisons passed. Across the eight pairs, maximum field
differences were Vm 2.082e-16 V, ionicCurrent 2.501e-14 in stored field units,
and activationTime exactly zero. Profiled versus unprofiled CUDA fields were
identical for all three compared fields in all four configurations.
Every phase profile recorded 100 ionic advances and 600 implicit diffusion
corrections; only SBDF2 recorded 100 ionic refreshes. This early-stimulus
window does not validate completed propagation or an action potential.

## Diagnostic timing and transfer evidence

The node was shared, with one CPU per run. These short runs include startup
and final IO and have only one retained repetition. They establish the
instrumentation and identify costs, not a controlled throughput claim.

| Mesh/coupling | Host wall seconds | CUDA wall seconds |
|---|---:|---:|
| 1,500 / Godunov | 0.982 | 0.766 |
| 1,500 / SBDF2 | 1.068 | 0.823 |
| 52,500 / Godunov | 26.365 | 5.396 |
| 52,500 / SBDF2 | 26.880 | 8.379 |

Inclusive CPU phase times from the separately traced 52,500-cell cases:

| Coupling | Ionic advance seconds | Current refresh seconds | Diffusion seconds | Device-to-host MB |
|---|---:|---:|---:|---:|
| Godunov | 0.961 | absent | 3.573 | 65.100 |
| SBDF2 | 0.974 | 3.001 | 3.531 | 2359.140 |

Transfer sizes include initialization and final IO. The SBDF2 refresh
downloads state/support each tissue step and computes current on the CPU;
this agrees with the code path audit. The Godunov trace contains 600 RHS,
500 state-update and 100 current-scale kernels. Its RHS kernels account for
93.7% of kernel time (0.738 seconds). CUDA initialization is included in
ionic advance; blocking CUDA API time must not be added to kernel time.

Next, obtain longer uncontended baselines and prioritize SBDF2 device current
refresh/ownership, followed by measured constants-transfer or kernel costs.
CPU diffusion remains a substantial whole-solver limit. See
`ELECTROPHYSIOLOGY_GPU_PROFILING.md` for the workflow and staged validation.
