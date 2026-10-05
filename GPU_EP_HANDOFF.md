# GPU electrophysiology: current handoff

Read this first. This replaces the chronological status appendices; historical
snapshots remain in git history through12a312cc. The dedicated optimization
reports below remain the evidence of completed work.

Checkout `/home/simao/cardiacFoam-gpu-characterization`, branch
`GPU-electrophysiology-characterization`. Do not modify the normal install or
`/home/simao/cardiacFoam`. Electromechanics/active tension are outside this work.

## Completed GPU work: reuse it

| Work already completed | Evidence / qualification |
|---|---|
| TNNP Euler fusion and uniform constant residency | [Fusion](EULER_GODUNOV_GPU_FUSION.md), [residency](IONIC_GPU_CONSTANT_RESIDENCY.md); parity passed |
| TWorld intermediate support reduction, fused advance/current, later state loads | [Support](TWORLD_GPU_EULER_OPTIMIZATION.md), [fusion](TWORLD_GPU_EULER_FUSION.md), [scheduling](TWORLD_GPU_RHS_SCHEDULING.md);12→6 launches for five Euler substeps; declared stack reduced; parity passed |
| One-GPU MPI/MPS, block size and CPU allocation binding | [Binding fix](GPU_CPU_PLACEMENT_FIX.md), [block study](TWORLD_GPU_BLOCK_SIZE_STUDY.md);64/128/256 tested,keep256; corrected MPS benefit established |
| Four-model and batch-size calibration | [Four-model study](GPU_IONIC_FOUR_MODEL_STUDY.md), [pipeline](GPU_IONIC_EXECUTION_PIPELINE.md); Bueno4,TNNP17,Gaur29,TWorld93states; batches32–210k,two full-solver meshes,1/24/48ranks |
| Bueno fusion | opt-in; reduced launch count and benefits measured,larger-mesh48-rank stragglers prevent universal default change |
| Gaur eighth-power arithmetic | [Gaur](GAUR_GPU_RHS_OPTIMIZATION.md);~9–11% resident improvement,large-mesh24/48 gains with parity |
| TWorld fixed cubes/fourth powers | [TWorld](TWORLD_GPU_INTEGER_POWERS.md);~9.5% resident/critical ionic gains; mixed original48-rank elapsed and positive independent repeat both retained |

Known before the accuracy study: serial GPU runs can be CPU-diffusion dominated;
MPI reduces diffusion cost and can expose ionic/submission/transfer limitations
on the one GPU. Large TWorld's corrected calibration selected CPU48 overall;
GPU24 vsGPU48 was below the selection margin. These are model/mesh/settings
specific conclusions, not fresh findings from the new serial runs. Early
unrecorded-affinity timing campaigns remain qualified; use corrected evidence.

Freeze the existing optimized ionic build for the numerical study:
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-tworld-powers-20261005/lib-integer-powers`.
Model arithmetic checkpoint5c298213, full confirmation872c5139. No new kernel
optimization is being claimed by the current dt/integrator experiments.

## Distinct current question

Find the fastest configuration of this optimized solver that keeps **activation
and CV within2%** of a spatially/time-characterized reference. Vary outer dt,
ionic dt/substeps and adaptive CPU tolerances. Compare Godunov and SBDF2, CPU
RKF45 and batched CPU/GPU Euler/RL. The new information is the accuracy/stability
limit and cost at that limit, not another fixed-work GPU/MPI benchmark.

The completed10ms Euler temporal study and13k/52k/210k spatial pilot are retained.
Three activated physical probes pass the user's2% mesh-plus-time rule. Far
probes do not activate in10ms, so this does not certify CV across the slab.
[Acceptance evidence](/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005/ACTIVATION_2PCT_CONVERGENCE.md).

## Authoritative remaining study

[Protocol and interpretation](GPU_EP_ACTIVATION_CV_STUDY.md),
[plan](GPU_EP_MATCHED_ACCURACY_PLAN.md), [live job status](GPU_EP_ACCURACY_STUDY_STATUS.md).
55ms,TWorld,20×3×1mm,eight physical probes outside stimulus; fit apparent axial
CV over5.05–16.05mm and track central segment speeds. Reference generation uses the parity-validated quicker backend at24ranks,
Godunov/RL0.5µs on13k/52k/210k,then finest0.25µs. Require≤2% spatial and
halving change for all required activation/CV measures. Candidate runs wait for
this gate. No APD work is launched.

Use parity to avoid duplicate accuracy work. Five paired 4 ms checks cover
reference RL 0.5 µs and both Godunov/SBDF2 Euler/RL at 20 µs / 10 substeps.
Reuse existing implementation parity; verify this additional coupling scope.
At equal 24-rank allocation, choose the quicker prefix backend for references.
Generate fixed-method accuracy once on GPU (12 cases), independent scalar CPU
RKF45 accuracy (6 cases), and CPU timings only for accepted competitive fixed
settings (at most 4), with long parity spot checks. Do not repeat a full CPU/GPU
accuracy product. See the plan/protocol for exact controls.

Pending overlapping 10 ms jobs 10162/10166/10167/10168 and the pending old
CPU-reference/full-duplicate plan 10171–10176 were cancelled before execution.
New jobs use frozen source/templates/launcher copies. CPU serial 10161 remains.
GPU serial 10163 finished 20 attempts: 16 finite completions and 4 coarse
one-substep numerical failures (nonfinite Vm before abort). A shared shell-file
edit caused its launcher to fail after the measurements; outputs are retained,
MPS shutdown checked, and new launchers are frozen to avoid this mistake.

[Propagation ledger](/home/simao/cardiacFoam-runs/electrophysiology-activation-cv-20261005/PROPAGATION_RESULTS.md).
Current submission IDs and dependencies live in the status file. Reuse old
calibration findings; do not present serial diffusion dominance as new research.

## How to interpret results

- Larger dt speedups change the amount of solver work; they are not kernel gains.
- Serial diffusion dominance/MPI usefulness is known; use previous evidence,
  rather than describe it as a new conclusion or reason to rerun calibration.
- New10ms numerical evidence: at2µs,RL/n1 has lower activation difference than
  Euler/n1 for almost equal cost; RL/n5 adds27% walltime for~0.81% reduction in
  that difference. Test whether this numerical plateau holds for55ms/CV.
- Runtime/error selection needs both activation andCV acceptance. Compare equal
  numerical settings for implementation speed,then fastest settings at equal
  accepted accuracy. Keep resource allocation/physical GPU count explicit.
- Single-run timings are screening; use paired repeats only for shortlisted
  comparisons. Preserve failures/missing events and reference uncertainty.

## Remaining implementation investigation, after operating-point selection

The still-open GPU work is finer profiling of voltage upload, kernel submission/
synchronization, current download and host preparation at24/48clients across
both meshes. A transfer/submission/constant-cache change must have heterogeneous
parameter/invalidation parity and a paired full-solver benefit. NsightCompute
hardware counters are restricted; do not infer achieved occupancy from compiler
register counts. This gap is distinct from the current numerical study.
