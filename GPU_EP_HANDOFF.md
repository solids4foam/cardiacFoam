# GPU electrophysiology: current handoff

**Historical handoff, last covering the 6–7 October work.** Start with
[the parent guide and results tables](GPU_ELECTROPHYSIOLOGY_README.md), then
[the branch status](IONIC_GPU_IMPLEMENTATION_STATUS.md).
The proposed next steps below are historical, not current outstanding tasks.

At that checkpoint, this replaced the chronological status appendices; historical
snapshots remain in git history through 12a312cc. The dedicated optimization
reports below remain the evidence of completed work.

Checkout `/home/simao/cardiacFoam-gpu-characterization`, branch
`GPU-electrophysiology-characterization`. Do not modify the normal install or
`/home/simao/cardiacFoam`. Electromechanics/active tension are outside this work.

## Consolidated report

Read [the full accuracy/performance report](GPU_EP_ACCURACY_PERFORMANCE_REPORT.md)
for the converged reference, complete95-rowtable, SBDF2 interpretation, fusion
status, oldrankstudies versuscurrent24-rankaccuracyresults andremainingwork.
This is the standalone report of the 2026-10-06 conclusions.

## Prepared next-step protocol — 2026-10-07

[Staged execution protocol](GPU_EP_NEXT_STEP_PROTOCOL.md) starts with correction
count2→0 ontheorthogonalcase:4msstrictparity,thenpaired55msTWorld timing/
activation validation at25µs/RL/foursubsteps/GPU24. TNNP CPU48 follow-up,
independentNUMA control andGPU batching follow. This is prepared, not submitted.
Production defaults andthe numerical reference remain thebaseline.

## Latest TNNP follow-up completed

[TNNP repeat](TNNP_GPU_MPI_SCALING_CHECK.md),job10364:24executions complete;
allparity/bindings and8GPUclientgroup checks passed. Per200updates,CPU24/48
elapsed2.318/1.440s;GPU24/48 1.823/1.777s. CPU48wins everyretainedpair;
GPU-only24/48 choiceunresolved(<3%,mixedordering). TypicalGPUionic timeflat,
CPUionic timehalves,CPUdiffusion changeslittle. No96-rank limit established.
[Controlled improvement tests](GPU_EP_NEXT_CORE_EXPERIMENTS.md) coverlocality,
communication,correction loops,multi-substepfusion andGPUclient aggregation.
No experimentjobsremain. Same52.5kcalibrationmesh/controls asBueno.

## Latest quick rank check: Bueno–Orovio

[Bueno rank-scaling repeat](BUENO_GPU_MPI_SCALING_CHECK.md) completed36cases,
three retained untracedpairs. TypicalGPUionic time24→48 stays~0.163→0.166s;
CPUdiffusion doesnotimprove beyond24evenCPU-only. FusedGPU elapsed0.764→0.830s;
CPU elapsed0.879→0.727s, per200updates. CPU48lowestmedian; cross-rankdefault
unresolved dueonepairreversal/ranges. Allparity and16MPSclientgroup proofs passed.
24workersGPU-localNUMA0;48spanbothsockets. Allfused48ionicstragglersremoteNUMA1.
Locality/communicationcontrols neededbeforeclaimingcausality. No jobsremain.

## Latest core-work result: all-client GPU timeline

[CUDA timeline report](GPU_EP_GPU_TIMELINE.md): all24clients captured; traced/
untraced full-state parity passed. Current copy is ~0.005s versus ~21s of
blockingwait in the11–55ms interval. Waiting mainly accompanies device work,
including otherclients' required work. Kernel submission is not the dominant
cost. Traceoverhead inflatesCPU gaps, so no full-GPU speedup is inferred.
Hybrid candidates: multi-substepfusion, largerGPU batches/fewerclients, and
independentCPU preparation overlap. GPUdiffusion remains a separate experiment.
Bothcaptures andanalyses complete; no running/pendingexperimentjobs.

## Core-work update: Rush–Larsen fusion

The accuracy campaign is complete. [Rush–Larsen fusion](TWORLD_GPU_RUSH_LARSEN_FUSION.md)
adds an opt-in CUDA path at the selected 25 µs / four-substep workload, with
strict state/field parity and separate detailed host phase diagnostics. Accuracy
library and normal install remain unchanged. Same-settings CPU parity passed.
All checks completed. Median41.622→41.277s (0.83%, mixedpairs); matchedCPU
78.559s. Keepfusionopt-in. Detailedhostphases show dominantGPUwait, not
submission. Noexperimentjobsremain. Use the fusion report for fullresults.

## Resume checkpoint — downstream scope requested by user

Near-stimulus spatial discrepancy is diagnostic, not a studyblocker. Required
activationprobes5.05–18.05mm pluscentralfit/segmentCV retain2%. Rawnear2.05/
3.05mm data preserved. Medium→fine primaryactivation1.269%,CV0.850%,segments
<1% pass. Halfstep10236completed;primarychanges~0.011% pass. Reference accepted,
no furthernear-source spatialconvergence work. No newphysics/kernels.

All authorized accuracy sweeps completed; no running/pendingjobs atlatestcheck.
Updated finest-reference comparisons: studyroot/finest-reference-comparison.json;
summary ACCURACY_SWEEP_COMPLETED.md. Fastest accepted measuredGPU case:
Godunov/RL25µs,4substeps(6.25µs ionic),41.75s. Euler50µs,13substeps,45.25s.
25nonfinite configurations retained. MatchCPU timings/longparity fornewwinners,
repeat/scale selected48/96MPI,then coreprofiling. Referenceh2-halfdt210k0.25µs;
historicalh1gates remain separately documented. No replacementreference run.

Takeaccuracy/runtime/maxdt results,then returnGPUdevelopment:profileupload/
submission/synchronization/download andhostpreparation at highMPI using the
selected numericaloperatingpoint. [Currentstatus](GPU_EP_ACCURACY_STUDY_STATUS.md).

## Two separate studies

1. **Accuracy:** freeze the implementation; vary numerical settings and measure
   activation/CV error, stability and runtime. Current screens and timestep
   searches belong here. CPU RKF45 is an independent numerical-method comparison.
2. **Core updates:** freeze numerical settings; profile and improve GPU execution,
   then compare old/new GPU code and matched CPU/GPU timings with parity. Treat
   MPI scaling as an explicit resource experiment, including selected 48/96 ranks.

Keep separate tables and conclusions. The accuracy study supplies an accepted
workload for core development; reducing solver steps is an accuracy/runtime gain.
Preserve the frozen accuracy build/results while changing core code. Detailed
comparison rules: [study plan](GPU_EP_MATCHED_ACCURACY_PLAN.md).

## Completed GPU work: reuse it

| Work already completed | Evidence / qualification |
|---|---|
| TNNP Euler fusion and uniform constant residency | [Fusion](EULER_GODUNOV_GPU_FUSION.md), [residency](IONIC_GPU_CONSTANT_RESIDENCY.md); parity passed |
| TWorld intermediate support reduction, fused advance/current, later state loads | [Support](TWORLD_GPU_EULER_OPTIMIZATION.md), [fusion](TWORLD_GPU_EULER_FUSION.md), [scheduling](TWORLD_GPU_RHS_SCHEDULING.md);12 → 6 launches for five Euler substeps; declared stack reduced; parity passed |
| One-GPU MPI/MPS, block size and CPU allocation binding | [Binding fix](GPU_CPU_PLACEMENT_FIX.md), [block study](TWORLD_GPU_BLOCK_SIZE_STUDY.md);64/128/256 tested,keep 256; corrected MPS benefit established |
| Four-model and batch-size calibration | [Four-model study](GPU_IONIC_FOUR_MODEL_STUDY.md), [pipeline](GPU_IONIC_EXECUTION_PIPELINE.md); Bueno 4, TNNP 17, Gaur 29, TWorld 93 states; batches 32–210k, two full-solver meshes, 1/24/48 ranks |
| Bueno fusion | opt-in; reduced launch count and benefits measured,larger-mesh 48-rank stragglers prevent universal default change |
| Gaur eighth-power arithmetic | [Gaur](GAUR_GPU_RHS_OPTIMIZATION.md);~9–11% resident improvement,large-mesh 24/48 gains with parity |
| TWorld fixed cubes/fourth powers | [TWorld](TWORLD_GPU_INTEGER_POWERS.md);~9.5% resident/critical ionic gains; mixed original 48-rank elapsed and positive independent repeat both retained |

Known before the accuracy study: serial GPU runs can be CPU-diffusion dominated;
MPI reduces diffusion cost and can expose ionic/submission/transfer limitations
on the one GPU. Large TWorld's corrected calibration selected CPU/48 overall;
GPU/24 vs GPU/48 was below the selection margin. These are model/mesh/settings
specific conclusions, not fresh findings from the new serial runs. Early
unrecorded-affinity timing campaigns remain qualified; use corrected evidence.

Freeze the existing optimized ionic build for the numerical study:
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-tworld-powers-20261005/lib-integer-powers`.
Model arithmetic checkpoint 5c298213, full confirmation 872c5139. No new kernel
optimization is being claimed by the current dt/integrator experiments.

## Distinct current question

Find the fastest configuration of this optimized solver that keeps **activation
and CV within 2%** of a spatially/time-characterized reference. Vary outer dt,
ionic dt/substeps, with declared fixed CPU RKF45 tolerances. Compare Godunov and SBDF2, CPU
RKF45 and batched CPU/GPU Euler/RL. The new information is the accuracy/stability
limit and cost at that limit, not another fixed-work GPU/MPI benchmark.

The completed10 ms Euler temporal study and13k/52k/210k spatial pilot are retained.
Three activated physical probes pass the user's2% mesh-plus-time rule. Far
probes do not activate in10 ms, so this does not certify CV across the slab.
[Acceptance evidence](/home/simao/cardiacFoam-runs/electrophysiology-gpu-spatial-reference-20261005/ACTIVATION_2PCT_CONVERGENCE.md).

## Authoritative remaining study

[Protocol and interpretation](GPU_EP_ACTIVATION_CV_STUDY.md),
[plan](GPU_EP_MATCHED_ACCURACY_PLAN.md), [live job status](GPU_EP_ACCURACY_STUDY_STATUS.md).
55 ms, TWorld, 20 × 3 × 1 mm,eight physical probes outside stimulus; fit apparent axial
CV over5.05–16.05mm and track central segment speeds. Reference generation uses the parity-validated quicker backend at 24 ranks,
Godunov/RL 0.5 µs on13k/52k/210k,then finest 0.25 µs. Require ≤2% spatial and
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
- New10 ms numerical evidence: at 2 µs, RL/n1 has lower activation difference than
  Euler/n1 for almost equal cost; RL/n5 adds 27% walltime for~0.81% reduction in
  that difference. Test whether this numerical plateau holds for55ms/CV.
- Runtime/error selection needs both activation andCV acceptance. Compare equal
  numerical settings for implementation speed,then fastest settings at equal
  accepted accuracy. Keep resource allocation/physical GPU count explicit.
- Single-run timings are screening; use paired repeats only for shortlisted
  comparisons. Preserve failures/missing events and reference uncertainty.

## Remaining implementation investigation, after operating-point selection

The still-open GPU work is finer profiling of voltage upload, kernel submission/
synchronization, current download and host preparation at 24/48 clients across
both meshes. A transfer/submission/constant-cache change must have heterogeneous
parameter/invalidation parity and a paired full-solver benefit. NsightCompute
hardware counters are restricted; do not infer achieved occupancy from compiler
register counts. This gap is distinct from the current numerical study.

Latest corrected job graph and provenance are in the checkpoint/status above.
The sourceManifest hashes preserve each immutable snapshot. MPI Info is master-only;
backend proof must use per-process evidence. Persist timers before export checks.

Coverage verified 2026-10-06 10:32 UTC: at 10 ms, fine Euler reference activates
18,545/52,500 cells (35.324%). Original probes .65/1.25/3.05 mm active,10.05/
18.05 mm inactive; .65/1.25 are inside stimulus. The 10 ms speed ratios are
initial-propagation measurements and do not certify full-slab CV/activation.
Keep the 55 ms outside-source protocol and require actual complete events.
Parity10240 still pending priority; no study simulation running at this check.

Candidate update:fastest10ms activation-onlyGPUsetting isEuler20µs/n5,
35.114s,1.496%relativeATdifference;RL20µs/n5=36.524s,0.867%. CV/full55ms
acceptance pending. AddedtwoGodunov n5 supplements in10241 after mainGPU10237,
frozen de98b768. CPUselected10239 now waits10241 and includes appendedrecords.
Do not claim fastest accepted55ms configuration until reference/CVgates pass.

User correction: the goal is to increase outerdt to the accuracy/stability
boundary;20µs was only an initial screen. SeeGPU_EP_TIMESTEP_PROTOCOL.md.
Newfind_timestep_boundary.py continues from accepted20µs to40/100/200/500/1000,
stops atfirstrejection andrefinesonce. Uses≤2µs ionicstep or fixedRKF tolerances;
macro-alignedprobe sampling and common-time diagnostics handlelargerdt.
Do not call35s pilot setting the final fastest accepted55ms/CV configuration.
SelectedCPU timings must waitfor this expandedGPU search.

Dt-boundary execution:GPUsearch10242afterfastsupplement10241;CPU-RKFsearch
10243after10238;selectedCPU10244afterGPUsearch,replacingcancelled10239.
Snapshot730b1b89 supportslarger nativeprobeintervals/common-time diagnostics.
Do not capthe study at20µs orcallthe35s pilot a finalwinner. Mainladder
40/100/200/500/1000untilfirstrejection,thenintermediatebracketcheck;reuseold
points. Referencefine10235running andhalfstep10236waiting at this check.

User explicitly excludes near-stimulus spatial convergence. Near-source probes
2.05/3.05mm are diagnostic; primary activation5.05–18.05mm and centralCV retain
2%gate. Medium→fine primaryactivation1.269%,CV0.850%;halftime live~0.011%.
Updatecandidate policy snapshot,keep near-source2.223% rawvalue,finish current
halfstep once,then numericalruntime/dt results and returnGPU development.
No extra spatial/source-control cases;do not resurrectnear-source gate.

Count checkpoint:1runningreference(10236),6queuedjobs.20fixedcases,up to30
adaptiveboundary cases,up to4CPUselected timings =>max54queued simulations.
Actualcount stops earlier atlimits. RUN_COUNTS.md/run-counts.json andphase
manifests/results inpropagationroot keepjob/case countsseparate. Noextra
near-stimulus convergence work. Both objectives and allattempts remaintracked.

Terminology correction:CPU RKF45 internalODEstep alreadyadapts percell/time.
The studychanges outerPDE/couplingdeltaT for bothGodunov+RKF45 andSBDF2+RKF45,
withfixedexplicitODEtolerances. NofixedODEdt/substeps forced onRKF45;actual
metadatahasnullsubsteps/nullODEdt. GPU E/R stepsfixed withinruns. Callqueued
work outer-timestep boundarysearch,not adaptiveGPU/RKF45 integration.

13:21UTCcheck:only10236running,CUDA/24MPI,Rush–Larsen/Godunov,fixed0.25µs
outer/ionicstep,210kcells,~49.35/55ms. RKF45notrunningyet. Afterend,10259GPU/
10260CPU-RKFbegin underupdateddownstreamgate;legacyreferenceledgerall-eight
scopeisrecomputedbynewcandidate snapshot. Noadditional near-source work.
