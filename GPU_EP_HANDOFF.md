# GPU electrophysiology checkpoint — 2026-10-04

Continue Euler/Godunov ionic efficiency in `GPU-electrophysiology-characterization`
at `/home/simao/cardiacFoam-gpu-characterization`. Mechanics, active tension and
higher-order integration remain deferred. Previous solver change: `178086cf`.

The resumed study found and fixed CPU binding outside Slurm reservations.
The MPI harness now validates allocation topology, pins every rank and records
its affinity; the private MPS service uses the same allocated CPU set.
Earlier 48-rank numerical checks remain valid, but its unrecorded CPU affinity
makes the old speedup numbers provisional. See [placement fix](GPU_CPU_PLACEMENT_FIX.md).

The completed [block-size study](TWORLD_GPU_BLOCK_SIZE_STUDY.md) tested 64/128/256
threads at 1/16/24/48 ranks on **one 52,500-cell mesh**. All saved states matched
exactly across builds. Smaller blocks produced only about 0–1.2% elapsed benefit
at 24/48 ranks; keep the default at 256. Controlled normal/MPS comparison at
16 ranks showed 3.15 times faster sustained execution with MPS. No corrected
normal-CUDA 48-rank comparison exists. These results do not establish an optimum
for other mesh sizes or models.

TWorld Euler RHS/update and final RHS/current fusion is now implemented and
validated. See [fusion results](TWORLD_GPU_EULER_FUSION.md). Launches halve from
12 to 6 for five substeps. Scalar, heterogeneous, voltage, state round-trip and
full final support checks pass. Two-mesh serial and 1/24/48-rank MPS saved states
match baseline byte-for-byte; the existing Rush–Larsen path also passes.

On the 52,500-cell sustained workload, serial ionic time improves about 5.4%
and the 24-rank critical ionic phase about 4.2%. Total 24-rank elapsed time is
slightly slower; no clear ionic benefit is demonstrated at 48 ranks. Large
48-rank elapsed differences coincide with diffusion/waiting variation. Short
serial whole-run medians were also slightly slower despite reduced kernel time.
Keep these distinctions when discussing performance.

The first RHS resource optimization now moves 92 old-state loads to their
first uses without changing any equation tokens. Advancing Euler compiler
spill loads drop from 1,868 to 948 bytes, stack from 1,384 to 840 bytes;
registers remain 255. See [RHS scheduling results](TWORLD_GPU_RHS_SCHEDULING.md).

Scalar/GPU parity passes. Paired 1,500/52,500-cell Godunov/Euler studies at
1/24/48 ranks pass all state/field checks (largest cross-build state difference
5.42e-20). On the large mesh, serial ionic time improves about 3.8%; typical
rank ionic time improves about 2–3% at 24/48 ranks. Critical 48-rank changes
remain variable, and the small mesh shows no meaningful parallel benefit.
Do not interpret elapsed differences as pure GPU speedups.

A baseline small-mesh failure was traced to two cell centres exactly on the
stimulus-box boundary. The corrected paired study records a 1 nm x/y boundary
offset for both builds; production stimulus code and benchmark defaults stay
unchanged. Keep this setting when reproducing those results and reject references
with different forcing. The aborted campaign is excluded from conclusions.

The next [resource study](GPU_EP_HARDWARE_RESEARCH.md) tested two/three-block
launch bounds on five resident batch sizes. CUDA predicts 16.7/33.3/50% potential
occupancy for current/two/three-block variants. Higher bounds increase spilling;
52,500-cell timings regress, whereas three blocks improve 210,000-cell timings
about 1.97% in all three pairs. All states and existing GPU parity tests pass.
Keep the production default; neither a larger-mesh whole-solver improvement nor
48-client concurrent behavior has been established for these bounds.

Nsight Compute exists outside PATH. The latest installed version rejects the
driver; the older compatible version reports restricted counter access
(`ERR_NVGPUCTRPERM`). Actual occupancy, dynamic spill traffic and stall reasons
remain unmeasured. Next reduce temporary lifetimes/evaluate smaller RHS groups,
then compare compiler/native-architecture choices and multi-mesh MPI timings.
Keep Godunov/Euler and double precision.

Evidence root: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`.
Validated candidate: `lib-tworld-euler-fused`; reference: `lib-tworld-block-256`. All characterization
jobs completed and their private MPS services stopped. Compact JSON, profiles,
logs and configurations retain the observations.

Latest evidence root: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-rhs-20261004`;
validated library: `lib-late-state-loads`, baseline from the previous root's
`lib-tworld-euler-fused`. Compiler diagnostics, expressions, resident timings,
paired phase/state summaries and reproducible scripts are retained. All jobs
finished; no experiment or private MPS service is pending.

Resource/research evidence: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-resource-20261005`.
Jobs 10071/10072 completed timings/parity. No experiment or private MPS service
is pending. CUDA 13 shared-memory spilling and CUDA Graphs are researched
candidates with compatibility/coupling constraints, not adopted changes.


Latest extension — 2026-10-05: [reduced-model calibration](GPU_IONIC_EXECUTION_PIPELINE.md)
now covers TNNP (17 states) and Bueno–Orovio (4 states), resident batches from
32 to 210,000 cells, and two meshes at 1/24/48 ranks. Bueno Euler fusion is
implemented but **opt-in** (`batchedEulerFusion true;`); separate remains the
default because larger-mesh 48-rank stragglers can regress despite improved
typical-rank time. Small-mesh critical ionic time improves about 31%/42% at
24/48 clients; resident 52,500-cell execution improves about 18%.

The repeatable pipeline records machine/build/workload, validates batched
parity, compares host/CUDA and both Bueno kernel paths, and reports GPU-only
choices independently of the all-configuration result. Recommendations require
consistent paired wins and a meaningful margin. No scalar RKF45, physiological
model fidelity or SBDF2 accuracy study was added; current focus remains GPU.

Evidence root: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-reduced-20261005`.
Timing libraries: `lib-reduced` and previous `lib-late-state-loads`; final
selectable library: `lib-configurable`. Both selector settings pass multi-mesh
MPI parity; trace counts confirm 12/6 launches per update. All jobs/services
finished. Compact evidence survives removal of about 2.25 GB of generated data.

Latest extension — 2026-10-05: [four-model scaling study](GPU_IONIC_FOUR_MODEL_STUDY.md)
adds Gaur (29 states) and TWorld (93) to the calibration. One common resident
campaign covers all four models at five batch sizes; all 105 CPU/GPU parity
checks pass. TWorld fusion improves resident execution by 6.3%/8.4% at
52,500/210,000 cells. Gaur uses separate kernels and demonstrates why state
count alone cannot predict GPU cost. Descriptive regressions and plots are
exported, with no extrapolation or automatic model/backend substitution.

Full TWorld/Gaur confirmation covers two meshes at 1/24/48 ranks: 96
configurations, verified allocated affinities and up to 48 clients on one GPU.
Small meshes select host/24 overall and CUDA/24 within GPU configurations.
Large TWorld selects host/48 overall; its GPU-only choice remains unresolved
(24 versus 48 ranks differs by 2.44%). Large Gaur choices remain unresolved.
At one TWorld GPU client, implicit diffusion exceeds ionic time; at 24 clients
ionic advancement dominates. Future improvements must report critical-rank
and whole-solver results across meshes.

Evidence: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-tworld-calibration-20261005`.
Jobs 10081/10083 and the private MPS service finished. About 4.03 GB of generated
solver data were pruned after export; resident raw arrays were also removed.
Normal install and the other checkout remain untouched.

Latest RHS work — 2026-10-05: [Gaur arithmetic specialization](GAUR_GPU_RHS_OPTIMIZATION.md)
replaces eight fixed eighth powers with three float64 multiplications each.
Independent scalar/CPU-batched/GPU equation/Euler parity covers branch boundaries,
release conditions, both voltage modes, support/current and state roundtrip.
Matched resident GPU execution improves about 9–11%; on 52,500 cells, critical
ionic time improves about 10–11% and measured whole-solver time improves about
8%/10% at 24/48 ranks, consistently across retained pairs.

Small/48 has no reliable whole-solver improvement: the first campaign regresses
6% despite faster ionic time and unchanged iteration totals; an independent
repeat is near flat with mixed ordering. Both results are retained. A separate
load/store scheduling prototype has only 1.4–1.5% large-batch gains and is not
selected. Declared Gaur registers remain 254 and stack zero for the arithmetic
change; the gain comes without lower declared register usage.

The solver calibration now accepts a baseline CUDA library for every model.
Evidence: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-gaur-rhs-20261005`,
final candidate `lib-power8`. Original/focused solver campaigns complete
72/24 configurations, with parity, allocated CPU bindings and up to 48 MPS
clients verified. All jobs/services finish and generated data are pruned.
Next arithmetic target: TWorld's fixed cubes/fourth powers, with its existing
scalar/full/compact/fused parity gates and multi-mesh MPI confirmation.

Latest RHS work — 2026-10-05: [TWorld fixed powers](TWORLD_GPU_INTEGER_POWERS.md)
replaces six cubes/six fourth powers with float64 multiplication. Expanded
scalar/full/compact/fused parity passes; resident GPU gains are about 9.5–9.6%
at 52,500/210,000 cells. On 52,500 cells, the full solver consistently improves
critical ionic time about 9.5%/9.7% and elapsed about 4.8%/9.9% at 1/24 ranks.

Original 48-rank elapsed results are mixed, with a 7.1% median regression;
a focused independent GPU-only repeat improves in all pairs, about 8.6% ionic
and 6.3% elapsed. The earlier regression is not reproduced. Both campaigns stay
visible; no universal 48-rank gain is claimed. Typical-rank ionic improves
consistently across both campaigns while critical-rank/diffusion variation matters.

Jobs 10102/10107 complete 72/16 configurations, all parity and allocated binding
checks pass, and up to 48 clients share one GPU. All jobs/private MPS services
finish; about 5.71 GB of solver output plus resident raw arrays are pruned.
Evidence: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-tworld-powers-20261005`.
Baseline is the prior Gaur `lib-power8`; candidate is `lib-integer-powers`.
Source checkpoint: `5c298213`. Normal install and the other checkout are untouched.

Next focus: instrument voltage upload, kernel submission/synchronization,
current download and host preparation inside ionic advancement, comparing
median/critical ranks at 24/48 clients across both meshes before selecting a
submission/transfer change. Constant-only RHS caching is another candidate,
requiring heterogeneous-constant and invalidation parity. Current focus remains
GPU Godunov/Euler batched parity; electromechanics/SBDF2 remain deferred.

Next study agreed — runtime at matched accuracy:
[study specification](GPU_EP_MATCHED_ACCURACY_PLAN.md). Use serial refined Euler
and a refined Rush–Larsen cross-check on the same meshes; compare actual scalar
adaptive RKF45 CPU, batched CPU Euler/RL and one-GPU Euler/RL at 1/24/48/96 ranks.
Sweep outer dt separately from ODE substeps/tolerances and select fastest passing
settings at declared error budgets. Existing benchmarks use backward diffusion;
the accuracy runner must record/fix PDE scheme as well as ionic method. No
matched-accuracy measurements have been run yet. Start with an upstroke/
propagation pilot, then a full action potential before larger-mesh scaling.

Study extension: winner tables include outer deltaT and Euler/Rush–Larsen
`batchedSubsteps` (the requested integrationSteps), resulting ODE dt, or RKF45
tolerances and measured adaptive work. Common-physical-time plots compare
trajectory error, cumulative runtime and phase costs; adaptive accepted-step
tracing needs explicit instrumentation and is not yet available. Verify reserved
CPU resources and actual MPS clients for 96-rank runs before drawing conclusions.

Reference launch — 2026-10-05: user requested parallel reference first.
Jobs 10108/10110 complete the small-mesh 48-versus-1-rank 10 microsecond setup
check; parity passes. Job 10109 is running 48-rank CPU TWorld 10 ms references
on the two existing meshes: Euler 0.5/0.25/0.125 microseconds, then RL 0.125
microseconds, one substep, Euler diffusion ddt/Godunov. Job 10111 is queued
after it for compact refinement comparisons/log compression. Reference status
remains candidate until refinement and adequate decomposition checks pass.
Evidence: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-accuracy-reference-20261005`.
New fixed-step reference/export and comparison runners live in the parity
tutorial's setup directory; adaptive RKF45 accuracy sweeps are not run yet.

Study status checkpoint — 2026-10-05:
[working study status](GPU_EP_ACCURACY_STUDY_STATUS.md) records current settings,
job/sequence states, partial comparisons and next gates. Four Euler candidates
are complete; 10109 is running large/0.125 µs, with the remaining fine Euler/RL
cases next. 10111 waits on successful completion. Euler 0.5 versus 0.25 µs
shows about 1.9 mV maximum saved-field difference on both meshes, so coarse
reference accuracy is not certified. The short decomposition check passes;
longer checks, declared error budgets and finer/cross-method results remain.

Convergence extension — user requested a fixed-mesh temporal limit and a spatial
activation-time floor. The plan now separates outer-dt refinement, RKF45
ODE-tolerance refinement and uniform spatial refinement. Six Euler references
complete; 0.25→0.125 µs field changes are about 0.93–0.97 mV and activation changes
2.36–2.54 µs, so reference acceptance remains pending. Jobs 10113/10114 add scalar
RKF45; 10118/10119 add Euler 0.0625/0.03125 µs. Spatial 10116/10117 uses 175×75,
350×150,700×300 on 24 ranks with interpolated fixed-location activation probes.
Live ledgers/CSV/JSON and temporal/activation plots are in the two evidence roots;
see the study plan and status file for links. No convergence floor is certified.

Results review (2026-10-05, ~16:10 UTC): all 16 temporal and three spatial cases
complete. Euler voltage changes show first-order refinement through 0.03125 µs;
last-halving activation changes 0.634/0.590 µs. Rush–Larsen agrees closely with
scalar RKF45 at outer 0.125 µs, and both RKF45 tolerance pairs export identical
Vm/current/activation. Spatial arrival changes at x=3.05 mm remain 72.625 then
58.325 µs; near-source changes are nonuniform. Cell-centre box forcing changes
effective stimulated volume between grids; source-aligned mesh follow-up is
proposed, not launched. Medium-grid full 10 ms 24/48-rank fields pass existing
parity tolerances. Jobs 10120/10121 run/analyse 210k-cell dt halving to 0.0625 µs.
See rewritten GPU_EP_ACCURACY_STUDY_STATUS.md and evidence ledgers/plots.
No reference accepted or matched-accuracy performance winner claimed. Return to
CPU/GPU fixed-mesh sweeps after this targeted verification and budget selection.

Finest-grid results checked: 10120/10121 both complete; no remaining study jobs.
210k-cell dt 0.125→0.0625 µs changes interpolated activation at x=3.05 mm by
0.404062 µs versus the 58.3255 µs mesh change. Other activated probes change
0.053069/0.063913 µs. Full-field max Vm change 0.472076 mV; at 10 ms activation
max change 1.268183 µs among commonly activated cells, six mask mismatches.
Reference acceptance still requires a declared observable/error budget. The
spatial/source-discretization effect is much larger locally, but no universal
floor is established. Fixed-mesh matched-accuracy CPU/GPU sweeps are next;
source-aligned spatial work remains separate. Evidence in FINE_DT_RESULTS.md
and fine-dt-comparison.json under the spatial evidence root.

User clarification: microsecond activation differences are acceptable; focus on
actual fixed-mesh convergence and accuracy/time/stability curves, using the old
benchmark backup's structure. Primary mesh is 350×150×1=52,500, domain20×3×1mm,
TWorld93states,10msGodunov/implicitEuler. The old420k-cell3Dmesh is a different
study. benchmark_work_precision.py now summarizes CPU references versus fine
Euler .03125us, plots cost/error, and sweeps CPU/GPU larger dt andsubsteps.
Real GPU/MPS scout10160 passed; CPUserial10161 running. GPUserial10163 runs20
configs; 48rank screen10162 runs52configs after10163/capacity. Node188/192CPUs
allocated at launch. Dependencies serialize GPU use; privateMPS plusGPUlock.
Reports in electrophysiology-work-precision-20261005 and sibling reference-summary.
Failures retained; finite completion is only10ms stability evidence. 1/24/48/96
shortlist/repeats still required. Commits b77a4916 and1aaccc50 introduce harness.

Joint convergence/SBDF2 extension: see GPU_EP_CONVERGENCE_STOPPING.md. Euler
activated-probe temporal changes are <10% of spatial changes, so stop further
Euler reference refinement for those pilot observables. New runner coupling
option selects Godunov/Euler or SBDF2/backward; refresh counts checked on all
ranks. Cross-scheme comparisons are explicit, preserving physics/mesh guards.
CPU17-case study includes matched Godunov/SBDF2 RKF45 dt 0.5/1/2/10/20 µs,
SBDF2 batched Euler/RL dt2/10/20 µs with10substeps and an ODE tolerance check.
Selected SBDF2/RKF45 spatial stage adds coarse/fine grids using medium at2µs.
Jobs: 10165 scouts,10166 CPU24,10168 spatialCPU24,10167 GPU1 sixcases. Original
10162 screen now depends on10167, which depends on currentGPUserial10163.
Evidence in electrophysiology-sbdf2-accuracy-20261005. No actual SBDF2 order or
accuracy result yet at launch. Commit cf38082b; only config/analysis changes.

User convergence rule supersedes earlier heuristic: ≤2% spatial change at small
dt, then ≤2% on timestep halving. Completed Euler pilot passes all three activated
physical probes: worst spatial1.6013%, temporal0.0111%. Accept52,500cells for the
10ms local activation study, not far-probe/CV/APD claims. See
GPU_EP_PAPER_STUDY_DESIGN.md for fixed-substep versus fixed-ionic-dt controls,
RKF45 tolerance control, same-method parity versus accuracy-constrained runtime,
1/24/48/96MPI, model/mesh extensions and paper figures. SBDF2 scouts passed.
Pending spatial10168 now adds fine-grid dt1µs after dt2µs. Relative activation
and normalized Vm RMS added to new accuracy JSON/plots. No equation changes.

Activation/CV authorized and launched: see GPU_EP_ACTIVATION_CV_STUDY.md.
55ms, eight cellPoint probes outside source; central fitted/segment CV. New
benchmark_propagation.py reference RL0.5µs on13k/52k/210k, fine0.25µs,CPU48.
Scout10170 passed; refs10171/72/73/74 sequential; CPU24 candidate10175,GPU24
candidate10176 after refs and priorGPU screen10162 exits. Candidate2%gate
requires all eight activation events, fitted CV and four central segments;
refinement failure prevents candidate launch.22CPU/16GPUcases includeRL2µs/n1
based on new actual pilot findings:223s with8.929µs activation difference;
Euler2µs/n1=221s,40.119µs. RL1→5substeps=27%moretime for~0.81%error reduction.
SerialGPU phase split82–84%diffusion; distinguish timestep gain from kernel gain
and use MPI to reduce diffusion, then measure ionic bottleneck. NoAPD cases.
