**GPU ODE implementation plan — 2026-10-07**

Objective: determine whether TWorld ODE performance is limited primarily by the
kernel implementation, GPU batch fragmentation, or the coupled service, then
make the first evidence-supported optimization. This implements the priorities
in [the adversarial audit](GPU_ODE_ADVERSARIAL_WORKFLOW.md).

**Evidence checkpoint — 2026-10-09**

The initial representative replay and fixed-global-work ODE screen are now
complete; do not repeat them as if they were still pending. At the accepted
52,500-cell TWorld Godunov/Rush–Larsen point (25 µs outer step, four substeps,
55 ms, 24 ranks), the host solver took 78.559 s, unfused CUDA 41.622 s, and
fused CUDA median 41.277 s. Host versus unfused CUDA is the clean backend
comparison (1.887× measured speedup); the CPU has one timing versus three GPU
timings, so repeat it in balanced order before treating the ratio as stable.
Full saved-output parity passed. Details and exact controls are in
[TWorld fusion results](TWORLD_GPU_RUSH_LARSEN_FUSION.md) and
[the adversarial evidence report](GPU_ODE_ADVERSARIAL_WORKFLOW.md).

The four-model resident Euler matrix measured about 23–41× GPU speedup over
one CPU core, but excludes PDE/MPI and production feedback. The TWorld RL
replay matrix completed 96 configurations/288 repetitions with exact full-state
parity. Q=4 gave the best ODE-only throughput; Q=24/48 did not improve it.
Its 210k cells are a fourfold tiled 52.5k fixture, not physiological mesh data.
These results motivate testing four GPU clients in the solver-facing service;
they do not establish that Q=4 is the coupled-solver optimum. Results are at
[/home/simao/cardiacFoam-runs/gpu-ode-replay-20261009/ode-only-model-matrix-attempt2](/home/simao/cardiacFoam-runs/gpu-ode-replay-20261009/ode-only-model-matrix-attempt2).

The previous Q and representative-window milestones are complete. Retain the
remaining single-process local-batch and controlled P-versus-Q tests only if
the coupled prototype shows a client-count or batch-size bottleneck. The next
code-facing step remains a diagnostic grouped-stream/service prototype with a
real outer-step PDE/MPI barrier, compared against a contemporaneous four-client
MPS arm; also add balanced host timings for the accepted case. No production
default or equation change follows from the ODE-only results alone.

Working checkout: `/home/simao/cardiacFoam-gpu-characterization`.
Baseline source checkpoint: `ba7eb928`. Preserve the normal installation,
`/home/simao/cardiacFoam`, frozen accuracy builds and previous results.
Keep new binaries and artifacts under a fresh directory in
`/home/simao/cardiacFoam-runs`. Record the actual working-tree diff as well as HEAD.

**Required local GPU development and execution setup**

Read these before GPU submission; generic Slurm GPU examples are insufficient:

- [Machine runtime notes](/home/simao/cardiacFoAM_GPU_backup/tutorials/benchmarkGPU/GPU_RUNTIME_NOTES.md):
  GPU visibility, missing NVIDIA device nodes, FPE behavior, and absent GPU GRES.
- [Compilation history](/home/simao/cardiacFoAM_GPU_backup/CUDA_COMPILATION_NOTES.md):
  nvcc/host-compiler and library-path pitfalls. Historical successful compilation
  is not proof of runtime compatibility; prefer the recent working recipe below.
- [Allocation-aware binding](GPU_CPU_PLACEMENT_FIX.md): reservation does not pin
  processes on this node; use the established allocation-to-Linux-CPU mapping.
- [Hardware/profiler constraints](GPU_EP_HARDWARE_RESEARCH.md): CUDA version and
  driver constraints, counter permission failure versus actual CUDA execution.
- [Recent RL build recipe](/home/simao/cardiacFoam-runs/electrophysiology-gpu-rl-fusion-20261006/build.slurm)
  and [working 24-rank launch](/home/simao/cardiacFoam-runs/electrophysiology-gpu-rl-fusion-20261006/benchmark24-final.slurm).
- [Private MPS wrapper](tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/setup/run_single_gpu_mpi_mps.sh)
  and [CPU binding helper](tutorials/electrophysiologyProtocols/ionicModelGPUBackendParity/setup/slurm_cpu_binding.py).

Read-only verification on 2026-10-07 confirmed `xenosim` has `Gres=(null)`,
`TaskPlugin=task/none`, and a 24-CPU/30-minute limit on `dev`; `main` can accommodate
48 tasks. Recheck at execution time. Absence of GPU GRES does not imply absence
of the physical GPU. Do not add `--gres=gpu:1` or `--gpus=1` unless configuration
has changed. CPU allocations do not reserve the GPU exclusively.

Use a real single-node Slurm allocation and the corrected affinity helper for
benchmark clients and MPS. A 48-client run with a dedicated coordinator and MPS
service core requires at least 50 CPUs. Do not oversubscribe a 24-CPU `dev`
allocation. Keep the initial plan's
30-minute limit even on `main`. Explicitly record rank bindings.

Start from OpenFOAM v2412 and the recent isolated build recipe:
`CARDIAC_ENABLE_CUDA=1`, `CUDA_HOME=/usr/lib/cuda`,
`CUDA_HOST_CXX=/usr/bin/g++-10`, `NVARCH=86`. This checkout's Make/options uses
`CUDA_HOST_CXX`; older notes also show other host-compiler mechanisms. Select
fresh `FOAM_USER_APPBIN`/`FOAM_USER_LIBBIN` and matching runtime library paths;
record `nvcc --version`, `ldd`, library hashes and actual loaded build. Do not
overwrite the frozen baseline or switch to the installed CUDA 13.1 merely
because it compiles. Compiler/native-sm_89 comparisons are later experiments.

For execution use the established `FOAM_SIGFPE=false`, `OMP_NUM_THREADS=1` and
explicit device selection. Keep explicit finite-value checks: disabling the
OpenFOAM trap works around CUDA initialization behavior, not numerical failure.
Verify `nvidia-smi -L` and an actual CUDA allocation/kernel inside the allocation;
never accept CPU fallback as a GPU measurement. If visibility fails, distinguish
sandbox access from missing `/dev/nvidia*` and runtime/library mismatch. The
documented device-node remedy is `nvidia-modprobe -u -c=0` when that diagnosed
condition applies; follow tool permission requirements and do not change drivers
or system configuration. An Nsight counter permission error does not prohibit
ordinary CUDA execution.

Acquire `/home/simao/cardiacFoam-runs/.single-gpu-benchmark.lock` and inspect
existing GPU processes/MPS before GPU work. Reuse or faithfully adapt the current
wrapper's ownership rules for the replay executable: private pipe/log directories,
allocated CPU affinity, client evidence and cleanup of only the service it starts.
Do not stop unrelated processes or attach to an unrelated MPS service. This lock
coordinates participating benchmarks; it does not exclude every other user's GPU
work. Save device-use evidence during retained measurements and mark/exclude
contaminated samples under the declared protocol.

Persist the effective environment, chosen launch recipe and preflight outcome in
the agent's run handoff. A sandbox controller-access failure is not evidence that
Slurm/GPU is unavailable; use the normal escalation mechanism when required.

**Milestone 1 — Representative Rush–Larsen replay**

Implement a separate resident benchmark, reusing existing CUDA entry points and
the established parity helpers. Do not change production equations or kernels.

- TWorld, float64, prescribed voltage, Godunov semantics, outer dt 25 µs and four
  ionic substeps of 6.25 µs. Explicitly handle the model's time and voltage units.
- Support existing separate and fused RL execution, including final RHS/current
  and final rates/support. Reset every repetition to identical initial data.
- Define a versioned replay fixture containing cell IDs, initial states,
  parameters, outer-step voltage inputs, physical start time and stimulus data.
  Retain source/library hashes and units. Validate dimensions and finite values.
- Locate reusable accepted-run data first. If missing, harvest bounded windows
  from the existing accepted TWorld case through an isolated diagnostic run.
  Preserve the existing numerical settings. Include rest, upstroke, plateau and
  a spatial mixture. Label fabricated/replicated fixtures as such; they are
  smoke or scaling fixtures, not newly validated physiological trajectories.
- Include a heterogeneous fixture and parameter mutation checks. Report its
  provenance and whether it represents production data or a constructed control.
- Resident mode preloads input data and excludes initialization, PDE and timed
  host transfers. A separate service mode includes per-update voltage staging,
  current return and completion. Do not mix those timings.
- Report host elapsed time, CUDA-event elapsed time, cell-updates/s,
  cell-substeps/s, expected RHS/current evaluations and actual execution mode.
  Event intervals are not pure arithmetic time.

Validation: compare all states, rates, support and current against the existing
separate GPU path and established CPU reference where available. Reuse the
existing tolerances. Include 257 cells for a partial block, stimulus transitions,
state reset, and host/device roundtrip. Check replay partition/reassembly by cell
ID. Reject malformed fixtures and inconsistent replay metadata.

Deliverables: executable/build target, fixture format and bounded fixture
generator/importer, runner, validation outputs, and concise usage documentation.
Gate: successful isolated build and meaningful parity checks before timing claims.

**Milestone 2 — Fixed-work batch and client baseline**

Use the milestone-1 harness to separate global cells `N`, GPU clients `Q`, CPU
workers `P` and physical GPUs `G`. Start with `G=1`; no CPU PDE work in the
resident experiment. All clients execute the same total global ionic work.

First validate single-client execution and a small concurrent-client smoke test.
Then screen the following bounded matrix if the harness and allocation permit:

| Control | Values | Purpose |
|---|---|---|
| Global cells | 52,500; then 210,000 | Detect size dependence |
| GPU clients at fixed global cells | 1, 4, 24, 48 | Measure the cost/benefit of fragmentation and concurrent clients |
| Isolated cells per client | 1,094; 2,188; 52,500 | Characterize local batch shape; separate experiment from fixed global work |
| Execution organization | One large grid; equivalent partitioned grids in one process; multiple MPS processes | Distinguish grid fragmentation from process/client effects |
| Cadence | Sustained resident execution; completion at each outer update | Separate throughput potential from feedback latency |

Use existing private-MPS and Slurm-affinity helpers. Reserve sufficient CPUs for
clients and record actual affinity and MPS service placement. Do not use cores
outside the allocation or alter another service. Preserve original cell order,
parameters and forcing across organizations. Synchronize measurement boundaries
and use a common global elapsed window. Report coordination costs and late-client
distributions. Do not sum overlapping kernel durations or per-rank waits.

Use one discarded warmup and three paired/rotating-order repetitions for the
screen. Extend sample length until timer granularity/startup does not dominate;
report sample duration. This is screening, not statistical proof. Keep detailed
tracing outside the retained performance samples.

Gate and decision:

- Large batch clearly faster than equivalent fragmented work: develop an
  aggregation prototype and measure its communication cost.
- Resident performance similarly poor across organizations: prioritize
  multi-substep/RHS experiments.
- Resident execution good but service execution slow: investigate staging,
  completion cadence and arrival imbalance.
- Mixed or noise-sized differences: retain an inconclusive result; do not
  select a default or launch a broad sweep merely to obtain a winner.

Deliverables: raw records, source/binary/fixture manifest, parity summary,
throughput/latency tables, batch/client plot, and a short decision report.

**Milestone 3 — One selected implementation experiment**

Choose only after milestone 2. Candidate A is all four RL substeps plus final
current in one kernel. Candidate B is fewer GPU service clients with persistent
aggregated states. Heterogeneous-constant residency is an independent candidate
when measured preparation/upload cost warrants it.

Freeze precision, method, dt, substep count and output contract. Audit old-state
dependencies, stimulus time, constants invalidation, support/rate access and
restart before implementation. Measure compiler resources, but require an
unprofiled timing benefit; fewer launches/registers alone are not success.

**Milestone 4 — Coupled validation and promotion**

Compare the selected change in the accepted 52,500-cell, 55 ms TWorld case,
initially at 24 CPU ranks. Keep CPU diffusion settings fixed. Confirm complete
state/current/field parity, existing activation/CV acceptance and restart/IO.
Include aggregation communication if applicable. Record complete wall time and
steady-state intervals separately. Use a predeclared paired-repeat budget and
report uncertainty before recommending a default. Follow with 48 ranks only
when the first confirmation passes and answers a remaining scaling question.

Nonorthogonal-correction changes, precision changes, new integration methods and
GPU diffusion are separate experiments. They must not be folded into this
implementation comparison.

**Delegated first task**

One agent with low reasoning effort owns milestones 1 and 2, in that order.
It may implement the harness and run bounded validation/baseline jobs. Use at
most one new Slurm allocation initially, with a 30-minute wall limit; build and
smoke checks take priority over the complete matrix. If the build or allocation
prevents measurements, leave reproducible launch scripts and state the exact
blocker. Do not fabricate results or label an unrun matrix complete.

The agent must report changed files, validations actually run, pending job IDs,
remaining fixture gaps and the evidence-supported next action. It must not
start milestones 3–4, change production defaults, merge or commit the work.
This keeps the first delivery reviewable before a substantial kernel or service
rewrite. The primary agent reviews its implementation and scientific conclusions.

**Follow-up review checkpoint — 2026-10-07**

Initial job 10368 built the diagnostic harness and passed the existing TWorld
CPU/GPU and separate/fused RL checks. The new constructed replay failed finite
output checks at exactly zero mV, where an existing GHK expression has a removable
singularity. The original failure is retained. Changing the constructed fixture
to avoid zero is a smoke-input adjustment, not a fix to the production equation.
There are no valid new replay timings from that attempt.

The primary agent reviewed the harness and authorized a second bounded
allocation after the user's instruction to follow the work. The first-allocation
cap was an initial review checkpoint, not a requirement for fresh user permission.
Before accepting results, strengthen fixture-contract validation, cross-cadence
and same-fixture client parity, fresh barrier/output ownership, common stop-time
measurement and coordinator affinity. Persist fresh attempt artifacts and report
submitted job IDs and actual completion. Physiological replay and the full
batch/client baseline remain incomplete until their gates pass.

**Physiological gate and bounded screen — 2026-10-07**

Jobs 10406 (harvest, followed by export recovery) and 10407 (replay) establish
exact staged inputs at 0, 2, 25 and 50 ms. The diagnostic full solver passes the
accepted comparison at all five saved times. Each replay uses 52,500 cells and
32 outer updates. Separate and fused GPU outputs match the captured complete
contract exactly; the CPU reference passes the declared elementwise tolerance.
This completes the representative-fixture gate for these four windows, not a
whole-cycle or multi-model validation.

The primary agent reviewed and authorized job 10408: one 8-CPU, 30-minute dev
allocation comparing one large grid, four sequential grids in one process, and
four MPS clients. Precision, method, global work, forcing and production library
are fixed. All organizations use the same private MPS service. There are 36
organization/cadence/window parity gates followed by 108 samples in three
rotating paired repetitions. Samples below 100 ms are ineligible for choosing
an optimization. No 24/48-client expansion or production optimization is part
of this allocation.

The CPU reservation includes a coordinator, four submitting clients and a
separate core for MPS control/server work. A 48-client run with these dedicated
roles would need at least 50 CPU cores; the older 49-core helper minimum counts
only the coordinator and clients. Actual affinities and simultaneously attached
MPS client PIDs are checked at each measurement boundary. Frozen inputs and
failed arrays are retained; successfully validated derived arrays may be removed
after saving their hashes and per-contract comparison results.

Job 10408 completed the first screen: 36 correctness gates and 108 measured
arms passed complete contract comparisons, all 144 MPS/affinity checkpoints
passed, and all samples exceeded 100 ms. The four-client MPS organization had a
median paired time ratio of 0.846 versus one large grid (range 0.838–0.848).
Four serial grids in one process had ratio 1.591 (range 1.586–1.595). This is a
strong screen-level organization effect, not a causal MPS or kernel diagnosis.
All settings, limits and recommended next experiment are in
[the completed adversarial analysis](GPU_ODE_ADVERSARIAL_WORKFLOW.md).

Job 10488 completed the four-stream control with exit code zero. The 36 parity
gates and 108 timing outputs passed exact full-contract checks; SASS machine-word
hashes matched the production library for both measured kernels. For resident
work, four streams took 0.84665 times the one-grid time and 0.53239 times the
four-serial-grid time across 12 paired comparisons. Historical Q4 MPS resident
times are within 0.1% per window, but that is a cross-allocation comparison.
Variable pre-arm clocks, an existing small graphics context and absent global
PDE/MPI barriers limit causal and solver-level claims. See the handoff and audit
linked from the adversarial analysis.

**Recommended next step**

Build a diagnostic solver-facing grouped-stream/service prototype that preserves
the real outer-step PDE/MPI barrier, voltage staging, current return and stable
cell mapping. Compare it against a contemporaneous four-client MPS implementation
under the same dependencies, CPU binding and allocation. Include a balanced host
arm to strengthen the existing single-sample CPU baseline. Verify full end-to-end
time and the accepted numerical/solver checks on the 55 ms case. The ODE-only
Q=4 result motivates this bounded test but does not determine its winner. Do not
promote a production default or expand the client/model sweep before the coupled
result.
