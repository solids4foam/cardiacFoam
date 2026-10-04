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

Next target RHS resource pressure and small per-rank batch scheduling. Use
multiple global mesh sizes and paired/reversed variant order for sustained MPI
testing. Actual occupancy/spill traffic remains unmeasured (Nsight Compute is
absent). The 48-rank bottleneck is unresolved; do not infer its solution from
halved launch counts. Keep the block-size default at 256.

Evidence root: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`.
Validated candidate: `lib-tworld-euler-fused`; reference: `lib-tworld-block-256`. All characterization
jobs completed and their private MPS services stopped. Compact JSON, profiles,
logs and configurations retain the observations.
