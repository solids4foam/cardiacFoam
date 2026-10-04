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

Next: implement TWorld Euler RHS/update fusion and final RHS/current fusion,
keeping full final support and rates. Check heterogeneous constants, voltage
handling, scalar parity and restart continuity, then compare untraced timings
on small and large meshes and inspect kernel traces. Register demand/spill
traffic could limit the improvement; do not infer speedup from launch counts.

Evidence root: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`.
Baseline for the next experiment: `lib-tworld-block-256`. All characterization
jobs completed and their private MPS services stopped. Compact JSON, profiles,
logs and configurations retain the observations.
