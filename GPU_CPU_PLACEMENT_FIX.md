# Allocation-aware CPU placement for one-GPU benchmarks

The block-size experiment exposed a benchmark launcher error before choosing
a GPU default. On xenosim, Slurm uses `TaskPlugin=task/none`; a CPU reservation
does not restrict process affinity. The previous `mpirun --host ... --bind-to
hwthread` command selected CPUs from the whole machine. A live 24-rank probe
found ranks on CPUs 0–11 and 96–107 while job 10041 reserved 88–95, 120–123
and 180–191. The daemon's topology confirms these IDs map directly to Linux
CPU IDs here. This allows competition with other jobs and distorts timings.
Job 10041 was cancelled; its block-size timings must not choose a default.

The benchmark now reads the job's reserved abstract CPU IDs, translates them
through Slurm's saved socket/core/PU topology, and pins each MPI rank explicitly
before executing cardiacFoam. Serial CUDA runs use one reserved CPU too.
The benchmark process and private MPS service stay within the allocation.
Each run saves `cpu-binding/rank-N.json`; the harness checks every rank's
assignment before accepting its timing. Metadata preserves the allocation and
topology hash. Unsupported topology/mapping or binding failures stop the run.

Six tests cover disjoint/invalid ranges, nonidentity CPU numbering with SMT,
unsupported topology, allocation translation, and affinity inherited after
exec. A real Slurm smoke run, job 10046, completed at 1, 4 and 16 ranks;
all recorded CPUs matched the allocation and all field/state parity checks
passed. The three block-size libraries also have identical RHS instruction
hashes and identical register/stack declarations: only launch geometry changes.

Earlier 48-client functionality and numerical parity remain valid. Their
timings did not verify affinity and need repetition with this launcher before
being treated as controlled CPU scaling results. Other users' affinity is
outside this benchmark's control; even corrected runs remain shared-node tests.

Primary references: [Slurm CPU management](https://slurm.schedmd.com/cpu_management.html)
distinguishes allocation from binding, and the installed-version
[Slurm 21.08 CPU mapping implementation](https://github.com/SchedMD/slurm/blob/slurm-21-08-5-1/src/slurmd/common/xcpuinfo.c)
defines the socket/core/PU mapping used here.

Compact local evidence is in
`/home/simao/cardiacFoam-runs/electrophysiology-gpu-20261004`:
`tworld-block-mps24-affinity.json`, `tworld-placement-smoke`,
`tworld-block-build-manifest.json`, `tworld-block-rhs-sass.json` and
`tworld-block-resource-summary.json`. Large generated outputs can be removed
after their numerical checks and profiles have been preserved.
