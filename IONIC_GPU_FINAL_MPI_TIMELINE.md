**Final ionic MPI regression and bounded CUDA execution profiles — 10–11 October 2026**

The final shared backend at `e63c29b85540bf5b773b584c1aa5c479de542821` is compared with the validated cached build `dde468a23583a1e447154cd274905f738abdc1bd`. This campaign uses TWorld, 52,500 cells, 55 ms, Godunov/Rush–Larsen, a 25 µs outer step and four substeps, 24 pinned ranks, one private-MPS GPU, float64, fusion off. All other frozen shared libraries are byte-identical between the builds.

The [all-model backend/coupled parity campaign](IONIC_GPU_COMMON_BACKEND.md) validates the shared construction separately. These full-size timings and profiles cannot establish acceleration efficiency for every model, mesh, rank count or integrator. Models without heterogeneity do not have a missing heterogeneity feature.

**Native timing and parity**

Detailed CUDA instrumentation and Nsight are disabled in retained timing runs; ordinary OpenFOAM profiling is enabled equally. Three alternating-order pairs per fixture follow discarded warmups. Each pair has byte-identical fields at all five snapshots and identical final states; all 24 loaded ionic-library paths were verified.

| Fixture | Baseline median (s) | Final median (s) | Final time change | Consistent >5% regression flag |
|---|---:|---:|---:|---|
| uniform | 48.3202 | 48.4039 | +0.17% | False |
| heterogeneous-female | 48.0510 | 49.5690 | +3.16% | False |

uniform paired final/baseline time ratios: 1.1876, 0.8630, 1.0241.

heterogeneous-female paired final/baseline time ratios: 1.0400, 1.0172, 1.2415.

 There is no demonstrated speedup. Heterogeneous final timings are slower in all three pairs, so a small regression cannot be dismissed; the predeclared consistent >5% flag is not met. Sustained median ionic phases are nearly unchanged. Two slow runs have markedly elevated CPU diffusion; another slow final uniform run has similar sustained phases, locating much of its excess before/outside that interval. These observations do not establish an external-contention cause.


**Capture method and failure diagnosis**

Long captures fail during CUDA activity flushing under both installed Nsight versions. The cached baseline also fails at the 55 ms horizon, so this observed failure predates the shared-backend refactor. In the debugger, all 24 ranks fault in the Nsight background thread inside `libToolsInjection64.so`, while their main threads have returned normally and are in exit-time CUPTI activity flushing. This locates the fault; it does not establish the internal cause. Periodic flushing and explicit full-range stops at MPI finalization and before model destruction did not recover the full capture. Every failed capture is excluded.

Recovery uses the supported [CUDA profiler API capture ranges](https://docs.nvidia.com/nsight-systems/UserGuide/index.html). A separate diagnostic solver adds only range markers and barriers; production binaries and ionic libraries remain frozen. Each diagnostic simulation still runs 55 ms and passes all five snapshots/final-state parity. Its one selected 11 ms interval must exit cleanly with all 24 clients, exactly 4,400 kernels and 440 current downloads per rank. Five independently captured intervals cover 0–55 ms for each fixture: 528,000 kernels and 52,800 current downloads in total.

These are separate simulations, not one continuous trace. Their clocks must not be stitched together. The tables below describe each captured interval independently; the 0–11 ms initialization interval is excluded from steady-interval comparisons. Marker barriers and profiling change scheduling. Trace-run wall times are not native performance measurements or isolated profiler-overhead estimates.

**uniform — complete interval captures**

| Physical interval (ms) | GPU observation span (s) | Some GPU activity union (s) | No recorded activity (s) | First-launch admission p95 (ms) |
|---|---:|---:|---:|---:|
| 0–11 | 23.6343 | 5.6319 | 18.0024 | 1.7254 |
| 11–22 | 12.5358 | 5.5297 | 7.0060 | 1.7528 |
| 22–33 | 17.9006 | 5.5618 | 12.3388 | 1.7881 |
| 33–44 | 42.8523 | 5.7672 | 37.0852 | 1.7934 |
| 44–55 | 35.2907 | 5.6971 | 29.5937 | 1.8075 |

At the rank with the largest accumulated current-copy wait in each steady interval:

| Interval (ms) | Rank | Host current APIs (s) | Pre-copy wait (s) | Actual GPU copy (s) | Host return tail (s) | Own kernels within pre-copy wait (s) |
|---|---:|---:|---:|---:|---:|---:|
| 11–22 | 11 | 7.2491 | 5.2861 | 0.001241 | 1.9618 | 1.9923 |
| 22–33 | 9 | 6.7879 | 5.2692 | 0.001351 | 1.5173 | 1.9840 |
| 33–44 | 10 | 6.9099 | 5.1870 | 0.001236 | 1.7217 | 1.9809 |
| 44–55 | 9 | 7.6426 | 5.3170 | 0.001184 | 2.3244 | 2.0093 |

Ranks may differ between rows; their waits are not summed into a single critical path. Pre-copy time without this rank's kernels includes other clients' useful work and is not proven avoidable MPS overhead.

For the same selected rank in each interval, the cumulative host phase counters give:

| Interval (ms) | Control ionic phase (s) | Trace ionic phase (s) | Control CPU diffusion (s) | Trace CPU diffusion (s) |
|---|---:|---:|---:|---:|
| 11–22 | 5.3876 | 7.4432 | 1.7604 | 4.5382 |
| 22–33 | 5.4049 | 6.8869 | 1.8494 | 7.9532 |
| 33–44 | 5.3711 | 8.8345 | 1.8286 | 27.7419 |
| 44–55 | 5.3699 | 9.2105 | 2.0267 | 22.0613 |

The control and trace are single diagnostic runs and can differ in allocation/node conditions as well as instrumentation. Large CPU diffusion/arrival gaps and host-return tails therefore limit conclusions from the traced observation span; they are not attributed to the ionic refactor or to profiler overhead alone.

| Interval (ms) | RHS union (s) | RL update union (s) | Current extraction union (s) | RHS summed durations (s) | RL summed durations (s) |
|---|---:|---:|---:|---:|---:|
| 11–22 | 5.46073 | 1.26501 | 0.01423 | 29.63225 | 18.28737 |
| 22–33 | 5.48463 | 1.28501 | 0.01470 | 29.67409 | 18.33882 |
| 33–44 | 5.67546 | 1.41162 | 0.01527 | 30.25635 | 18.30075 |
| 44–55 | 5.61548 | 1.31442 | 0.01432 | 30.29135 | 18.53256 |

Category unions overlap and are not an additive partition of wall time. Summed durations count concurrently running kernels separately; they are not device wall time or a speedup bound. Neither measure establishes achieved occupancy or arithmetic-versus-memory stalls.

In the initialization capture, every rank uploads its uniform constants once. There is no per-cell constants table. Both constants upload counts are zero in all four subsequent captures. This independently confirms static constants residency across the measured phases.

**heterogeneous-female — complete interval captures**

| Physical interval (ms) | GPU observation span (s) | Some GPU activity union (s) | No recorded activity (s) | First-launch admission p95 (ms) |
|---|---:|---:|---:|---:|
| 0–11 | 23.1793 | 5.7741 | 17.4052 | 1.8465 |
| 11–22 | 14.5188 | 5.5886 | 8.9302 | 1.8178 |
| 22–33 | 21.7803 | 5.7161 | 16.0641 | 1.8211 |
| 33–44 | 24.1798 | 5.6786 | 18.5012 | 1.8226 |
| 44–55 | 18.5908 | 5.6444 | 12.9464 | 1.8221 |

At the rank with the largest accumulated current-copy wait in each steady interval:

| Interval (ms) | Rank | Host current APIs (s) | Pre-copy wait (s) | Actual GPU copy (s) | Host return tail (s) | Own kernels within pre-copy wait (s) |
|---|---:|---:|---:|---:|---:|---:|
| 11–22 | 7 | 6.4776 | 5.3628 | 0.001322 | 1.1135 | 2.0281 |
| 22–33 | 11 | 6.8393 | 5.2739 | 0.001369 | 1.5641 | 1.9626 |
| 33–44 | 9 | 6.6765 | 5.3905 | 0.001298 | 1.2847 | 2.0692 |
| 44–55 | 8 | 6.8829 | 5.3159 | 0.001302 | 1.5657 | 2.0228 |

Ranks may differ between rows; their waits are not summed into a single critical path. Pre-copy time without this rank's kernels includes other clients' useful work and is not proven avoidable MPS overhead.

For the same selected rank in each interval, the cumulative host phase counters give:

| Interval (ms) | Control ionic phase (s) | Trace ionic phase (s) | Control CPU diffusion (s) | Trace CPU diffusion (s) |
|---|---:|---:|---:|---:|
| 11–22 | 5.4836 | 7.5607 | 1.5593 | 6.2145 |
| 22–33 | 5.4471 | 7.7032 | 1.6466 | 11.2786 |
| 33–44 | 5.4411 | 8.6185 | 1.6528 | 12.8576 |
| 44–55 | 5.4341 | 7.9866 | 1.6679 | 7.5883 |

The control and trace are single diagnostic runs and can differ in allocation/node conditions as well as instrumentation. Large CPU diffusion/arrival gaps and host-return tails therefore limit conclusions from the traced observation span; they are not attributed to the ionic refactor or to profiler overhead alone.

| Interval (ms) | RHS union (s) | RL update union (s) | Current extraction union (s) | RHS summed durations (s) | RL summed durations (s) |
|---|---:|---:|---:|---:|---:|
| 11–22 | 5.53194 | 1.31278 | 0.01636 | 29.98499 | 18.59602 |
| 22–33 | 5.63910 | 1.36586 | 0.01689 | 30.12864 | 18.57935 |
| 33–44 | 5.60649 | 1.31526 | 0.01641 | 30.29348 | 18.84826 |
| 44–55 | 5.57477 | 1.31334 | 0.01668 | 30.09915 | 18.72882 |

Category unions overlap and are not an additive partition of wall time. Summed durations count concurrently running kernels separately; they are not device wall time or a speedup bound. Neither measure establishes achieved occupancy or arithmetic-versus-memory stalls.

In the initialization capture, every rank uploads its uniform constants once. Every rank also uploads its heterogeneous per-cell table once. Both constants upload counts are zero in all four subsequent captures. This independently confirms static constants residency across the measured phases.

**Conclusions and next experiment**

The tested shared-backend refactor preserves numerical results. It demonstrates no performance gain; a small heterogeneous regression remains possible. The static constant-residency change is retained and its upload behavior is verified. GPU activity is not saturation, and the profiling failure does not identify an ionic-kernel defect.

RHS evaluation has the largest category union in 8/8 steady captures and the largest summed kernel duration in 8/8. Actual GPU current-copy duration is below 1% of host-current API time at the selected rank in 8/8 steady captures. These comparisons locate observed cost; they do not assign all overlapping waits to arithmetic or predict a recoverable speedup.

Each outer step launches five RHS evaluations, four RL state updates and one current-extraction kernel. The next bounded experiment should target reusable voltage-dependent RHS factors or a multi-substep advance that reduces repeated evaluations and intermediate traffic, retaining precision, integration and parity gates. Admission/scheduling experiments need separate native timing controls; time waiting on other clients is not a recoverable-speedup estimate. Detailed hardware-counter evidence is still needed to classify arithmetic, memory and occupancy limits.

[Manifest and native settings](/home/simao/cardiacFoam-runs/ionic-gpu-full-mpi-timeline-20261010/manifest.json); [bounded capture protocol](/home/simao/cardiacFoam-runs/ionic-gpu-full-mpi-timeline-20261010/WINDOW_PROTOCOL.json); [raw interval analysis](/home/simao/cardiacFoam-runs/ionic-gpu-full-mpi-timeline-20261010/analysis.json); [paired timing figure](/home/simao/cardiacFoam-runs/ionic-gpu-full-mpi-timeline-20261010/paired-times.png). Exact diagnostic source diffs, binaries, helper hashes, trace databases and per-rank plots are retained on the backup filesystem.
