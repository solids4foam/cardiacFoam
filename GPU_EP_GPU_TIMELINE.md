# TWorld GPU timeline: computation, scheduling and current transfers

Date: 2026-10-06. This is a core execution study with fixed numerical settings,
not a new accuracy or integration-method comparison.

## Decision

**Actual current transfer is negligible compared with the CPU's blocking wait.**
Moving everything to the GPU is not required merely to remove this apparent
"download bottleneck": most of that scope waits for required device work.
There are still hybrid execution and kernel optimization avenues to test.

GPU diffusion remains a worthwhile separate architectural experiment because
CPU voltage solves and MPI work leave gaps between ionic batches. This study
does not establish that a full-GPU solver is necessary, or predict its speedup.
Moving diffusion adds GPU work; it does not eliminate the ionic calculations.

## Fixed workload and trace validation

- TWorld, 93 states, 52,500 cells, 55 ms physical duration.
- Godunov/Rush–Larsen, outer dt 25 µs, four ionic steps of 6.25 µs.
- 24 MPI ranks, one RTX 4000 Ada, private MPS, float64.
- Separate and fused kernels use the same diagnostic library from the
  [fusion experiment](TWORLD_GPU_RUSH_LARSEN_FUSION.md).
- Nsight Systems 2025.5.2, legacy software CUDA tracing, CPU sampling and
  context-switch sampling disabled. All 24 MPI clients are captured.
- Every traced run has a matching untraced control. Full saved fields and all
  93 final states passed strict output parity.

| Capture | Recorded kernels | Expected kernels | Current downloads | MPI clients |
|---|---:|---:|---:|---:|
| Separate | 528,000 | 528,000 | 52,800 | 24 |
| Fused | 264,000 | 264,000 | 52,800 | 24 |

There are 2,200 outer steps perrank. Capture counts prove 10 → 5 kernel launches per
outer step andone current download perstep perrank. GPU/host API correlation IDs
are matched with process identity. Current-buffer sizes are identified from
the D2H transfer repeated every step and independently sum to all 52,500 cells.
The normal exporter had pruned processor meshes; no simulation rerun was needed
when analysis was corrected to use the captured buffer-size evidence.

## What happens inside a blocking current download?

The CPU submits ionic GPU work, then calls synchronous `cudaMemcpy` to receive
current. The returned current is needed by the CPU voltage/diffusion solve.
We correlate that API interval with its GPU copy event and preceding kernels.

The following totals use **11–55 ms physical time**, excluding the initial
11 ms. The rank with the largest current-call time is selected separately for
each capture (separate rank 23, fused rank 14).

| Component | Separate seconds | Fused seconds |
|---|---:|---:|
| Entire blocking current API | 21.836833 | 20.902692 |
| Before the GPU copy starts | 20.968282 | 20.880713 |
| **Actual current copy on GPU** | **0.005395** | **0.004974** |
| After GPU copy ends, until host API returns | 0.863156 | 0.017005 |

The last three rows partition the API interval. Actual current copying is
approximately **0.025%** of the measured wait. Across 1,760 current downloads on
the selected fused rank, actual copy time averages approximately 2.83 µs.
Host return tails differ under profiling and should not be interpreted as a
reliable native-runtime bottleneck.

The pre-copy wait can be inspected further:

| Observed overlap within pre-copy wait | Separate seconds | Fused seconds |
|---|---:|---:|
| This rank's own kernel intervals active | 8.366640 | 5.506432 |
| No kernel from this rank recorded active | 12.601642 | 15.374281 |
| Some GPU activity, from any client | 20.968146 | 20.877804 |

The first two rows partition pre-copy time; the third overlaps them and must
not be added. During nearly all pre-copy time, the GPU is doing work. Much of
an individual rank's wait occurs while its own kernels are not active and
other clients have device work in progress.

**This is not 15 seconds of proven avoidable MPS overhead.** The other ranks
have cells that also need integration. Reducing the number of GPU clients
would change scheduling and batch shape, but does not remove that required
work. Kernel intervals also describe grid execution spans, not per-SM issue
cycles or achieved occupancy.

## Whole-device activity and gaps

Kernel/memory intervals from all clients are merged before computing activity.
Overlapping kernels count once for device elapsed time.

| Traced post-startup device window | Separate | Fused |
|---|---:|---:|
| Wall interval | 34.259s | 33.177s |
| Some GPU activity | 21.817s | 21.394s |
| No recorded GPU activity | 12.442s | 11.782s |
| Some-activity fraction | 63.68% | 64.49% |
| Memory-operation interval union | 0.244s | 0.244s |

"Some GPU activity" does not mean the GPU is saturated. The idle intervals
include CPU voltage/diffusion work, MPI synchronization, output and profiler
effects. We have not isolated every idle interval's cause.

In the separate capture, summed kernel durations are 190.351 seconds while the
union of kernel activity is 21.775 seconds. Multiple clients' kernels overlap;
adding their durations would falsely inflate GPU wall time. Summed durations
also must not be used as proof that fusion removed 30% of native computation.

Figures:
[separate all-client timeline](/home/simao/cardiacFoam-runs/electrophysiology-gpu-timeline-20261006/trace24/off-trace/timeline-window.png),
[fused all-client timeline](/home/simao/cardiacFoam-runs/electrophysiology-gpu-timeline-20261006/trace24/on-trace/timeline-window.png),
and [scope summary](/home/simao/cardiacFoam-runs/electrophysiology-gpu-timeline-20261006/TIMELINE_SUMMARY.png).
PDF versions sit beside the PNGs. Gray in the timelines is the CPU's current
API wait, blue/orange/purple are kernel execution intervals, and green is the
actual current transfer (so short it is barely visible at this scale).

## Queue latency and its limits

Nsight launch-to-execution latency is computed from API completion to kernel
start, with zero latency when execution has already started before API return.
Queue latency for later kernels includes previous work in the same stream;
it cannot all be attributed to MPS.

| First kernel of each outer step | Separate | Fused |
|---|---:|---:|
| Mean latency | 0.789ms | 0.934ms |
| Median latency | 0.824ms | 1.025ms |
| 95th percentile | 1.702ms | 2.087ms |

The preceding outer step's own GPU work has completed at the previous blocking
copy, so the first kernel avoids that specific same-stream backlog. Its delay
still includes driver dispatch, shared-device scheduling and profiling effects.
Fusion does not eliminate the initial admission delay in this capture.

Primary references:
[NVIDIA's overhead/latency explanation](https://developer.nvidia.com/blog/understanding-the-visualization-of-overhead-and-latency-in-nvidia-nsight-systems/),
[Nsight analysis guide](https://docs.nvidia.com/nsight-systems/AnalysisGuide/index.html),
and [CUPTI correlation IDs](https://docs.nvidia.com/cupti/main/main.html).

## Tracing overhead: do not use capture walltimes as speedups

| Whole-run measurement | Separate | Fused |
|---|---:|---:|
| Untraced control | 42.046s | 41.500s |
| Nsight CLI walltime | 58.025s | 54.384s |
| Target solver ClockTime, rounded | 39s | 38s |
| Traced target solver ClockTime, rounded | 46s | 44s |

CLI timing includes trace setup/report generation. The target solver also runs
more slowly with collection enabled. In the post-startup profiles, maximum-rank
CPU diffusion time is 6.46/6.99 seconds for untraced separate/fused controls,
versus 11.28/11.40 seconds under tracing. Instrumentation/shared-node scheduling
therefore affects the observed gaps. **The traced 35–36% idle fraction must not
be converted into a predicted full-GPU speedup.**

Use the unprofiled three-pair experiment for performance claims: median
41.622 → 41.277 seconds, 0.83% reduction, with one pair regression. This timeline supports
qualitative attribution and transfer-duration evidence, not a replacement
native-runtime benchmark.

## What can improve while retaining CPU diffusion?

The next controlled candidates are:

1. **Fuse multiple ionic substeps within one cell kernel.** At Godunov's fixed
   prescribed voltage, cell ODEs are independent between diffusion solves.
   A kernel can potentially process all four substeps plus final current while
   preserving their numerical order. This could reduce kernel boundaries and
   intermediate traffic. It needs state/current parity and untraced benchmarks;
   it is not implemented by this timeline study.
2. **Separate CPU MPI count from GPU submission granularity.** Test fewer GPU
   clients/larger ionic batches at the same total cells and CPU rank count.
   Aggregation changes scheduling and resource use, not the quantity of required
   ionic work. It needs a controlled prototype before predicting a gain.
3. **Overlap independent CPU preparation with device work.** An asynchronous
   begin/finish ionic interface could allow work such as eligible voltage-matrix
   or gradient preparation before collecting current. Determine dependencies
   first. Simply replacing the tiny copy with an asynchronous copy would not
   eliminate the large device-work wait.

Retain 25 µs/four-substep numerical settings for these implementation comparisons.
Do not change timestep to make a core optimization appear faster.

GPU diffusion can address CPU voltage solves and communication/gaps, but it
adds its own kernels/solver work. The untraced post-startup profiles currently
show about 21 seconds of critical ionic time and 6.5–7 seconds of maximum-rank
CPU diffusion time. These maxima can belong to different ranks and are not
additive. Ionic execution remains a substantial cost even in a full-GPU solver.
A matched GPU diffusion implementation benchmark is needed to quantify its value.

## Artifacts, reproducibility and state

Root: `/home/simao/cardiacFoam-runs/electrophysiology-gpu-timeline-20261006`.

- `trace24/timeline-results.json`: parity, control/capture timings and both analyses.
- `trace24/{off,on}-trace/trace.nsys-rep`: native Nsight GUI reports.
- `trace24/{off,on}-trace/trace.sqlite`: all-client CUDA events and API correlations.
- `timeline-analysis.json` in each traced case: complete metrics and all 24 rank wait summaries.
- `rank-current-waits.csv`: per-rank decomposition.
- `summary.json`, PNG/PDF timelines and scope-summary plot.
- Frozen sources, input/library hashes, recorded CPU affinity and MPS evidence.

Runner: `setup/benchmark_gpu_timeline.py` through
`run_single_gpu_mpi_mps.sh --gpu-timeline`. Analyzer:
`setup/analyze_gpu_timeline.py`; scope plot:
`setup/plot_gpu_timeline_summary.py`. All are under the parity tutorial.
The analyzer validates client/kernel/current copy counts and causal timing before
reporting a decomposition. GPU-interval accounting was checked with overlapping,
adjacent and nonoverlapping intervals.

Job 10356 completed the separate control/capture; only analysis initially failed
on pruned mesh files. Job 10357 reused validated exports and completed the fused
control/capture and both analyses. All four cases completed, both trace/control
parity checks passed, andno experiment jobs remain. No new production CUDA kernel or
numerical-equation changes were needed for this trace. Normal install and
accuracy-reference data remain unchanged. No full-GPU implementation is claimed.
