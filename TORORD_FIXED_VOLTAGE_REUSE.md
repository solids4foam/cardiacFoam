**ToRORd-dynCl fixed-voltage coefficient reuse — 16 October 2026**

ToRORd's prescribed-voltage CUDA Rush–Larsen path now reuses 29 voltage/static-constant coefficients from existing support slots. The first RHS of every outer update remains full; only later substeps and the endpoint reuse those coefficients. Solved voltage, a voltage predictor and Euler retain full evaluation. All 45 rates and 53 support outputs remain populated. Concentrations, CaMK, release, IKr Markov rates, intrinsic stimulus and current remain fresh. No new buffers, fusion, tissue/sex logic or integration settings are introduced; existing public interfaces remain unchanged. Default host evaluation and null-support calls remain full.

Source/dependency review proves that each reused expression depends only on voltage and static parameters, maps to its original support slot and preserves its original full formula. All other evaluator tokens are unchanged. The patch touches three production files and adds a focused direct test.

**Correctness and safety checks**

Sixteen direct cases compare every rate, support value, advanced state and endpoint current over 12 outer updates with four substeps, using 1/257 cells, resting/varied states, uniform/native/blended constants, active stimulus and branch boundaries at −40, 0 and 31.4978 mV. Voltage/constants/states change between selected outer updates; initial poisoned support checks the mandatory full refresh. Independent scalar rates/current, default host batch and null-support references pass. The two diagnostic substep durations are test inputs; production timesteps are unchanged.

Maximum direct differences: states 1.42e−14, rates 1.07e−14, support/current 2.27e−13, inside the existing 1e−12 absolute plus 1e−12 relative tolerance. Memcheck/initcheck report zero errors. Production lifecycle passes 324 cases, including Euler/solved-voltage/predictor bypass and empty-cell handling; heterogeneous constants passes 48 cases, including reconfiguration. All tested source hashes match this patch. These tests establish numerical parity in the covered cases, not long-horizon physiological accuracy.

**Native coupled results**

Ordinary shared-node Slurm job 11144 runs 52,500 cells, 24 MPI ranks/MPS clients, float64 Godunov/Rush–Larsen, 55 ms model duration, a 25 µs outer step and four 6.25 µs substeps. Three alternating-order pairs per fixture retain every timing; four 10 ms warmups are discarded. Nsight and detailed CUDA timing are disabled. Frozen source/library hashes and actual loaded libraries in every rank are verified. The node was observed idle before this ordinary allocation; exclusivity was not requested. Results apply to this local machine and protocol, rather than establishing HPC scaling.

| Fixture | Baseline median (s) | Candidate median (s) | Runtime reduction | Individual paired reductions |
|---|---:|---:|---:|---|
| uniform | 30.636670 | 26.783556 | 12.58% | 13.07%, 11.46%, 12.58% |
| heterogeneous | 31.505281 | 27.798697 | 11.76% | 11.93%, 11.35%, 12.42% |

Independent field/state audit passes all 30 snapshot pairs and six complete final-state pairs under unchanged strict coupled tolerances. Outputs are not bit-identical. Largest absolute differences: Vm `4.51028e-16`, ionicCurrent `7.16227e-12`, activationTime `6.93889e-18`, states `3.2821e-14`.

Host phase times below are medians across runs of each run's median across 24 ranks, accumulated over the final 44 ms. They include waiting and are not kernel durations or additive wall-time components.

| Fixture | Ionic advance baseline → candidate (s) | Diffusion baseline → candidate (s) |
|---|---:|---:|
| uniform | 15.324392 → 12.319181 | 5.216811 → 5.281831 |
| heterogeneous | 16.291326 → 13.258353 | 5.047398 → 5.187831 |

**Controlled ionic-service evidence**

The earlier same-executable, one-client benchmark includes voltage conversion/upload, every RHS/RL/current kernel and current download. Initialization/reset/export are excluded. It uses 52,500 cells and 200 outer updates at the same timestep/substep settings, with healthy resting prescribed voltage and zero intrinsic stimulus. All nine alternating-order pairs are faster; all 36 complete state/rate/support/current array comparisons pass unchanged tolerances. Median service-time reductions: uniform 19.91%, native 18.38%, blended 18.42%. This omits PDE, MPI and wrapper dictionary/I/O bookkeeping and supports only an ionic-service claim.

**Earlier results and acceptance decision**

Earlier native timings remain archived: uniform medians 53.16 s baseline versus 114.31 s candidate; heterogeneous 69.38 s versus 93.37 s, with extreme variation in both arms. Their strict numerical parity passed, but they did not establish whole-solver acceleration. A later shared-node retry (10907) timed out inside the original-code warmup and produced no comparison pair. Its solver log stops at 1.4 ms; the last reported wall time is 32 s, despite the eventual one-hour allocation timeout. Node-at-start records high load and low free memory, but the stall's cause is unconfirmed. None of these results is discarded or reclassified as a speedup.

The original automatic gate required bit identity in addition to faster paired native timings and failed; it remains failed. Manual acceptance uses the user's numerical-parity scope, independent equation/reference checks, sanitizer/lifecycle coverage, consistent ionic-service improvements and the completed new native comparison. No numerical tolerance was loosened. The new run supports local acceleration; performance on a real HPC system remains follow-up work. It does not prove that source changes caused all differences between the earlier and current timing conditions.

Compiler resource usage: full kernel 255 registers/752-byte stack; reused kernel 255 registers/656-byte stack. No achieved-occupancy or hardware-stall claim follows from those static figures.

**Provenance**

Baseline source `0f6dea0eef61a391f48cf85c4a2dcb32aefa8ba5`; tested candidate patch SHA256 `4424c521ad3c11519ab8b388a23f20d27b17ab36c13fea655321c0b45eb8ced2`. Baseline ionic library `f5e79090a16817700c38da7d8d61127b743861a94aa749824a9deac1e76f3d4d`; candidate `77e8e2e7feabc8c1c7f7634ac2bbcdd069f382a4d3167262a056b4c1dc1afa76`. Build 10874; direct/sanitizer/lifecycle/heterogeneous validation 10875; ionic-service benchmark 10882; new coupled benchmark 11144. The separate intrinsic-stimulus ordering correction is already committed as `0f6dea0e` and is present in both performance arms.

New controls, manifests, run logs and independent numerical/iteration audits: `/home/simao/cardiacFoam-runs/torord-voltage-reuse-shared-20261016`; durable source/library references and compressed exports: `/mnt/backup/simao/cardiacFoam-runs/torord-voltage-reuse-shared-20261016`. Earlier results and service/source audits: `/home/simao/cardiacFoam-runs/torord-voltage-reuse-v2-20261011` and its matching backup archive. The tested source is frozen; unrelated work in progress is excluded from this change.

The independent verifier initially rejected raw library-directory aliases. Its revised path check resolves metadata and loaded paths against the exact expected frozen target, while retaining all hash, rank/PID and numerical checks. The original verifier, revised verifier and `audit-helper-revision.json` are archived; no production code, result data or tolerance changed for this correction.
