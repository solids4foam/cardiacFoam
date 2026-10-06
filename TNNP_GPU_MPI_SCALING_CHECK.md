# TNNP CPU and one-GPU rank-scaling repeat

Date: 2026-10-06. Job10364. Core performance study, separate from accuracy.

## Question

Does the17-stateTNNP model show the same24/48-rank plateau/tail behavior as
four-stateBueno–Orovio, andhowmuch time isionicwork versusCPUdiffusion?
A plateau foroneconfiguration isnot proof thatnoimplementation gains remain.
EarlierTNNP calibration alreadymeasured1/24/48ranks; reuseitsconclusions and
repeatonlythisone-mesh workload withnewphase/locality diagnostics.

## Protocol

- Same52,500-cell slab andnumerical settings as the Bueno repeat.
- Godunov coupling, Euler ODE,outerdt2µs,fivesubsteps0.4µs; implicitbackward
  diffusion fromtheexisting calibrationfixture. ThisisnotSBDF2-current coupling.
- 400updates(0.8ms); final200updates timed. Noactivation/CV accuracy claim.
- CPU andfusedGPU TNNP at1/24/48MPI ranks; oneGPU/privateMPS.
- One48-coreSlurm allocation,recordedrankaffinity,one discardedpair andthree
  retainedpairs withrotatingbackendorder.24executions planned.
- Existingisolatedlibrary56d7814ee8867a1f3ef759afb45e5c4680cb2959a8e1dc942d9b5253770355cb.
- NoCUDA/numericalcode changes. Frozenbenchmark snapshot4c8c95d7.
- CPU/GPU andMPI state/fieldparity; fullrankbinding verification; verifyGPU
  clientIDs againstMPS monitor afterthejob.

## Metrics

Elapsedsecond-half median/range; maximumandtypicalionic time; diffusiontime;
ionic/diffusion costs onthe sameelapsed-critical rank; perrank tails andNUMA
placement; masterlog linear-solve/iteration counts. Do notaddindependentphase
maxima orcompareunmatchedmodeltimings asaccuracy-equivalent speedups.

## Resume

Root `/home/simao/cardiacFoam-runs/electrophysiology-tnnp-ranks-20261006`.
Readjob.log,pipeline/progress.json andpipeline/results.json. Allcaseoutputs
arepruned onlyafterparityandphase evidence isexported. Update thisreport with
all3retainedpairs beforeconcluding. Existingmodelranktesting code isreused.
No96-rank orlargermesh cases scheduled bythisrepeat.
