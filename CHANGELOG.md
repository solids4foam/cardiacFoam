# Changelog

This changelog lists the user-facing changes in each cardiacFoam release. For
commit-level details, see the
[GitHub Releases](https://github.com/solids4foam/cardiacFoam/releases) page.

Each pull request into `development` adds its entry under `[Unreleased]`, in
one of the groups `Added`, `Changed`, `Fixed` or `Removed`. Mark a change that
breaks existing cases with **Breaking**.

## [Unreleased]

### Added

- `activeTensionModel RDQ20MF`: the mean-field active-tension model of
  Regazzoni et al. (2020), 20 states, driven by calcium, stretch and stretch
  rate. It returns its troponin binding rate with `troponinFeedback yes`.
- Ionic model `TTP06`: the human ventricular model of ten Tusscher and
  Panfilov (2006), with endocardial, mid-myocardial and epicardial cells.
  It reads the troponin binding rate of a tension model with
  `troponinFeedback yes`.
- Batched `TTP06compactBatched` and `RDQ20MFBatched`, on the host and on a
  CUDA device, alone or mounted together, with and without troponin feedback.
  They evaluate the equations of the scalar models.
- Tutorial `idealizedHeart/squareHeart/eikonal`: a four-chamber heart as a 2D
  slice of hex cells, atria and ventricles insulated from each other and joined
  by a conduction network with an AV delay, solved in two eikonal passes.
- Tutorial `idealizedHeart/squareHeart/monodomain`: the same heart with
  monodomain tissue, Courtemanche atria and TNNP ventricles. The atrial wave
  starts the network, which activates the ventricles through its junctions.
- `c0` of `myocardiumModel eikonal` can be a dictionary of blocks, one value per
  `cellZone` or field range, so that each cell type has its own front
  coefficient. A single value works as before.
- Configuration checks of every ionic model as a scalar single cell against
  its batched model (RL1, 100 substeps), Vm within 0.15 mV over 30 ms. A line
  of `comparisons` takes an optional fifth field, the file's name in the
  second check (#195).
- Configuration checks for a Purkinje network whose `ionic` block selects a batched
  model, with the tissue's, on the host and on the GPU (serial and two ranks),
  compared within rtol 1e-8.
- Configuration checks of a restart against the uninterrupted run (`Vm` at the
  same time), and of the active tension of single cells on the GPU against the
  host.
- Troponin feedback on the device: a mounted ionic and tension cell system
  with `troponinFeedback yes` runs on the GPU (TNNP, Gaur, T-World), the ionic
  kernels reading the binding-rate row of the tension model.
- `sealedWallLeastSquares pointNeighbours [maxCondition]`: tet cells, and cells
  whose face-neighbour fit has a condition number above `maxCondition` (default
  100), use the point-neighbour fit, with the sealed condition `m.g = 0` (`m`
  the unit conormal `M n/|M n|`) of each sealed wall face as a row of the fit.
  On the eikonal spherical shell it removes the Newton stalls on tets and lowers
  the error; on meshes without tets the result is unchanged. Owners of a field
  publish the conormals with `sealedWallPolicy::publishConormals`; the eikonal
  myocardium does (#126).
- `electroSolidMapping` in `electroMechanicalProperties` selects how the active
  tension and the fibre stretch pass between the electro and solid meshes. The
  default, `directMap`, passes them by cell index, as before; existing cases
  need no change. `cellVolumeWeight` averages over the common volume of the
  cells, so that the two regions can have different meshes, e.g. a fine electro
  mesh and a coarser solid mesh, and different decompositions (#97).
- Troponin feedback for `TNNP` and `Gaur`, scalar and batched, and from
  `LandNiederer` and `LandNiedererBatched`: with `troponinFeedback yes` the
  tension model's troponin binding rate replaces the ionic model's own
  troponin binding. An ionic model lists the signals its equations read;
  the cell system passes them to it (T-World uses the same connection).
  Feedback stays on the host. TNNP's troponin share is the new constant
  `Tn_c_max` (0.07 mM); Gaur takes the bound calcium from both regions in
  proportion to their calcium.
- Coupled cell integration (`cellOdeModels`): an ionic and an active-tension
  model advance as one system per cell, in the same stages, in the
  myocardium reaction step (monodomain, bidomain), the single-cell solver
  and tissue pre-pacing. `troponinFeedback yes` in
  `activeTensionProperties` returns the troponin binding rate of
  `LandNiedererTWorld` to `TWorld` within each stage (#134).
- Electromechanics with batched ionic and active-tension models runs on a
  CUDA device (`batchedBackend cuda`, or `auto` with a device) with troponin
  feedback off: the monodomain and bidomain reaction step, `eikonalIonic`
  (each cell stimulated in its pulse window at its own trial time) and the
  single-cell solver. The cell system keeps its stages; each
  model runs its own kernels and keeps its states on the device, and the
  ionic model reaches the states it reaches alone on the device. Troponin
  feedback stays on the host; `batchedBackend cuda` stops there.
- `myocardiumModel eikonalIonic`: the eikonal myocardium with one ionic
  cell per cell, from `ionicProperties` as for monodomain (`ionicModels`
  blocks, `ionicHeterogeneity`, pre-pacing, restart). In electromechanics
  with `activeTensionSignal electro` the cells and the active tension
  advance as one cell system; each cell integrates its own voltage and
  fires the first `singleCellStimulus` pulse at its activation time. The
  `electromechanicsProtocols/eikonalIonicSlab` tutorial runs it with two cell
  types.
- Tutorial `electrophysiologyProtocols/batchedBackends`: one slab run with the
  scalar ionic model, the batched model on the CPU and the batched model on a
  CUDA device, with a comparison of results and times.
- Configuration checks for the batched models: two ionic models with
  heterogeneity and overrides (scalar, host and CUDA, `RL1` and `RL2`), a
  region map on a single-cell-type model, and electromechanics with batched
  ionic and active tension models. The `singleCell` regression also runs the
  batched TWorld and tension models (`Allrun --batched`).
- `solver RL2` in the `ODESolver` block of a batched ionic model:
  second-order Rush–Larsen, for an ionic model integrated on its own. A half
  step gives the midpoint state; the full step uses the
  rates, gate steady states and time constants evaluated there, with the
  exact exponential update for the gates each model marks as Rush–Larsen and
  the explicit midpoint rule for the other states. Two model evaluations per
  step, on the host and on a CUDA device.
- Batched `RL1` and `RL2` advance the fast non-gate states with an
  exponential update from analytic self-derivatives: calcium and buffers of
  Grandi, TWorld and Fabbri, and the IKr Markov chain of TWorld and
  ToR-ORd. These models failed with any step above about
  12–35 µs; `RL2` now runs them at 0.1 ms per step (TWorld at 0.05 ms).
  Host and CUDA device.
- Grandi, batched `RL1` and `RL2`: SR calcium and calsequestrin are advanced
  together, as in TWorld. With separate exponential updates the calcium
  transient was too high (single cell, peak Ca_i against the scalar model:
  `RL1` +21% at 10 µs and +84% at 50 µs, `RL2` +6.5% and +49%); now `RL1`
  −0.2% and −1.4%, `RL2` −0.1% and −0.7%. ToR-ORd was measured and needs no
  change (`RL2` within 0.4% up to 50 µs).
- TWorld, batched `RL1` and `RL2`: SR calcium and calsequestrin are advanced
  together by a linearly implicit step with their analytic 2x2 Jacobian.
  Updated separately, the exchange between the two did not balance and the
  calcium transient was too high at any step above about 1 µs (single cell,
  `RL2`: peak Ca_i +15% at 10 µs and +225% at 50 µs against the scalar
  model). With the pair step `RL2` is within 0.1% at 10 µs, 1.2% at 50 µs
  and 3.2% at 0.1 ms; `RL1` within 0.8% at 10 µs and 4.5% at 50 µs.
- Newton solver for the advection-diffusion eikonal: `eikonalNonlinearSolver
  newton` in `myocardiumProperties` solves the same discrete equation by PETSc
  SNES (Jacobian-free Newton-Krylov) in place of the relaxed outer
  iteration. It needs cardiacFoam built with PETSc. The `sphericalShell`
  eikonal tutorial selects it with `-nonlinearSolver newton` (#118).
- `eikonalToionicWave` writes the `Vm` and `Cai` wave of a steady eikonal
  run, and with `-activeTension` the isometric `Ta`, as OpenFOAM time
  directories in `<case>/wave`, from `activationTime` and the
  `personalizedTemplates` of `ecgProperties` (#124).
- `personalizedTemplates` (`eikonalECG`) and `activeTensionTemplates` accept
  an `ionicModels` block, one ionic model per cellZone or field range, so
  atria and ventricles can use different action-potential templates (#116).
- Electroporation current of DeBruin and Krassowska for any ionic model, in
  the monodomain and the bidomain, as an optional `electroporation`
  sub-dictionary of `myocardiumProperties` (#115).
- Boundary non-orthogonal correction for prescribed (fixed-value) walls, a
  consistent corrected Gauss gradient scheme, and options of the eikonal
  cube tutorial that use them (#111).
- Before each release, CI builds cardiacFoam and runs the tutorial
  regressions and smoke test on OpenFOAM v2406 and v2506 too, in the
  lightweight build mode (`preReleaseVersions` workflow, #107).
- `redistributeRestartState` moves the ionic states of a myocardium
  `cellZone` (`cellZone` in `myocardiumProperties`), so a heart inside a torso
  can be decomposed from and reconstructed to a restart state; a state file
  that matches no layout is skipped with a warning (#120).
- Tutorial `idealizedHeart/idealizedTorso/torsoDefibrillation`: a biphasic shock
  from an anterior to a grounded posterior pad during re-entry, restarting
  the bath bidomain from a stored re-entry state in
  `idealizedHeart/mesh/heartTorsoReentry` (#120).

### Changed

- The heart of the `idealizedHeart` tutorials has anatomical wall thickness
  (LV wall and septum 9 mm, RV wall 4 mm), 180 222 cells, and new fibres and
  Purkinje trees; probes, stimulus, pads and regression references follow it.
  Results of these tutorials change (#216).
- `tutorials/Alltest` ends pre-pacing after two beats and leaves out
  `idealizedHeart/idealizedTorso/leadField`, which `Alltest-full` runs.
- With `timeCouplingScheme sbdf2`, the ionic current at the new voltage of a
  batched model on the device is evaluated on the device, no longer on the
  host with all states brought back every time step. Fields are unchanged;
  restart states change at round-off.
- `monodomainFDAManufacturedBatched` on a CUDA device advances through the
  device path of the other batched models (their rates and update kernels,
  substeps, voltage extrapolant and current) in place of a solver of its own,
  so that its manufactured solutions check that path. Its device steps now
  follow the `ODESolver` method (with `RL2` they were Euler steps); host
  results are unchanged.
- **Breaking:** the restart file of the active-tension model
  (`<Model>State`) is in the electro region, whose cells it describes, not in
  the solid region. A restart of an older run stops and names the file to
  move, in each processor directory of a parallel run.
- Batched ionic models on the device no longer copy what nothing reads: the
  hot-path support array with every state read-back, the voltage row under
  `sbdf2` (the extrapolant overwrites it), and the ionic current of an
  `eikonalIonic` step. Results are unchanged.
- `electroModel` uses the `dynamicFvMesh` of its region if one is already
  registered, as solids4foam's `solidModel` does, instead of always reading a
  second mesh.
- The eikonal tutorials `sphericalShell`, `coupled1D3DSphere`, the Niederer
  benchmark, `electroHeart/eikonal` and `electroMechHeart/eikonal` use
  `sealedWallLeastSquares pointNeighbours` for `grad(activationTime)`. Results
  on hex meshes are unchanged; on tets they change: the `coupled1D3DSphere`
  references are regenerated (its errors are larger at these coarse meshes), and
  so is the `electroHeart/eikonal` reference (its ECG probes move by up to 24%
  on the tet heart). `-wallGradient sealedFaceFit` (`sphericalShell`) and
  `-gradient sealedFaceFit` (`coupled1D3DSphere`) keep the previous scheme
  (#126).
- `ionicProperties` is read when a myocardium domain first asks for its cell
  model, not by model name: `eikonal` never reads it (#160). Each myocardium
  domain is constructed from `electroDictionaries`, and its optional members
  have a default in `myocardiumDomainInterface` (#158).
- Documentation: the ARCHITECTURE.md files describe only the architecture
  (components, interfaces, data flow, library dependencies), checked
  against the code; keys, equations and usage moved to the module READMEs.
  Interface comments are one or two lines, with the detail in the READMEs.
- **Breaking** `Gaur` and `GaurBatched` publish as `Cai` the volume average
  of their two calcium regions (`cai_avg`, 0.4·`cai` + 0.6·`cai2`) instead
  of the t-tubular `cai`, on the host and on the device: a tension model
  binds the calcium of the whole cell. Every Gaur case with a tension model
  changes.
- **Breaking:** the activation time of the monodomain and bidomain is the
  time `Vm` crosses `activationThreshold`, now -40 mV (-0.04 V) by default
  instead of 0 mV, so activation times are earlier. The Niederer et al.
  (2011) benchmark tutorials set `activationThreshold 0`, the benchmark's
  definition, as do the tutorials whose regression references check
  activation times.
- The single cells of pre-pacing run on the host, with or without a tension
  model, whatever `batchedBackend` selects for the tissue: one cell does not
  fill a CUDA device.
- **Breaking:** a batched ionic model mounted with an active-tension model
  (electromechanics, single cell, `eikonalIonic`) is integrated exactly as
  on its own: its own update (Rush–Larsen gates, fast states and coupled
  pairs, `RL2`), time arithmetic, SBDF2 voltage and end current. Without
  troponin feedback its states are those of the ionic model alone, bit for
  bit; before they differed by 1e-12 to 1e-3 relative, and T-World and
  Grandi failed at `RL1` with one 10 µs substep. Results of mounted
  fixed-step cases change.
- `solver RL2` for a batched ionic model mounted with a tension model,
  except with troponin feedback.
- A batched ionic model mounted with an active-tension model runs its
  substeps with the hot path of its own class, as on its own, and publishes
  its voltage and calcium without copying its state. The reaction step with
  tension costs 1.07-1.11 times the ionic model alone with `NashPanfilov`
  (was 1.16-1.21) and 1.13-1.21 times with `LandNiedererTWorld` (was
  1.22-1.31): TNNP and T-World, 4000 cells, `RL1` with 10 substeps, one
  thread. Results are unchanged, bit for bit.
- **Breaking:** the substeps of a shared fixed-step cell system are the
  ionic model's (1 when omitted); an active-tension `substeps` that differs
  is refused.
- `myocardiumModel eikonalIonic`: a cell's step is no longer split where its
  pulse starts and ends; the pulse is evaluated at the trial times, so that
  a fixed method resolves it to the substep. `Ta` of `eikonalIonicSlab`
  changes by less than 1 Pa (adaptive) and 3 Pa (batched `RL1`, 10
  substeps).
- **Breaking:** every model reads its integration settings from one
  `ODESolver` block: an OpenFOAM adaptive solver with `absTol`, `relTol`,
  `maxSteps`, or for batched models `euler`, `RL1` or `RL2` with
  `substeps`. `RL1` is the first-order Rush–Larsen update that was
  `batchedIntegrator rushLarsen`; `RL2` is the second-order one. Pre-pacing
  overrides take an `ODESolver` block too (#134).
- **Breaking:** each model family selects its own method in `ODESolver`:
  the scalar models an OpenFOAM ODE solver, the batched ionic models
  `euler`, `RL1` or `RL2`, the batched active-tension models `euler`, each
  with `substeps` (default 1). The batched models no longer integrate with
  an adaptive solver: a batched model, or an `ionicModels` block of batched
  models, that keeps `RKF45` stops at its own selection. As elsewhere in
  OpenFOAM, a key that the selected method does not read is ignored:
  `batchedIntegrator`, `batchedSubsteps` (the run takes 1 substep; use
  `substeps`), `batchedUseCUDA` (use `batchedBackend`), flat `solver`,
  `absTol`, `relTol`, `maxSteps`, `substeps`, and adaptive controls with a
  fixed method no longer stop the run. An ionic and a tension model
  integrated together share one solve: with adaptive solvers a control that
  both set must have the same value, and with fixed methods the tension
  model may repeat the ionic model's `substeps` only with the same value.
- **Breaking:** `eikonalToionicWave -activeTension` is a switch: `Ta` comes
  from the `activeTensionModel` of `constant/activeTensionProperties`, with
  its constants and its own `ODESolver`, in place of a model named on the
  command line and integrated with `RKF45`.
- **Breaking:** electro-driven active tension integrates with the ionic
  model, so both must be scalar or both batched and support the coupled
  cell; another pairing stops at setup (#134).
- Pre-pacing converges when every state changes by at most
  `absoluteTolerance + tolerance*max(|a|, |b|)` between beats
  (`absoluteTolerance` defaults to 1e-10; `tolerance` to 1e-3 with active
  tension, 1e-4 without), and a restart no longer pre-paces (#134).
- `sequentialElectroMechanical` stops at start-up when the electro and solid
  meshes have the same number of cells but not the same cell centres, e.g.
  after `renumberMesh` on one region. Such a case ran before, with the active
  tension in the wrong cells.
- **Breaking:** the Laplacian scheme `boundedCorrectionGauss` is renamed
  `limitedCorrectionGauss`, and the `idealizedTorso` option
  `-laplacian bounded` is `-laplacian limited`, so the scheme is not taken for
  one of OpenFOAM's `bounded` convection schemes, which limit nothing (#123).
- Pre-pacing paces one single cell per `ionicModels` block and main tissue,
  so `prePacingProperties` works with several ionic models in one myocardium
  (#134).
- **Breaking:** an active-tension model driven by `Cai` starts from its own
  initial states, or from the pre-paced or restart states, and is no longer
  relaxed at the ionic model's initial `Cai`. `springSupportedSlab` and
  `electroMechHeart/monodomain` pre-pace at 1 Hz, which lowers their initial
  `Ta` from about 5 kPa to about 0.2 kPa; their references changed (#134).
- **Breaking:** the electro model reads one dictionary per topic:
  `electroProperties` (root), `myocardiumProperties`, `ionicProperties`,
  `conductionSystemProperties`, `torsoProperties`, `ecgProperties` and
  `activeTensionProperties`. A case written as one `electroProperties` file
  with `<solver>Coeffs` blocks no longer runs (#117).
- **Breaking:** `electroModel electrophysiology|singleCell` in
  `electroProperties` replaces `myocardiumSolver`; `myocardiumModel
  monodomain|bidomain|eikonal` is the first entry of `myocardiumProperties`.
- **Breaking:** a coupling block selects its coupler with `type` in place of
  `electroDomainCoupler`.
- **Breaking:** the single-cell stimulus protocol is in `electroProperties`.
- **Breaking:** the lead-field signature stores `myocardiumModel`; lead
  fields written by an earlier version are rebuilt.
- **Breaking:** the tutorials `electroHeart`, `electroMechHeart`,
  `idealizedTorso`, `purkinjeRestitution2D` and `ionicPathology` are folders
  of sibling cases, one per variant.
- Tutorial variants are files `<file>.<variant>` beside a tracked link to the
  default.

### Fixed

- `eikonalMonodomainPvjCoupler` runs with `ionicModels` blocks, and shifts its
  voltage template at each junction to the resting potential of the tissue
  there, after any pre-pacing, instead of one cell's value for the whole
  network. `vmTemplateOffset.<network>` holds one value per junction; a restart
  file with a single value is read as that value at every junction, and a
  restart without the file stops with an error.
- Exported ionic variables (`export` in `ionicProperties`) are zero until the
  first write time. Before, they held arbitrary numbers, which a probe sampling
  them earlier would record.
- `idealizedHeart/electroMechHeart/*`: the solid is converged in every step
  (`rTol 0.01`), with a momentum stabilisation `scaleFactor` of 0.5; the default
  0.1 inverts cells on this mesh. The displacements change, because the earlier
  tolerances stopped each step after one to four iterations.
- `Allwmake` no longer reports a build error because of a Clang warning in the
  log of `modules/solids4foam` that quotes a line containing `largestError /`.
- `TNNP` and `TNNPcompactBatched`: the `s` gate of the transient outward
  current follows ten Tusscher et al. (2004) in endocardial and M cells. The
  endocardial steady state is `1/(1 + exp((V + 28)/5))`, and M cells use the
  epicardial gate. The lowest voltage of the early notch rises by about
  0.5 mV in endocardial cells and 2 mV in M cells (single cell, 1 Hz).
- The eikonal Newton solver (`eikonalNonlinearSolver newton`) converges with
  `nonOrthogonalFixedValue` walls on non-orthogonal meshes and the
  `sealedWallLeastSquares` gradient. The wall values of the gradient took the
  wall correction from the previous gradient, so the residual depended on the
  previous evaluation and Newton failed in its first step. `correctedGauss`
  gets the same fix, but it starts from the previous gradient by default, so
  Newton still fails with it; with `start gauss` it needs enough corrections
  to converge the gradient in each evaluation. The outer iteration converges
  to the same result as before (#126).
- `springSupportedSlab`: the stiffness sweep `sweep_springStiffness.json` names
  its case folder and the file of each swept entry, and
  `postprocess_springStiffness.py` also finds finished cases nested below the
  case directories.
- `purkinjeRestitution2D/retrograde`: the full-tier reference takes the
  second-beat activation times the code gives (15 µs later).
- `ToRORd_dynClBatched` mounted with a tension model no longer normalises
  its IKr Markov states, which it does not do on its own.
- `AlievPanfilov` (scalar): a prescribed SBDF2 voltage ramp now moves
  `Vm` by the full rate times the step; it was 12.9 times too small (#134).
- Batched `AlievPanfilov`, `Courtemanche`, `Fabbri`, `Gaur`, `Grandi`,
  `PerisYague`, `Stewart` and `Trovato` use per-cell constants. Before, every
  cell ran with the default constants: a gradient axis was ignored without a
  message, and a `myocyte` region map with per-region overrides stopped at
  set-up. The per-cell constants now reach the host evaluation, the
  Rush–Larsen support and the CUDA kernels, as in the scalar models. Results
  without heterogeneity are unchanged.
- Bueno–Orovio (`BuenoOrovio`, `BuenoOrovioBatched`): below rest (u < 0) the
  slow gate's steady state `wInfty` is held at 1, its value at u = 0. Before,
  `1 - u/tauWInfty` rose above 1 there, and after an undershoot the next
  action potential could grow without bound. Results change only where u
  goes below 0.
- Batched `RL1`: a gate whose time constant underflows to 0 now takes
  its steady state, the limit of the exact update, instead of a forward
  Euler step with an infinite rate.
- `Gaur` conserves cytosolic calcium across the gap between its t-tubular
  (`cai`) and non-t-tubular (`cai2`) regions: the gap flux now enters `cai2`
  scaled by `vmyo1/vmyo2`. The published CellML scales it by `vmyo2/vmyo1`,
  which creates calcium whenever `cai` exceeds `cai2`. Gaur results change,
  scalar and batched.
- Electromechanics runs can be restarted without copying `f0` by hand:
  `sequentialElectroMechanical` reads `f0` from `0` when it is not in the
  start time, as solids4foam does. The solid still needs `restart yes;` from
  the first run on (#129).
- Bath bidomain cases with a myocardium `cellZone` no longer stop at start-up
  ("no fvMeshSubset mapping was supplied") or read `phiI` at the wrong size
  on restart when cardiacFoam is built with GCC 13, as on the OpenCFD
  Ubuntu 24.04 images: the myocardium solver could receive a null mesh
  subset, depending on the compiler's argument evaluation order.
- Ionic models no longer stop with a floating-point overflow when `Vm` or
  `Cai` leave the physiological range, as under a defibrillation shock; the
  10 CellML models with sigmoid terms and `cellML2foam` use overflow-safe
  forms (#114).
- Coupled electromechanical runs write the electro model's own output: the
  verification fields and the potential-domain fields (#101).
- Monodomain, bidomain and eikonal runs whose `ionicHeterogeneity` reads a
  field (the `field` of `namedRegions`, or of a `gradientAxes` axis) can be
  restarted from a later time: the field is read from the latest time
  directory that holds it, usually `0`, instead of the start time, where
  nothing writes it. Pre-pacing reads its region map the same way.

### Removed

- The utility `setFibreField`; fibre fields come from fiberFOAM.
- **Breaking** `couplingSignal` in `activeTensionProperties`: each tension
  model reads its own signal (`Vm` for NashPanfilov, `Cai` for the Land
  models); the key, whose only valid value was that signal, is not read.
- **Breaking:** the single-cell overrides of `prePacingProperties`
  (`singleCellIonicModel`, `ODESolver`, `deltaT`) and
  `beatComparisonInterval`. The single cell of each region is the region's
  tissue cell: the model, constants and `ODESolver` of its `ionicModels`
  block (and the tension model in electromechanics), at the case time
  step. A region left unpaced takes a `singleCellStimulus` with
  `stim_amplitude 0` and `stim_period_S1` its cycle length; each region can
  set its own.
- `initSampleCell`: the debug output of an ionic model samples its first
  cell.
- **Breaking:** the cross-bridge states of `TWorld` and `TWorldcompactBatched`
  (`contraction_TmBlocked`, `XW`, `XS`, `ZETAS`, `ZETAW`) and the algebraics
  that only they feed (`AV_Ta`, `AV_XU`, `AV_gamma_rate`, `AV_gamma_rate_w`,
  `AV_xb_*`). An ionic model alone makes no tension: it comes from the
  tension model (`LandNiedererTWorld`). T-World keeps its troponin
  occupancy; it now has 88 states, and restart files or pre-pacing seeds
  written with 93 do not load. Its other states are unchanged, bit for bit
  with fixed steps; an adaptive solver no longer includes the removed
  states in its error control (unchanged in a single-cell `RKF45` run).
- **Breaking:** key-level checks of the electro dictionaries in C++. A
  misspelled optional key is not reported by the solver (#117).
- **Breaking:** the face fibre field `f0f`, which nothing reads: the utility
  `interpolateFibreField`, which only made it from `f0`, is removed, and the
  tutorials no longer ship or make it (#129).

## [0.1] - 2026-12-10

First release. Archived at
[doi:10.5281/zenodo.25056458](https://doi.org/10.5281/zenodo.25056458).
