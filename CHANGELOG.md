# Changelog

This changelog lists the user-facing changes in each cardiacFoam release. For
commit-level details, see the
[GitHub Releases](https://github.com/solids4foam/cardiacFoam/releases) page.

Each pull request into `development` adds its entry under `[Unreleased]`, in
one of the groups `Added`, `Changed`, `Fixed` or `Removed`. Mark a change that
breaks existing cases with **Breaking**.

## [Unreleased]

### Added

- Coupled cell integration (`cellOdeModels`): an ionic and an active-tension
  model advance as one system per cell, in the same stages, in the
  myocardium reaction step (monodomain, bidomain), the single-cell solver
  and tissue pre-pacing. `troponinFeedback yes` in
  `activeTensionProperties` returns the troponin binding rate of
  `LandNiedererTWorld` to `TWorld` within each stage. `activeTensionSignal
  localCells` runs ionic and tension cells driven by an eikonal activation
  (#134).

- Troponin feedback for more cell models: an ionic model declares its
  troponin capacity in its family information and then takes the troponin
  binding rate of a tension model with `troponinFeedback yes`. `TNNP` takes
  it (new constant `Tn_c_max`, the troponin share of `Buf_c`), and
  `LandNiederer` and `LandNiedererBatched` supply it.
- `LandNiederer` with `calciumRegions 2` runs one Land state set per calcium
  region of an ionic model with two regions and returns their
  volume-weighted tension. With `troponinFeedback yes`, `Gaur` takes the
  troponin binding rate of each region in that region's calcium balance.

- Newton solver for the advection-diffusion eikonal: `eikonalNonlinearSolver
  newton` in `myocardiumProperties` solves the same discrete equation by PETSc
  SNES (Jacobian-free Newton-Krylov, or a coloured finite-difference Jacobian
  in serial) in place of the relaxed outer iteration. It needs cardiacFoam
  built with PETSc. The `sphericalShell` eikonal tutorial selects it with
  `-nonlinearSolver newton` (#118).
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

- **Breaking:** every model reads its integration settings from one
  `ODESolver` block: an OpenFOAM adaptive solver with `absTol`, `relTol`,
  `maxSteps`, or for batched models `euler` / `rushLarsen` with `substeps`.
  `batchedIntegrator`, `batchedSubsteps` and flat `solver`, `absTol`,
  `relTol`, `maxSteps`, `substeps` entries stop the run; pre-pacing
  overrides take an `ODESolver` block too (#134).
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

- `Gaur` conserves cytosolic calcium across the gap between its t-tubular
  (`cai`) and non-t-tubular (`cai2`) regions: the gap flux now enters `cai2`
  scaled by `vmyo1/vmyo2`. The published CellML scales it by `vmyo2/vmyo1`,
  which creates calcium whenever `cai` exceeds `cai2`. Gaur results change,
  scalar and batched.
- `Gaur` gives tension models, ionic templates and `eikonalToionicWave` the
  volume average of its two calcium regions as `Cai`, not the t-tubular
  `cai` alone.
- `AlievPanfilov` (scalar): a prescribed SBDF2 voltage ramp now moves
  `Vm` by the full rate times the step; it was 12.9 times too small (#134).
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

### Removed

- **Breaking:** key-level checks of the electro dictionaries in C++. A
  misspelled optional key is not reported by the solver (#117).

## [0.1] - 2026-12-10

First release. Archived at
[doi:10.5281/zenodo.25056458](https://doi.org/10.5281/zenodo.25056458).
