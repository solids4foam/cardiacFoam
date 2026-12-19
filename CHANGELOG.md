# Changelog

This changelog lists the user-facing changes in each cardiacFoam release. For
commit-level details, see the
[GitHub Releases](https://github.com/solids4foam/cardiacFoam/releases) page.

Each pull request into `development` adds its entry under `[Unreleased]`, in
one of the groups `Added`, `Changed`, `Fixed` or `Removed`. Mark a change that
breaks existing cases with **Breaking**.

## [Unreleased]

### Added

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

- **Breaking:** key-level checks of the electro dictionaries in C++. A
  misspelled optional key is not reported by the solver (#117).
- **Breaking:** the face fibre field `f0f`, which nothing reads:
  `setFibreField` no longer writes it, the utility `interpolateFibreField`,
  which only made it from `f0`, is removed, and the tutorials no longer ship
  or make it (#129).

## [0.1] - 2026-12-10

First release. Archived at
[doi:10.5281/zenodo.25056458](https://doi.org/10.5281/zenodo.25056458).
