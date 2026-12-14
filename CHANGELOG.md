# Changelog

This changelog lists the user-facing changes in each cardiacFoam release. For
commit-level details, see the
[GitHub Releases](https://github.com/solids4foam/cardiacFoam/releases) page.

Each pull request into `development` adds its entry under `[Unreleased]`, in
one of the groups `Added`, `Changed`, `Fixed` or `Removed`. Mark a change that
breaks existing cases with **Breaking**.

## [Unreleased]

### Added

- `personalizedTemplates` (`eikonalECG`) and `activeTensionTemplates` accept
  an `ionicModels` block, one ionic model per cellZone or field range, so
  atria and ventricles can use different action-potential templates (#116).
- Electroporation current of DeBruin and Krassowska for any ionic model, in
  the monodomain and the bidomain, as an optional `electroporation`
  sub-dictionary of the myocardium coefficients (#115).
- Boundary non-orthogonal correction for prescribed (fixed-value) walls, a
  consistent corrected Gauss gradient scheme, and options of the eikonal
  cube tutorial that use them (#111).

### Fixed

- Ionic models no longer stop with a floating-point overflow when `Vm` or
  `Cai` leave the physiological range, as under a defibrillation shock; the
  10 CellML models with sigmoid terms and `cellML2foam` use overflow-safe
  forms (#114).
- Coupled electromechanical runs write the electro model's own output: the
  verification fields and the potential-domain fields (#101).

## [0.1] - 2026-12-10

First release. Archived at
[doi:10.5281/zenodo.25056458](https://doi.org/10.5281/zenodo.25056458).
