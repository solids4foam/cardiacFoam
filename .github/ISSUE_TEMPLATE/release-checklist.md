---
name: Release checklist
about: Track the steps for a new cardiacFoam release
title: "Release vX.Y checklist"
labels: release
assignees: ""
---

## Pre-release

- [ ] All target PRs merged into `development`; CI green (`buildAndTest`)
- [ ] `preReleaseVersions` is green on the release PR (OpenFOAM versions that
      are not checked on every PR; it runs on PRs into `main`)
- [ ] The draft release PR `development` → `main` describes the release from
      the `[Unreleased]` entries of `CHANGELOG.md`
- [ ] Rename `[Unreleased]` in `CHANGELOG.md` to the version and date, and add
      an empty `[Unreleased]` above it
- [ ] `./tutorials/Alltest-regression` passes locally in both build modes
      (`lightweight` and `with-solids4foam`) on each supported OpenFOAM version
- [ ] Update `CITATION.cff` (`version`, `date-released`, authors)
- [ ] Keep `.zenodo.json` in step with `CITATION.cff` (title, creators,
      licence): Zenodo uses `.zenodo.json` in preference to `CITATION.cff`
- [ ] README and tutorial docs reflect any new features or breaking changes

## Tag and publish

- [ ] Merge the release PR into `main` with a merge commit
- [ ] Tag release on `main` (`vX.Y`) and push tag
- [ ] Create GitHub Release from tag with release notes (**not a draft**:
      publish directly, as Zenodo does not archive draft releases reliably)
- [ ] Confirm Zenodo archive was created correctly from the GitHub Release
      (check the Zenodo record renders and its metadata matches `CITATION.cff`)
- [ ] Confirm the Zenodo record lists ERC grant 101088740 (XenoSim) and is in
      the `xenosim` community (Horizon Europe grant agreement, Annex 5)
- [ ] After the first release: add the Zenodo concept DOI to `CITATION.cff`
      and the README

## Announce

- [ ] Post release announcement (as applicable)
