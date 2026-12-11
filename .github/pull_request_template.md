# cardiacFoam pull request

## Problem, solution, and verification

<!-- Use short sentences. Explain terms that other developers may not know.
Link related issues. Keep this summary useful without the technical details. -->

**Problem:**

**Solution:**

**Verification:** State what you ran and the result. Say what is untested.

Closes #<!-- issue number, or delete this line -->

## Before review

<!-- Tick each item or say why it does not apply. Keep the PR in draft until
they are done. -->

- [ ] The base branch is `development` (only the release PR targets `main`).
- [ ] The PR has one topic.
- [ ] User-facing changes have an entry under `[Unreleased]` in `CHANGELOG.md`.
- [ ] It builds with `./Allwmake` in the build modes it touches (`lightweight`,
  `with-solids4foam`).
- [ ] The tutorials it affects pass their `regression/regressionTest.sh`.
- [ ] New models, utilities and tutorials are listed in the README of their
  library or folder.

## Technical details

<!-- Keep only the details that apply. Use "Not applicable" where needed. -->

- **Implementation:** Explain the main changes and why you chose this approach.
- **Numerical considerations:** State assumptions and effects on accuracy,
  stability and convergence. Link the method or reference.
- **Evidence:** Give case names, commands, build mode, OpenFOAM version,
  reference results and tolerances.
- **Compatibility:** Describe changes to dictionaries, defaults, dependencies,
  existing cases or solver behaviour.
- **Review focus:** Identify uncertainties and decisions that need human review.

See the [contribution guide][contributing] for the branch and review rules.

[contributing]: https://github.com/solids4foam/cardiacFoam/blob/development/CONTRIBUTING.md
