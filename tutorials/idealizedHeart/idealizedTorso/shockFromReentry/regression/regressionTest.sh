#!/usr/bin/env bash
set -euo pipefail

# Shared regression library (tutorials/regression/lib.sh), found by walking up
# from this case; CARDIAC_REGRESSION_LIB overrides the lookup.
regressionLib="${CARDIAC_REGRESSION_LIB:-}"
if [[ -z "${regressionLib}" ]]; then
    dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
    while [[ "${dir}" != / && ! -f "${dir}/regression/lib.sh" ]]; do
        dir="$(dirname "${dir}")"
    done
    regressionLib="${dir}/regression/lib.sh"
fi
. "${regressionLib}"

# A 10 A biphasic shock during re-entry, on the 4 ranks of
# system/decomposeParDict, from the re-entry state at 1.4 s to 1.43 s. Checks
# that the anterior pad potential follows the prescribed current (positive
# phase, then about minus half of it), that the shock polarises the
# myocardium beyond the action-potential range, and that Vm is back in that
# range 10 ms after the pulse.
#
# Alltest-full (regression/tier).

regression_init "Idealized torso shock from re-entry regression test" \
    regression/shockFromReentry.reference "$@"

regression_run_or_fail parallel

regression_compare || true
regression_finish
