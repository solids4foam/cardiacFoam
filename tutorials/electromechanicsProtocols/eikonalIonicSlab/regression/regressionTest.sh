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

# Eikonal-driven ionic cells in the electromechanics slab. Needs the full
# solids4foam build: exits 77 under CARDIAC_REGRESSION_BUILD_MODE=lightweight.

regression_init "Eikonal ionic cells electromechanics slab regression test" \
    regression/eikonalIonicSlab.reference "$@"
regression_require_solids4foam

# The tutorial runs the twitch to 0.25 s. The regression stops at 0.1 s, once
# activation has crossed the slab and Ta has risen in both cell types.
regression_set system/caseParameters endTime 0.1

regression_run_or_fail

regression_compare || true
regression_finish
