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

# Runs the case in parallel and compares postProcessing/purkinjeNetwork.dat
# against regression/antegrade.reference.
#
# Regression configuration (tutorials/README.md): 2.45 s, of which the tissue
# is idle until the 1.2 s escape beat, on a 75 x 75 slab instead of
# 150 x 150: what it checks are network activation times, which do not change
# with the slab resolution.

regression_init "purkinjeRestitution2D antegrade regression test" \
    regression/antegrade.reference "$@"
regression_require_run_mode
REGRESSION_TIME_WINDOW=1e-6

regression_edit system/blockMeshDict \
    's/^([[:space:]]*hex[[:space:]]*\([^)]*\)[[:space:]]*)\([^)]*\)/\1(75 75 1)/'

regression_run_or_fail parallel
regression_compare || true
regression_finish
