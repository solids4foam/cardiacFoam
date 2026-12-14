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
# against regression/retrograde.reference.
#
# Regression configuration (tutorials/README.md): stops at 0.6 s, once the
# second beat has crossed the network, instead of 0.9 s. It keeps the fine
# slab, since the junctions exchange current with the tissue.

regression_init "purkinjeRestitution2D retrograde regression test" \
    regression/retrograde.reference "$@"
regression_require_run_mode
REGRESSION_TIME_WINDOW=1e-6
regression_set system/controlDict endTime 0.6

regression_run_or_fail parallel
regression_compare || true
regression_finish
