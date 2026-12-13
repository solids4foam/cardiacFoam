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
# against regression/monodomain.reference, then runs the graph-only
# runPurkinjeGraph utility and checks it against
# regression/monodomain.graphUtility.reference. The fine slab is kept, since
# the junctions exchange current with the tissue.

regression_init "purkinjeRestitution2D monodomain regression test" \
    regression/monodomain.reference "$@"
regression_require_run_mode
REGRESSION_TIME_WINDOW=1e-6

# macOS strips DYLD_LIBRARY_PATH from child processes; runPurkinjeGraph is
# called directly rather than through RunFunctions.
if [[ "$(uname -s)" == "Darwin" && -n "${WM_PROJECT_DIR:-}" && -n "${WM_OPTIONS:-}" ]]; then
    openfoamLibDir="${WM_PROJECT_DIR}/platforms/${WM_OPTIONS}/lib"
    if [[ -d "${openfoamLibDir}" ]]; then
        export DYLD_LIBRARY_PATH="${openfoamLibDir}:${DYLD_LIBRARY_PATH:-}"
    fi
fi

regression_run_or_fail parallel
regression_compare || true

rm -rf postProcessing
if runPurkinjeGraph -case . -network purkinjeNetwork > log.runPurkinjeGraph 2>&1; then
    regression_compare regression/monodomain.graphUtility.reference || true
else
    regression_fail "runPurkinjeGraph exited non-zero"
    regression_log_tail runPurkinjeGraph log.runPurkinjeGraph
fi

regression_finish
