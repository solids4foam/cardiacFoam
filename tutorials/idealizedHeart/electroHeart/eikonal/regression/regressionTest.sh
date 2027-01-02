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

# Probes activationTime at a Purkinje-myocardial-junction site on the LV septal
# wall (node 359 of the shared purkinjeGraph) and samples the pseudo-ECG. The
# same point is the one conductionBlock's lbbb check requires to stay
# un-activated; here it must have activated, at 15.3 ms. The eikonal myocardium
# solves one steady problem and writes only time 1.
#
# Alltest-full (regression/tier), on the human Purkinje tree; the pig tree is
# only a different input and is not run.

regression_init "Idealized heart injection regression test (eikonal)" \
    regression/injection.reference "$@"
regression_require_run_mode

regression_run_or_fail human parallel
# A run that reaches the outer-iteration cap still prints End
if ! regression_check_solver_logs -e 'PIMPLE: converged'; then
    regression_fail "eikonal: the outer iteration did not converge"
fi
regression_compare || true
regression_finish
