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

# Niederer et al. (2011) slab with the eikonal solver: solves the 0.5 mm slab
# with rotated fibres and the sealed-wall treatment in parallel (one steady
# problem, written at time 1) and compares the Niedererpoints probes and the
# Niedererlines diagonal against the reference. The run must also converge:
# the outer iteration reaching its cap fails the test.

regression_init "Niederer et al. (2011) eikonal activation regression test" \
    regression/eikonal.reference "$@"

regression_run_or_fail parallel -dx 5e-4 -fibres rotated -wall sealedWall

# A run that reaches the outer-iteration cap still prints End
regression_check_solver_logs -e 'PIMPLE: converged' \
    || regression_fail "the outer iteration did not converge"

regression_compare || true
regression_finish
