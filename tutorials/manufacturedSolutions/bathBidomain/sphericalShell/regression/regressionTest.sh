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

# Runs the case defaults (3D hex cubed sphere, N 12, conormalHarmonic, insulated
# outer sphere, parameter set default, T = 0.2) in serial and compares the
# summary values and error norms of the manufactured-solution error summary
# postProcessing/3D_hex_12_cells.dat with the reference.

regression_init "Bath-shell bidomain manufactured-solution regression test" \
    regression/bathShell.reference "$@"

regression_run_or_fail

REGRESSION_SUMMARY_FILE="$(regression_find_output \
    'Bath-shell bidomain manufactured solution error summary' 'postProcessing/*_cells.dat')" \
    || REGRESSION_SUMMARY_FILE=""
regression_require_output "bath-shell bidomain manufactured error summary" \
    "${REGRESSION_SUMMARY_FILE}" '# field L1 L2 Linf'

regression_compare || true
regression_finish
