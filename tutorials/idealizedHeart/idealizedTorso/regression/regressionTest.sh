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

# The heart-only bidomain (leadField coupling, sealed wall) with the bounded
# Laplacian of Vm, on 6 ranks, to 30 ms: the Purkinje network has excited the
# endocardium and the front is in the wall. Checks the lowest Vm of the
# myocardium (system/myocardiumVmMin) at 25 and 30 ms, which stays at the
# resting potential, and three body-surface potentials at 30 ms.
#
# Full tier (regression/full-only); needs the full solids4foam build with
# PETSc for buildLeadFields (regression/needs-solids4foam).

regression_init "Idealized torso bidomain regression test" \
    regression/idealizedTorso.reference "$@"
regression_require_solids4foam

regression_run_or_fail leadField sealed parallel -endTime 0.03 -laplacian bounded

regression_compare || true
regression_finish
