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

# Runs the two passes serially and on 4 processors, against the same
# reference. The computed checks hold for any conductivity.

regression_init "Square heart regression test (eikonal)" \
    regression/eikonal.reference "$@"
regression_require_run_mode

# value <pass directory> <column>: an activation time of activationProbes
value()
{
    awk -v c="$2" '!/^#/ { v = $c } END { print v }' "$1/activationProbes/0/activationTime"
}

# check <label> <awk condition>: record a computed check
check()
{
    if awk "BEGIN { exit !($2) }"; then
        regression_record pass "$1"
    else
        regression_record fail "$1" "$2"
    fi
}

for mode in serial parallel; do
    if [[ "${mode}" == parallel ]]; then
        regression_run_or_fail parallel
    else
        regression_run_or_fail
    fi

    if regression_check_solver_logs -e 'PIMPLE: converged' \
        log.cardiacFoam.firstPass log.cardiacFoam.secondPass; then
        regression_record pass "${mode}: both passes converged"
    else
        regression_fail "${mode}: both passes converged"
    fi

    first=postProcessing.firstPass
    second=postProcessing
    read -r node0 node11 <<< "$(awk '!/^#/ { a = $2; b = $13 } END { print a, b }' \
        ${second}/purkinjeNetwork.dat)"

    check "${mode}: the network starts at the atrial time of the AV entry" \
        "(${node0} - $(value ${second} 2))^2 < 1e-5^2"
    for column in 2:AV 3:A1 5:A2; do
        check "${mode}: ${column#*:} is the same in both passes" \
            "($(value ${first} "${column%:*}") - $(value ${second} "${column%:*}"))^2 < 1e-5^2"
    done
    for column in 4:V1 6:V2; do
        check "${mode}: no leak across the insulating wall at ${column#*:}" \
            "$(value ${second} "${column%:*}") > ${node11}"
    done
    # 8 mm at 3.328*sqrt(5.78e-4) m/s, then 29 mm at 3.328 m/s
    check "${mode}: AV delay" "(${node11} - ${node0} - 0.108701)^2 < 1e-6^2"

    regression_compare || true
done

regression_finish
