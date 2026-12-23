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

# Runs 0.25 s of the beat, up to the end of ventricular activation, on 4
# processors. The computed checks hold for any conductivity.

regression_init "Square heart regression test (monodomain)" \
    regression/monodomain.reference "$@"
regression_require_run_mode
regression_set system/controlDict endTime 0.25
regression_run_or_fail parallel

# value <file> <column>: a value at the last time
value()
{
    awk -v c="$2" '!/^#/ { v = $c } END { print v }' "postProcessing/$1"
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

node0=$(value purkinjeNetwork.dat 2)
node11=$(value purkinjeNetwork.dat 13)

check "the atrial wave starts the network at the AV entry" \
    "(${node0} - $(value probes/0/activationTime 2))^2 < 2e-3^2"
for column in 4:V1 6:V2; do
    check "no leak across the insulating wall at ${column#*:}" \
        "$(value probes/0/activationTime "${column%:*}") > ${node11}"
done
# 8 mm at 3.328*sqrt(5.78e-4) m/s, then 29 mm at 3.328 m/s
check "AV delay" "(${node11} - ${node0} - 0.108701)^2 < 1e-6^2"

regression_compare || true
regression_finish
