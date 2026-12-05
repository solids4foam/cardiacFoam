#!/usr/bin/env bash
set -euo pipefail

# Checks that the case table in tutorials/README.md agrees with the test
# scripts. The Regression column of every case row names its level:
# `regression`, `full` or `none`. A row marked `regression` must be a case
# that Alltest-regression lists, a row marked `full` one that Alltest-full
# lists, and every listed case must have such a row. Every regression/tier
# file must contain exactly "full".

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

indexed()
{
    awk -F'|' -v tier="\`$1\`" '
        /^\| \[`/ {
            path = $2; sub(/^ *\[`/, "", path); sub(/`\].*$/, "", path)
            if (index($5, tier)) print path
        }' "${ROOT_DIR}/README.md" | sort
}

listed() { "${ROOT_DIR}/$1" --list | sed -E 's/  \([^)]*\)//g' | sort; }

status=0
compareLevel()
{
    local level="$1" indexedCases="$2" discoveredCases="$3" missing
    missing="$(comm -13 <(echo "${indexedCases}") <(echo "${discoveredCases}") | grep . || true)"
    if [[ -n "${missing}" ]]; then
        echo "FAIL: run by the ${level} level but not marked \`${level}\` in tutorials/README.md:"
        printf '  %s\n' ${missing}
        status=1
    fi
    missing="$(comm -23 <(echo "${indexedCases}") <(echo "${discoveredCases}") | grep . || true)"
    if [[ -n "${missing}" ]]; then
        echo "FAIL: marked \`${level}\` in tutorials/README.md but not run by the ${level} level:"
        printf '  %s\n' ${missing}
        status=1
    fi
}

regressionCases="$(listed Alltest-regression)"
fullCases="$(listed Alltest-full)"
compareLevel regression "$(indexed regression)" "${regressionCases}"
compareLevel full "$(indexed full)" "${fullCases}"

while IFS= read -r tierFile; do
    if [[ "$(tr -d '[:space:]' < "${tierFile}")" != full ]]; then
        echo "FAIL: ${tierFile#"${ROOT_DIR}"/} must contain exactly 'full'"
        status=1
    fi
done < <(find "${ROOT_DIR}" -path '*/regression/tier' -not -path '*/results/*')

if (( status == 0 )); then
    echo "PASS: tutorials/README.md index and the test scripts agree" \
         "($(grep -c . <<< "${regressionCases}") regression, $(grep -c . <<< "${fullCases}") full)"
fi
exit "${status}"
