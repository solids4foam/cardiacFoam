#!/usr/bin/env bash
# ============================================================
# cardiacFoam tutorial test runner
#
# Shared by tutorials/Alltest, tutorials/Alltest-regression and
# tutorials/Alltest-full; see tutorials/README.md ("Testing the tutorials").
#
# Usage: runner.sh <smoke|regression|full> [--list] [--only PATTERN]...
#
#   regression  the cases with regression/regressionTest.sh and no
#               regression/tier file
#   full        the cases whose regression/tier file contains "full"
#   smoke       every tracked tutorial Allrun, cut to a few time steps
#
#   --list          print the level's cases and exit; no build mode needed
#   --only PATTERN  run only cases whose path matches the extended regular
#                   expression PATTERN (repeatable)
#
# Environment:
#   CARDIAC_REGRESSION_BUILD_MODE  with-solids4foam | lightweight (required)
#   CARDIAC_TUTORIALS_ROOT         tutorials tree (default: this file's ../)
#   CARDIAC_TEST_ROOT              output folder
#                                  (default: <tutorials>/../tutorialsTest-<level>)
#
# Each case runs on a copy under the output folder, which also holds
#   logs/<case>.log   everything the case printed ('/' in the path -> '__')
#   summary.txt       the table printed on screen, the totals and the failures
#   summary.json      per case: status, reason, duration, counts, check rows
#
# Exit status: 0 when every case passed or was an expected skip, 1 when any
# case failed, 2 on a usage error (including a selection with no case).
#
# Markers, in a case's regression/ folder:
#   tier               "full": the case belongs to the full level
#   needs-solids4foam  exit 77 is expected in lightweight mode
#   needs-tools        tools, one per line; exit 77 is expected
#   skips-on-openfoam  OpenFOAM versions, one per line, where 77 is expected
#   no-smoke           one-line reason: the case is not in the smoke level
#   smoke-args         first line: the arguments the smoke level gives Allrun
# Any other exit 77 is a failure.
# ============================================================
set -Eeuo pipefail

RUNNER_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${CARDIAC_TUTORIALS_ROOT:-${RUNNER_DIR}/..}" && pwd)"

usage()
{
    sed -n '/^# Usage:/,/^# Exit status/p' "${BASH_SOURCE[0]}" | sed '$d; s/^# \{0,1\}//'
}

level="${1:-}"
case "${level}" in
    smoke|regression|full) shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "runner.sh: the first argument must be smoke, regression or full" >&2; exit 2 ;;
esac

listOnly=0
onlyPatterns=()
while (( $# > 0 )); do
    case "$1" in
        --list) listOnly=1 ;;
        --only)
            (( $# >= 2 )) || { echo "--only requires a pattern" >&2; exit 2; }
            patternRc=0; [[ "" =~ $2 ]] || patternRc=$?
            if (( patternRc == 2 )); then
                echo "invalid --only pattern: $2" >&2; exit 2
            fi
            onlyPatterns+=("$2"); shift ;;
        -h|--help) usage; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
    shift
done

TEST_ROOT="${CARDIAC_TEST_ROOT:-${ROOT_DIR}/../tutorialsTest-${level}}"
[[ "${TEST_ROOT}" == /* ]] || TEST_ROOT="${PWD}/${TEST_ROOT}"

# ------------------------------------------------------------
# Markers
# ------------------------------------------------------------

marker() { echo "${ROOT_DIR}/$1/regression/$2"; }

inFullTier() { [[ -f "$(marker "$1" tier)" ]] && [[ "$(tr -d '[:space:]' < "$(marker "$1" tier)")" == full ]]; }

needsSolids4Foam() { [[ -e "$(marker "$1" needs-solids4foam)" ]]; }

# toolsNeeded <case>: the tools named in needs-tools, comma separated
toolsNeeded()
{
    grep -v '^[[:space:]]*$' "$(marker "$1" needs-tools)" 2>/dev/null | paste -sd, - | sed 's/,/, /g'
}

skipsThisVersion()
{
    [[ -f "$(marker "$1" skips-on-openfoam)" ]] \
        && grep -qx -- "${WM_PROJECT_VERSION:-}" "$(marker "$1" skips-on-openfoam)"
}

# missingTools <case>: the tools named in needs-tools that are not on PATH,
# comma separated; empty when every one is there
missingTools()
{
    local tool missing=()
    [[ -f "$(marker "$1" needs-tools)" ]] || return 0
    while IFS= read -r tool; do
        tool="${tool//[[:space:]]/}"
        [[ -n "${tool}" ]] || continue
        command -v "${tool}" > /dev/null 2>&1 || missing+=("${tool}")
    done < "$(marker "$1" needs-tools)"
    (( ${#missing[@]} > 0 )) && printf '%s, ' "${missing[@]}" | sed 's/, $//'
    return 0
}

# skipReason <case>: why an exit 77 of <case> is expected; empty when it is
# not. needs-tools makes it expected only when a tool it names is missing.
skipReason()
{
    local c="$1" missing
    missing="$(missingTools "${c}")"
    if [[ "${buildMode}" == lightweight ]] && needsSolids4Foam "${c}"; then
        echo "needs solids4foam (lightweight build)"
    elif [[ -n "${missing}" ]]; then
        echo "needs tools: ${missing}"
    elif skipsThisVersion "${c}"; then
        echo "skips on OpenFOAM ${WM_PROJECT_VERSION}"
    fi
}

# listTags <case>: the markers of <case>, for --list
listTags()
{
    local c="$1" tags=""
    needsSolids4Foam "${c}" && tags="${tags}  (needs-solids4foam)"
    [[ -f "$(marker "${c}" needs-tools)" ]] && tags="${tags}  (needs tools: $(toolsNeeded "${c}"))"
    [[ -f "$(marker "${c}" skips-on-openfoam)" ]] \
        && tags="${tags}  (skips on: $(paste -sd' ' "$(marker "${c}" skips-on-openfoam)"))"
    printf '%s' "${tags}"
}

# ------------------------------------------------------------
# Discovery
# ------------------------------------------------------------

discoverRegressionCases()
{
    find "${ROOT_DIR}" -path '*/regression/regressionTest.sh' \
        -not -path '*/results/*' -not -path '*/.tmp/*' -not -path '*/runs/*' \
        | while IFS= read -r f; do
              f="${f#"${ROOT_DIR}/"}"
              printf '%s\n' "${f%/regression/regressionTest.sh}"
          done \
        | LC_ALL=C sort
}

# discoverSmokeCases: the directories of the tutorial Allruns that git
# tracks (every Allrun when the tree is not a git checkout)
discoverSmokeCases()
{
    {
        if git -C "${ROOT_DIR}" rev-parse --is-inside-work-tree > /dev/null 2>&1; then
            git -C "${ROOT_DIR}" ls-files -- 'Allrun' '*/Allrun'
        else
            (cd "${ROOT_DIR}" && find . -name Allrun -type f | sed 's|^\./||')
        fi
    } | grep -vE '(^|/)(results|\.tmp|runs)/' | sed -n 's|/Allrun$||p' | LC_ALL=C sort
}

noSmokeReason() { head -1 "$(marker "$1" no-smoke)" 2>/dev/null; }

# smokeArgs <case>: the Allrun arguments on the first line of smoke-args
smokeArgs() { head -1 "$(marker "$1" smoke-args)" 2>/dev/null || true; }

ALL_CASES=()
while IFS= read -r c; do ALL_CASES+=("$c"); done < <(discoverRegressionCases)

SMOKE_CASES=()
if [[ "${level}" == smoke ]]; then
    while IFS= read -r c; do SMOKE_CASES+=("$c"); done < <(discoverSmokeCases)
fi

# A case nested in another is run on its own, so the copy of the outer case
# leaves it out
NESTED_CANDIDATES=(${ALL_CASES[@]+"${ALL_CASES[@]}"} ${SMOKE_CASES[@]+"${SMOKE_CASES[@]}"})

levelCases()
{
    local c
    case "${level}" in
        regression) for c in "${ALL_CASES[@]+"${ALL_CASES[@]}"}"; do inFullTier "$c" || echo "$c"; done ;;
        full)       for c in "${ALL_CASES[@]+"${ALL_CASES[@]}"}"; do inFullTier "$c" && echo "$c"; done ;;
        smoke)      for c in "${SMOKE_CASES[@]+"${SMOKE_CASES[@]}"}"; do echo "$c"; done ;;
    esac
    return 0
}

CASES=()
NOT_IN_LEVEL=()
while IFS= read -r c; do
    [[ -n "$c" ]] || continue
    if (( ${#onlyPatterns[@]} > 0 )); then
        keep=0
        for p in "${onlyPatterns[@]}"; do [[ "$c" =~ $p ]] && keep=1; done
        (( keep )) || continue
    fi
    if [[ "${level}" == smoke && -f "$(marker "$c" no-smoke)" ]]; then
        NOT_IN_LEVEL+=("$c")
        continue
    fi
    CASES+=("$c")
done < <(levelCases)

if (( listOnly )); then
    buildMode="${CARDIAC_REGRESSION_BUILD_MODE:-}"
    for c in "${CASES[@]+"${CASES[@]}"}"; do
        echo "${c}$(listTags "$c")"
    done
    for c in "${NOT_IN_LEVEL[@]+"${NOT_IN_LEVEL[@]}"}"; do
        echo "${c}  (not in Alltest: $(noSmokeReason "$c"))"
    done
    exit 0
fi

if (( ${#CASES[@]} == 0 )); then
    echo "no case selected for the ${level} level${onlyPatterns[*]:+ by --only ${onlyPatterns[*]}}" >&2
    exit 2
fi

buildMode="${CARDIAC_REGRESSION_BUILD_MODE:-}"
case "${buildMode}" in
    with-solids4foam|lightweight) ;;
    *)
        echo "CARDIAC_REGRESSION_BUILD_MODE must be 'with-solids4foam' or 'lightweight'." >&2
        exit 2
        ;;
esac

# ------------------------------------------------------------
# Copying a case without its generated output
# ------------------------------------------------------------

# timeDirs <dir>: the time directories of <dir> except 0, by name, one per
# line, in numeric order (portable: BSD find has no extended -regex)
timeDirs()
{
    local d name
    for d in "$1"/*/; do
        [[ -d "${d}" ]] || continue
        name="$(basename "${d}")"
        [[ "${name}" =~ ^-?[0-9]+(\.[0-9]*)?([eE][-+]?[0-9]+)?$ && "${name}" != 0 ]] \
            && echo "${name}"
    done | sort -g
}

# copyCase <case>: copy the tracked inputs of a case, leaving behind solver
# output, logs, study results, caches, generated meshes, time directories
# and any nested case that is discovered on its own.
copyCase()
{
    local case="$1"
    local src="${ROOT_DIR}/${case}"
    local dst="${TEST_ROOT}/${case}"
    local -a ex=(
        --exclude='./postProcessing*' --exclude='./processor*' --exclude='./log.*'
        --exclude='results' --exclude='__pycache__' --exclude='.tmp'
        --exclude='./constant/polyMesh' --exclude='./constant/*/polyMesh'
        --exclude='*.foam' --exclude='./platforms' --exclude='./runs'
    )
    local d other
    # time directories (anything numeric except 0)
    while IFS= read -r d; do
        ex+=(--exclude="./${d}")
    done < <(timeDirs "${src}")
    # nested cases run on their own
    for other in "${NESTED_CANDIDATES[@]+"${NESTED_CANDIDATES[@]}"}"; do
        [[ "${other}" == "${case}/"* ]] && ex+=(--exclude="./${other#"${case}"/}")
    done

    rm -rf "${dst}"
    mkdir -p "${dst}"
    tar -C "${src}" "${ex[@]}" -cf - . | tar -C "${dst}" -xf -

    # idealizedHeart/* cases read their shared mesh and anatomy fields from
    # idealizedHeart/mesh, written from mesh/heartTorso by
    # idealizedHeart/prepareHeartMesh (tutorials/idealizedHeart/README.md).
    # Bring the committed inputs in once per run.
    if [[ "${case}" == idealizedHeart/* && ! -d "${TEST_ROOT}/idealizedHeart/mesh" \
          && -d "${ROOT_DIR}/idealizedHeart/mesh/heartTorso" ]]; then
        mkdir -p "${TEST_ROOT}/idealizedHeart/mesh/constant"
        cp -a "${ROOT_DIR}/idealizedHeart/mesh/heartTorso" "${TEST_ROOT}/idealizedHeart/mesh/heartTorso"
        # the re-entry state that idealizedTorso/torsoDefibrillation restarts from
        if [[ -d "${ROOT_DIR}/idealizedHeart/mesh/heartTorsoReentry" ]]; then
            cp -a "${ROOT_DIR}/idealizedHeart/mesh/heartTorsoReentry" \
                  "${TEST_ROOT}/idealizedHeart/mesh/heartTorsoReentry"
        fi
        cp -a "${ROOT_DIR}/idealizedHeart/mesh/constant/purkinjeGraph" \
              "${ROOT_DIR}/idealizedHeart/mesh/constant/purkinjeGraphPig" \
              "${TEST_ROOT}/idealizedHeart/mesh/constant/"
        cp -a "${ROOT_DIR}/idealizedHeart/prepareHeartMesh" "${TEST_ROOT}/idealizedHeart/"
    fi
    # squareHeart/* cases build their mesh with squareHeart/mesh/prepareMesh
    if [[ "${case}" == idealizedHeart/squareHeart/* \
          && ! -d "${TEST_ROOT}/idealizedHeart/squareHeart/mesh" ]]; then
        cp -a "${ROOT_DIR}/idealizedHeart/squareHeart/mesh" "${TEST_ROOT}/idealizedHeart/squareHeart/mesh"
    fi
}

# ------------------------------------------------------------
# Reports
# ------------------------------------------------------------

jsonString()
{
    local s="$1"
    s=${s//\\/\\\\}
    s=${s//\"/\\\"}
    s=${s//$'\n'/\\n}
    s=${s//$'\t'/\\t}
    s=${s//$'\r'/\\r}
    # every other control character as \u00XX
    local code ch
    for (( code = 1; code < 32; code++ )); do
        printf -v ch "\\$(printf '%03o' "${code}")"
        [[ "$s" == *"${ch}"* ]] && s=${s//"${ch}"/$(printf '\\u%04x' "${code}")}
    done
    printf '%s' "$s"
}

# reportCount <report> <key>: an integer field of a case report, 0 if absent
reportCount()
{
    local v
    v="$(sed -n "s/^[[:space:]]*\"$2\":[[:space:]]*\([0-9][0-9]*\).*/\1/p" "$1" | head -1)"
    echo "${v:-0}"
}

# reportRows <report>: the comma-separated rows of the report's results array
# (the array may span lines)
reportRows()
{
    awk '/^[[:space:]]*"results":/ { on = 1 } on { buf = buf $0 } END { print buf }' "$1" \
        | sed -e 's/^[[:space:]]*"results":[[:space:]]*\[//' -e 's/\][[:space:]]*}*[[:space:]]*$//'
}

# failingRows <report>: one line per failed row, "<label>: <reason>"
failingRows()
{
    reportRows "$1" | awk '
        function field(row, key,    re, v) {
            re = "\"" key "\":(\"([^\"\\\\]|\\\\.)*\"|[^,}]*)"
            if (!match(row, re)) return ""
            v = substr(row, RSTART + length(key) + 3, RLENGTH - length(key) - 3)
            if (v ~ /^".*"$/) v = substr(v, 2, length(v) - 2)
            if (v == "null") v = ""
            gsub(/\\"/, "\"", v)
            return v
        }
        {
            n = split($0, rows, /\},\{/)
            for (i = 1; i <= n; i++) {
                r = rows[i]
                if (field(r, "status") != "failed") continue
                kind = field(r, "kind"); file = field(r, "file"); reason = field(r, "reason")
                if (kind == "check") {
                    print file (reason != "" ? ": " reason : "")
                } else {
                    label = kind " " file
                    if (field(r, "column") != "") label = label " " field(r, "column")
                    if (field(r, "time") != "") label = label " @" field(r, "time")
                    detail = reason
                    if (field(r, "actual") != "")
                        detail = "actual=" field(r, "actual") " expected=" field(r, "expected") \
                                 " tolerance=" field(r, "tolerance")
                    print label ": " detail
                }
            }
        }'
}

# ------------------------------------------------------------
# Output
# ------------------------------------------------------------

SUMMARY_TXT="${TEST_ROOT}/summary.txt"
CASE_ROWS=""     # temp file: one JSON object per case
nameWidth=8

emit() { printf '%s\n' "$*" | tee -a "${SUMMARY_TXT}"; }

# caseLine <index> <case> <PASS|FAIL|SKIP> <detail> [seconds]
caseLine()
{
    local line
    line="$(printf '[%2d/%d] %-*s  %-4s  %s' "$1" "${#CASES[@]}" "${nameWidth}" "$2" "$3" "$4")"
    [[ -n "${5:-}" ]] && line="$(printf '%-*s  %4d s' $((nameWidth + 40)) "${line}" "$5")"
    emit "${line}"
}

# recordCase <case> <status> <reason> <seconds> <checks> <failures> <skipped> <report> [warnings]
recordCase()
{
    local rows=""
    [[ -n "$8" && -f "$8" ]] && rows="$(reportRows "$8")"
    printf '{"case":"%s","status":"%s","reason":"%s","duration_s":%s,"checks":%s,"failures":%s,"skipped_checks":%s,"warnings":%s,"log":"%s","results":[%s]}\n' \
        "$(jsonString "$1")" "$2" "$(jsonString "$3")" "$4" "$5" "$6" "$7" "${9:-0}" \
        "logs/$(logName "$1")" "${rows}" >> "${CASE_ROWS}"
}

logName() { echo "${1//\//__}.log"; }

# ------------------------------------------------------------
# Running a regression case
# ------------------------------------------------------------

passed=0
failed=0
skipped=0
failedCases=()

# runRegressionCase <index> <case>
runRegressionCase()
{
    local i="$1" c="$2"
    local log="${TEST_ROOT}/logs/$(logName "$c")"
    local report="${TEST_ROOT}/reports/${c//\//__}.json"
    local rc=0 start seconds reason checks failures skips detail row

    copyCase "$c"
    start="$(date +%s)"
    (cd "${TEST_ROOT}/${c}" && ./regression/regressionTest.sh --report "${report}") \
        > "${log}" 2>&1 || rc=$?
    seconds=$(( $(date +%s) - start ))

    if (( rc == 77 )); then
        reason="$(skipReason "$c")"
        if [[ -n "${reason}" ]]; then
            skipped=$((skipped + 1))
            caseLine "$i" "$c" SKIP "${reason}"
            recordCase "$c" skipped "${reason}" "${seconds}" 0 0 0 ""
            return 0
        fi
        failed=$((failed + 1)); failedCases+=("$c")
        caseLine "$i" "$c" FAIL "unexpected skip (exit 77, no marker)" "${seconds}"
        recordCase "$c" failed "unexpected skip (exit 77, no marker)" "${seconds}" 0 0 0 ""
        return 0
    fi

    if [[ ! -f "${report}" ]]; then
        reason="no report written (exit ${rc})"
        failed=$((failed + 1)); failedCases+=("$c")
        caseLine "$i" "$c" FAIL "${reason}" "${seconds}"
        tail -n 20 "${log}" | sed 's/^/          | /' | tee -a "${SUMMARY_TXT}"
        recordCase "$c" failed "${reason}" "${seconds}" 0 0 0 ""
        return 0
    fi

    checks="$(reportCount "${report}" checks)"
    failures="$(reportCount "${report}" failures)"
    skips="$(reportCount "${report}" skipped)"
    detail="$((checks - failures))/${checks} checks"
    (( skips > 0 )) && detail="${detail}, ${skips} skipped"

    if (( rc == 0 && failures == 0 && checks > 0 )); then
        passed=$((passed + 1))
        caseLine "$i" "$c" PASS "${detail}" "${seconds}"
        recordCase "$c" passed "" "${seconds}" "${checks}" "${failures}" "${skips}" "${report}"
    else
        failed=$((failed + 1)); failedCases+=("$c")
        caseLine "$i" "$c" FAIL "${detail}" "${seconds}"
        while IFS= read -r row; do
            [[ -n "${row}" ]] && emit "          FAIL ${row}"
        done < <(failingRows "${report}")
        reason=""
        (( rc != 0 && failures == 0 )) && reason="exit ${rc}"
        recordCase "$c" failed "${reason}" "${seconds}" "${checks}" "${failures}" "${skips}" "${report}"
    fi
}

# ------------------------------------------------------------
# Running a smoke case
# ------------------------------------------------------------

SMOKE_BIN="${RUNNER_DIR}/smoke/bin"
# A stand-alone nan or inf (any case, optional sign): "Information" and
# "infinite" do not match
NONFINITE='(^|[^A-Za-z0-9_])-?(nan|inf)([^A-Za-z0-9_]|$)'

# smokeSkipReason <case>: why a smoke case is skipped before it runs; empty
# when it runs
smokeSkipReason()
{
    local c="$1" missing
    if [[ "${buildMode}" == lightweight ]] && needsSolids4Foam "${c}"; then
        echo "needs solids4foam (lightweight build)"; return
    fi
    missing="$(missingTools "${c}")"
    if [[ -n "${missing}" ]]; then
        echo "needs tools: ${missing}"; return
    fi
    if skipsThisVersion "${c}"; then
        echo "skips on OpenFOAM ${WM_PROJECT_VERSION}"
    fi
}

# smokeRecord <rows file> <pass|fail> <label> [reason]: one smoke check, in
# the row format of lib.sh's reports
smokeRecord()
{
    local status=passed
    [[ "$2" == fail ]] && status=failed
    printf '{"kind":"check","file":"%s","time":null,"column":"","expected":null,"tolerance":null,"actual":null,"difference":null,"status":"%s","reason":"%s"}\n' \
        "$(jsonString "$3")" "${status}" "$(jsonString "${4:-}")" >> "$1"
    echo "$( [[ "$2" == fail ]] && echo FAIL || echo PASS ) $3${4:+: $4}"
}

# latestTimeDirs: the latest numeric time directory of the case and of each
# processor directory
latestTimeDirs()
{
    local d latest
    for d in . processor*; do
        [[ -d "${d}" ]] || continue
        latest="$(timeDirs "${d}" | tail -1)"
        [[ -n "${latest}" ]] || continue
        if [[ "${d}" == . ]]; then echo "${latest}"; else echo "${d}/${latest}"; fi
    done
    return 0
}

# smokeChecks <rows file>: the five smoke checks, run in the case copy after
# its Allrun; prints the check lines, sets SMOKE_WARNINGS
smokeChecks()
{
    local rows="$1" log dir n
    local -a solverLogs=()
    for log in log.cardiacFoam*; do [[ -f "${log}" ]] && solverLogs+=("${log}"); done

    if (( ${#solverLogs[@]} == 0 )); then
        smokeRecord "${rows}" fail solver-ran "no log.cardiacFoam"
    fi

    for log in log.*; do
        [[ -f "${log}" ]] || continue
        if grep -aEq 'FOAM FATAL|FOAM aborting' "${log}"; then
            smokeRecord "${rows}" fail "log-complete ${log}" "fatal error"
        elif [[ "${log}" == log.cardiacFoam* ]] && ! grep -aq '^End' "${log}"; then
            smokeRecord "${rows}" fail "log-complete ${log}" "no End line"
        else
            smokeRecord "${rows}" pass "log-complete ${log}"
        fi
    done

    for log in "${solverLogs[@]+"${solverLogs[@]}"}"; do
        n="$(grep -ac '^Time = ' "${log}" || true)"
        if (( n > 0 )); then
            smokeRecord "${rows}" pass "advanced ${log}" "${n} time steps"
        else
            smokeRecord "${rows}" fail "advanced ${log}" "no time step"
        fi
        if grep -aiEq "${NONFINITE}" "${log}"; then
            smokeRecord "${rows}" fail "finite ${log}" "$(grep -aiEm1 "${NONFINITE}" "${log}" | cut -c1-80)"
        else
            smokeRecord "${rows}" pass "finite ${log}"
        fi
    done

    while IFS= read -r dir; do
        [[ -n "${dir}" ]] || continue
        if grep -rIliEq "${NONFINITE}" "${dir}" 2> /dev/null; then
            smokeRecord "${rows}" fail "finite ${dir}" \
                "nan or inf in $(grep -rIliE "${NONFINITE}" "${dir}" | head -1)"
        else
            smokeRecord "${rows}" pass "finite ${dir}"
        fi
    done < <(latestTimeDirs)

    SMOKE_WARNINGS="$(cat log.* 2> /dev/null | grep -ac 'FOAM Warning' || true)"
}

# runSmokeCase <index> <case>
runSmokeCase()
{
    local i="$1" c="$2"
    local log="${TEST_ROOT}/logs/$(logName "$c")"
    local report="${TEST_ROOT}/reports/${c//\//__}.json"
    local rows="${report}.rows"
    local rc=0 start seconds reason checks failures detail row
    local -a allrunArgs=()

    reason="$(smokeSkipReason "$c")"
    if [[ -n "${reason}" ]]; then
        skipped=$((skipped + 1))
        caseLine "$i" "$c" SKIP "${reason}"
        echo "SKIP: ${reason}" > "${log}"
        recordCase "$c" skipped "${reason}" 0 0 0 0 ""
        return 0
    fi

    copyCase "$c"
    read -r -a allrunArgs <<< "$(smokeArgs "$c")" || true
    : > "${rows}"
    start="$(date +%s)"
    (
        cd "${TEST_ROOT}/${c}" || exit 1
        PATH="${SMOKE_BIN}:${PATH}" CARDIAC_SMOKE_STEPS="${CARDIAC_SMOKE_STEPS:-5}" \
            ./Allrun ${allrunArgs[@]+"${allrunArgs[@]}"} > log.Allrun 2>&1
    ) || rc=$?
    seconds=$(( $(date +%s) - start ))

    SMOKE_WARNINGS=0
    {
        cat "${TEST_ROOT}/${c}/log.Allrun" 2> /dev/null
        echo
        echo "---- smoke checks ----"
        if (( rc == 0 )); then
            smokeRecord "${rows}" pass allrun-exit
        else
            smokeRecord "${rows}" fail allrun-exit "exit ${rc}"
        fi
        (
            cd "${TEST_ROOT}/${c}" || exit 1
            smokeChecks "${rows}"
            echo "SMOKE_WARNINGS=${SMOKE_WARNINGS}"
        )
    } > "${log}" 2>&1
    SMOKE_WARNINGS="$(sed -n 's/^SMOKE_WARNINGS=//p' "${log}" | tail -1)"
    SMOKE_WARNINGS="${SMOKE_WARNINGS:-0}"

    checks="$(grep -c . "${rows}" || true)"
    failures="$(grep -c '"status":"failed"' "${rows}" || true)"
    {
        printf '{\n  "schema_version": 2,\n  "status": "%s",\n  "checks": %s,\n  "failures": %s,\n  "skipped": 0,\n' \
            "$( (( failures == 0 )) && echo passed || echo failed)" "${checks}" "${failures}"
        printf '  "results": [%s]\n}\n' "$(paste -sd, "${rows}")"
    } > "${report}"
    rm -f "${rows}"

    detail="$((checks - failures))/${checks} checks"
    (( SMOKE_WARNINGS > 0 )) && detail="${detail}, ${SMOKE_WARNINGS} warnings"

    if (( failures == 0 )); then
        passed=$((passed + 1))
        caseLine "$i" "$c" PASS "${detail}" "${seconds}"
        recordCase "$c" passed "" "${seconds}" "${checks}" 0 0 "${report}" "${SMOKE_WARNINGS}"
    else
        failed=$((failed + 1)); failedCases+=("$c")
        caseLine "$i" "$c" FAIL "${detail}" "${seconds}"
        while IFS= read -r row; do
            [[ -n "${row}" ]] && emit "          FAIL ${row}"
        done < <(failingRows "${report}")
        recordCase "$c" failed "" "${seconds}" "${checks}" "${failures}" 0 "${report}" "${SMOKE_WARNINGS}"
    fi
}

# ------------------------------------------------------------
# Main
# ------------------------------------------------------------

rm -rf "${TEST_ROOT}"
mkdir -p "${TEST_ROOT}/logs" "${TEST_ROOT}/reports"
: > "${SUMMARY_TXT}"
CASE_ROWS="${TEST_ROOT}/.cases.jsonl"
: > "${CASE_ROWS}"

# The case scripts find the shared library by walking up from the case, so
# it travels with the copies.
cp -a "${RUNNER_DIR}" "${TEST_ROOT}/regression"

for c in "${CASES[@]+"${CASES[@]}"}"; do
    (( ${#c} > nameWidth )) && nameWidth=${#c}
done

startedAt="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
runStart="$(date +%s)"
emit "cardiacFoam tutorial tests: ${level} (${buildMode}, OpenFOAM ${WM_PROJECT_VERSION:-unknown}, ${#CASES[@]} cases)"
emit "logs and summaries: ${TEST_ROOT}"
emit ""

i=0
for c in "${CASES[@]+"${CASES[@]}"}"; do
    i=$((i + 1))
    case "${level}" in
        regression|full) runRegressionCase "$i" "$c" ;;
        smoke) runSmokeCase "$i" "$c" ;;
    esac
done

total=${#CASES[@]}
verdict=PASSED
(( failed > 0 )) && verdict=FAILED
emit ""
emit "${verdict} (${passed} passed, ${failed} failed, ${skipped} skipped of ${total} cases)"
for c in "${failedCases[@]+"${failedCases[@]}"}"; do emit "  ${c}"; done

{
    printf '{"schema_version":1,"level":"%s","build_mode":"%s","openfoam":"%s","started":"%s","duration_s":%s,\n' \
        "${level}" "${buildMode}" "$(jsonString "${WM_PROJECT_VERSION:-unknown}")" "${startedAt}" \
        "$(( $(date +%s) - runStart ))"
    printf ' "totals":{"cases":%s,"passed":%s,"failed":%s,"skipped":%s},\n' \
        "${total}" "${passed}" "${failed}" "${skipped}"
    printf ' "cases":[\n'
    paste -sd, "${CASE_ROWS}" | sed 's/},{"case"/},\n{"case"/g'
    printf ']}\n'
} > "${TEST_ROOT}/summary.json"
rm -f "${CASE_ROWS}"

(( failed == 0 ))
