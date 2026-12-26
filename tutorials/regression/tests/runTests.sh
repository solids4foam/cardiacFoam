#!/usr/bin/env bash
# ============================================================
# Tests of the tutorial test machinery: regression/lib.sh,
# regression/runner.sh and the smoke shim. They run on small fake case
# trees and need neither OpenFOAM nor cardiacFoam.
#
# Usage: runTests.sh [test_name ...]   (default: every test_* function)
# ============================================================
set -uo pipefail

TESTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REG_DIR="$(cd "${TESTS_DIR}/.." && pwd)"
LIB="${REG_DIR}/lib.sh"

TEST_FAILURES=0

# assert_eq <expected> <actual> <message>
assert_eq()
{
    if [[ "$1" != "$2" ]]; then
        echo "    expected: $1"
        echo "    actual:   $2"
        echo "    ($3)"
        TEST_FAILURES=$((TEST_FAILURES + 1))
    fi
}

# assert_contains <file> <text> <message>
assert_contains()
{
    if ! grep -qF -- "$2" "$1" 2>/dev/null; then
        echo "    $1 does not contain: $2"
        echo "    ($3)"
        TEST_FAILURES=$((TEST_FAILURES + 1))
    fi
}

# assert_matches <file> <extended regex> <message>
assert_matches()
{
    if ! grep -qE -- "$2" "$1" 2>/dev/null; then
        echo "    $1 has no line matching: $2"
        echo "    ($3)"
        TEST_FAILURES=$((TEST_FAILURES + 1))
    fi
}

# assert_not_contains <file> <text> <message>
assert_not_contains()
{
    if grep -qF -- "$2" "$1" 2>/dev/null; then
        echo "    $1 contains: $2"
        echo "    ($3)"
        TEST_FAILURES=$((TEST_FAILURES + 1))
    fi
}

# makeLibCase <dir> <body>: a fake case whose regression script sources
# lib.sh and runs <body> (bash) after regression_init.
makeLibCase()
{
    local dir="$1" body="$2"
    mkdir -p "${dir}/regression"
    cat > "${dir}/regression/regressionTest.sh" <<EOF
#!/usr/bin/env bash
set -euo pipefail
. "\${CARDIAC_REGRESSION_LIB}"
regression_init "Fake case" "" "\$@"
${body}
regression_finish
EOF
    chmod +x "${dir}/regression/regressionTest.sh"
}

# ------------------------------------------------------------
# lib.sh
# ------------------------------------------------------------

test_record_counts()
{
    makeLibCase case '
regression_record pass a
regression_record skip b "needs gmsh"
regression_record fail c "boom"'
    local rc=0
    CARDIAC_REGRESSION_LIB="${LIB}" ./case/regression/regressionTest.sh --report "${PWD}/r.json" > out 2>&1 || rc=$?
    assert_eq 1 "${rc}" "a failed record fails the case"
    assert_contains r.json '"checks": 2' "checks counts the checks run"
    assert_contains r.json '"skipped": 1' "skipped counted apart"
    assert_contains r.json '"schema_version": 2' "report schema 2"
    assert_contains r.json '"status":"skipped","reason":"needs gmsh"' "skip row carries its reason"
    assert_contains out 'FAIL c: boom' "fail line"
    assert_contains out 'SKIP b: needs gmsh' "skip line"
}

test_zero_checks_fail()
{
    makeLibCase case ':'
    local rc=0
    CARDIAC_REGRESSION_LIB="${LIB}" ./case/regression/regressionTest.sh > out 2>&1 || rc=$?
    assert_eq 1 "${rc}" "a case with no check run fails"
    assert_contains out '0 checks run' "says why"
}

test_zero_checks_message_counts_skips_only_when_any()
{
    makeLibCase none ':'
    makeLibCase skips 'regression_record skip b "x"'
    CARDIAC_REGRESSION_LIB="${LIB}" ./none/regression/regressionTest.sh > out1 2>&1 || true
    CARDIAC_REGRESSION_LIB="${LIB}" ./skips/regression/regressionTest.sh > out2 2>&1 || true
    assert_contains out1 'FAILED (0 checks run)' "no skip count when nothing was skipped"
    assert_contains out2 'FAILED (0 checks run, 1 skipped)' "skip count when checks were skipped"
}

test_all_skipped_but_one_pass()
{
    makeLibCase case '
regression_record pass a
regression_record skip b "x"
regression_record skip c "y"'
    local rc=0
    CARDIAC_REGRESSION_LIB="${LIB}" ./case/regression/regressionTest.sh > out 2>&1 || rc=$?
    assert_eq 0 "${rc}" "skips do not fail the case"
    assert_contains out 'PASSED (1/1 checks, 2 skipped)' "verdict line"
}

# ------------------------------------------------------------
# runner.sh: regression and full levels
# ------------------------------------------------------------

RUNNER="${REG_DIR}/runner.sh"

# makeTree: an empty fake tutorials tree at ./tree with the real lib.sh
makeTree()
{
    mkdir -p tree/regression
    cp "${LIB}" tree/regression/lib.sh
}

# runRunner <level> [args...]: run the runner on ./tree; output in ./out,
# exit status in RUNNER_RC
runRunner()
{
    RUNNER_RC=0
    CARDIAC_TUTORIALS_ROOT="${PWD}/tree" CARDIAC_TEST_ROOT="${PWD}/testRoot" \
        CARDIAC_REGRESSION_LIB="${LIB}" \
        CARDIAC_REGRESSION_BUILD_MODE="${BUILD_MODE-lightweight}" \
        bash "${RUNNER}" "$@" > out 2>&1 || RUNNER_RC=$?
}

test_level_split()
{
    makeTree
    makeLibCase tree/a 'regression_record pass x'
    makeLibCase tree/b 'regression_record pass x'
    echo full > tree/b/regression/tier
    runRunner regression --list
    assert_contains out 'a' "regression lists a"
    assert_not_contains out 'b' "regression does not list b"
    runRunner full --list
    assert_contains out 'b' "full lists b"
    assert_not_contains out 'a' "full does not list a"
}

test_table_and_summary()
{
    makeTree
    makeLibCase tree/a 'regression_record pass x
regression_record pass y'
    runRunner regression
    assert_eq 0 "${RUNNER_RC}" "runner passes"
    assert_matches out '^\[ 1/1\] a +PASS +2/2 checks +[0-9]+ s$' "case line"
    assert_contains testRoot/summary.json '"passed":1' "summary totals"
    assert_contains testRoot/summary.json '"case":"a","status":"passed"' "summary case"
    assert_matches testRoot/summary.txt '^\[ 1/1\] a +PASS' "summary.txt table"
    assert_contains testRoot/summary.txt 'PASSED (1 passed, 0 failed, 0 skipped of 1 cases)' "totals line"
    assert_contains testRoot/logs/a.log 'PASS x' "per-case log"
}

test_expected_skip_reason()
{
    makeTree
    makeLibCase tree/s 'exit 77'
    touch tree/s/regression/needs-solids4foam
    runRunner regression
    assert_eq 0 "${RUNNER_RC}" "an expected skip does not fail the run"
    assert_matches out '^\[ 1/1\] s +SKIP +needs solids4foam \(lightweight build\)$' "skip reason"
    assert_contains testRoot/summary.json '"status":"skipped","reason":"needs solids4foam (lightweight build)"' "json reason"
}

test_tools_skip_reason()
{
    makeTree
    makeLibCase tree/g 'exit 77'
    echo noSuchTool_cardiacTest > tree/g/regression/needs-tools
    runRunner regression
    assert_eq 0 "${RUNNER_RC}" "a missing tool makes exit 77 expected"
    assert_matches out 'SKIP +needs tools: noSuchTool_cardiacTest$' "tools reason"
}

test_tools_installed_77_fails()
{
    makeTree
    makeLibCase tree/g 'exit 77'
    echo bash > tree/g/regression/needs-tools
    runRunner regression
    assert_eq 1 "${RUNNER_RC}" "exit 77 with every needed tool installed fails"
    assert_matches out 'g +FAIL +unexpected skip' "reason"
}

test_root_path_with_regex_characters()
{
    mkdir -p 'we[ir]d.*dir'
    (cd 'we[ir]d.*dir' && makeTree && makeLibCase tree/a 'regression_record pass x')
    RUNNER_RC=0
    CARDIAC_TUTORIALS_ROOT="${PWD}/we[ir]d.*dir/tree" CARDIAC_TEST_ROOT="${PWD}/testRoot" \
        CARDIAC_REGRESSION_LIB="${LIB}" CARDIAC_REGRESSION_BUILD_MODE=lightweight \
        bash "${RUNNER}" regression --list > out 2>&1 || RUNNER_RC=$?
    assert_eq 0 "${RUNNER_RC}" "lists"
    assert_matches out '^a$' "the case path is relative to the tree"
}

test_unexpected_77_fails()
{
    makeTree
    makeLibCase tree/u 'exit 77'
    runRunner regression
    assert_eq 1 "${RUNNER_RC}" "unexpected skip fails the run"
    assert_matches out 'u +FAIL +unexpected skip \(exit 77, no marker\)' "reason"
}

test_missing_report_is_fail()
{
    makeTree
    mkdir -p tree/m/regression
    printf '#!/usr/bin/env bash\nexit 0\n' > tree/m/regression/regressionTest.sh
    chmod +x tree/m/regression/regressionTest.sh
    runRunner regression
    assert_eq 1 "${RUNNER_RC}" "no report fails"
    assert_matches out 'm +FAIL +no report written' "reason"
}

test_failing_check_listed()
{
    makeTree
    makeLibCase tree/f 'regression_record pass a
regression_record fail c "boom"'
    runRunner regression
    assert_eq 1 "${RUNNER_RC}" "a failing case fails the run"
    assert_matches out '^\[ 1/1\] f +FAIL +1/2 checks +[0-9]+ s$' "case line"
    assert_matches out '^          FAIL c: boom$' "failing check under the case"
    assert_matches testRoot/summary.txt '^  f$' "failing case listed at the end"
    assert_contains testRoot/summary.json '"status":"failed","reason":"boom"' "check rows carried into summary.json"
}

test_skipped_checks_on_line()
{
    makeTree
    makeLibCase tree/k 'regression_record pass a
regression_record skip b "needs gmsh"'
    runRunner regression
    assert_matches out 'k +PASS +1/1 checks, 1 skipped +[0-9]+ s$' "skipped checks shown"
}

test_copy_leaves_generated_runs()
{
    makeTree
    makeLibCase tree/a '[[ -e runs/stale || -e 0.5 || -e 1e-3 ]] && regression_record fail "generated output copied" || regression_record pass clean'
    mkdir -p tree/a/runs/stale tree/a/0.5 tree/a/1e-3 tree/a/0
    runRunner regression
    assert_matches out 'a +PASS' "runs/ and time directories are not copied"
}

test_only_filter()
{
    makeTree
    makeLibCase tree/a 'regression_record pass x'
    makeLibCase tree/ab 'regression_record pass x'
    runRunner regression --only 'a$'
    assert_matches out '^\[ 1/1\] a +PASS' "only a"
    assert_not_contains out 'ab' "ab not run"
}

test_build_mode_required()
{
    makeTree
    makeLibCase tree/a 'regression_record pass x'
    BUILD_MODE='' runRunner regression
    assert_eq 2 "${RUNNER_RC}" "no build mode is a usage error"
    BUILD_MODE='' runRunner regression --list
    assert_eq 0 "${RUNNER_RC}" "--list needs no build mode"
}

# ------------------------------------------------------------
# configurationChecks reports through lib.sh
# ------------------------------------------------------------

CONFIG_SCRIPT="${REG_DIR}/../configurationChecks/regression/regressionTest.sh"

# makeConfigChecks: a fake configurationChecks case at ./cc with one check,
# "boom", whose preparation stops with a FOAM FATAL error mentioning boom,
# and a fake OpenFOAM install (an empty RunFunctions)
makeConfigChecks()
{
    mkdir -p cc/regression cc/base/b cc/variants/v foam/bin/tools
    cp "${CONFIG_SCRIPT}" cc/regression/regressionTest.sh
    : > foam/bin/tools/RunFunctions
    cat > cc/base/b/Allprepare <<'EOF'
#!/usr/bin/env bash
echo "--> FOAM FATAL ERROR: boom" > log.prepare
exit 1
EOF
    chmod +x cc/base/b/Allprepare
    printf 'boom  b  v  fail:boom\n' > cc/checks
    : > cc/comparisons
}

runConfigChecks()
{
    CONFIG_RC=0
    WM_PROJECT_DIR="${PWD}/foam" CARDIAC_REGRESSION_LIB="${LIB}" \
        CARDIAC_REGRESSION_BUILD_MODE=lightweight \
        ./cc/regression/regressionTest.sh --report "${PWD}/cc.json" "$@" > out 2>&1 || CONFIG_RC=$?
}

test_configchecks_records_checks()
{
    makeConfigChecks
    runConfigChecks
    assert_eq 0 "${CONFIG_RC}" "the expected failure passes"
    assert_contains cc.json '"checks": 1' "one check run"
    assert_contains cc.json '"file":"boom"' "row per sub-check"
    assert_contains out 'Regression test PASSED (1/1 checks)' "library verdict line"
}

test_configchecks_comparison_skip_recorded()
{
    makeConfigChecks
    printf 'same  boom  other  0/Vm\n' > cc/comparisons
    runConfigChecks
    assert_contains cc.json '"status":"skipped","reason":"check other did not run"' "comparison skip recorded"
    assert_contains out 'PASSED (1/1 checks, 1 skipped)' "skip counted apart"
}

test_configchecks_needs_skip_recorded()
{
    makeConfigChecks
    printf 'boom  b  v  fail:boom\ns4f  b  v  pass  needs=solids4foam\n' > cc/checks
    runConfigChecks
    assert_contains cc.json '"file":"s4f","time":null' "skipped check has a row"
    assert_contains cc.json '"reason":"needs solids4foam (lightweight build)"' "skip reason"
}

# ------------------------------------------------------------
# Smoke level and the cardiacFoam shim
# ------------------------------------------------------------

SHIM="${REG_DIR}/smoke/bin/cardiacFoam"

# makeStubs: ./stubs/foamDictionary and ./stubs/cardiacFoam, which record
# their arguments in ./foamDictionary.calls and ./cardiacFoam.calls
makeStubs()
{
    mkdir -p stubs
    local here="${PWD}"
    printf '#!/usr/bin/env bash\necho "$*" >> "%s/foamDictionary.calls"\n' "${here}" > stubs/foamDictionary
    printf '#!/usr/bin/env bash\necho "$*" >> "%s/cardiacFoam.calls"\n' "${here}" > stubs/cardiacFoam
    chmod +x stubs/foamDictionary stubs/cardiacFoam
}

test_shim_caps_untracked_copy()
{
    makeStubs
    mkdir -p case/system
    echo 'endTime 1;' > case/system/controlDict
    local rc=0
    (cd case && PATH="$(dirname "${SHIM}"):${PWD}/../stubs:${PATH}" \
        "${SHIM}" -parallel > ../shim.out 2> ../shim.err) || rc=$?
    assert_eq 0 "${rc}" "shim succeeds"
    assert_contains foamDictionary.calls 'system/controlDict -entry writeControl -set timeStep' "writeControl"
    assert_contains foamDictionary.calls 'system/controlDict -entry writeInterval -set 5' "writeInterval"
    assert_contains foamDictionary.calls 'system/controlDict -entry stopAt -set nextWrite' "stopAt"
    assert_contains cardiacFoam.calls '-parallel' "real solver called with the arguments"
    assert_contains shim.err 'smoke: capped at 5 time steps' "says so"
}

test_shim_caps_prepacing()
{
    makeStubs
    mkdir -p case/system case/constant/electro
    echo 'endTime 1;' > case/system/controlDict
    echo 'maxBeats 3000;' | tee case/constant/prePacingProperties > case/constant/electro/prePacingProperties
    (cd case && PATH="$(dirname "${SHIM}"):${PWD}/../stubs:${PATH}" "${SHIM}" 2> /dev/null)
    local f
    for f in constant/prePacingProperties constant/electro/prePacingProperties; do
        assert_contains foamDictionary.calls "${f} -entry tolerance -set 1e10" "${f}: any beat converges"
        assert_contains foamDictionary.calls "${f} -entry minBeats -set 1" "${f}: minBeats"
        assert_contains foamDictionary.calls "${f} -entry maxBeats -set 3" "${f}: maxBeats"
    done
}

test_shim_edits_once_per_controlDict()
{
    makeStubs
    mkdir -p case/system
    echo 'endTime 1;' > case/system/controlDict
    (cd case && export PATH="$(dirname "${SHIM}"):${PWD}/../stubs:${PATH}" \
        && "${SHIM}" && "${SHIM}") 2> /dev/null
    assert_eq 4 "$(wc -l < foamDictionary.calls | tr -d ' ')" "an unchanged controlDict is edited once"
    assert_eq 2 "$(wc -l < cardiacFoam.calls | tr -d ' ')" "the solver runs each time"
}

test_shim_refuses_tracked_controlDict()
{
    makeStubs
    mkdir -p repo/system
    echo 'endTime 1;' > repo/system/controlDict
    git -C repo init -q && git -C repo add system/controlDict
    local rc=0
    (cd repo && PATH="$(dirname "${SHIM}"):${PWD}/../stubs:${PATH}" "${SHIM}" 2> ../shim.err) || rc=$?
    assert_eq 3 "${rc}" "refuses a tracked controlDict"
    assert_eq no "$([[ -f cardiacFoam.calls ]] && echo yes || echo no)" "solver not called"
}

# startThreeRanks: three shim starts at once in ./case, as the ranks of a
# parallel run; prints 0 when every one exits 0
startThreeRanks()
{
    local shimDir r=0 p1 p2 p3
    shimDir="$(dirname "${SHIM}")"
    cd case || return 1
    export PATH="${shimDir}:${PWD}/../stubs:${PATH}"
    "${SHIM}" -parallel 2> ../e1 &
    p1=$!
    "${SHIM}" -parallel 2> ../e2 &
    p2=$!
    "${SHIM}" -parallel 2> ../e3 &
    p3=$!
    wait "${p1}" || r=1
    wait "${p2}" || r=1
    wait "${p3}" || r=1
    echo "${r}"
}

test_shim_parallel_ranks_wait()
{
    makeStubs
    # a slow foamDictionary keeps the lock held while the other ranks arrive
    printf '#!/usr/bin/env bash\nsleep 0.3\necho "$*" >> "%s/foamDictionary.calls"\n' "${PWD}" > stubs/foamDictionary
    mkdir -p case/system
    echo 'endTime 1;' > case/system/controlDict
    local rcs
    rcs="$(startThreeRanks)"
    assert_eq 0 "${rcs}" "every rank reaches the solver"
    assert_eq 3 "$(wc -l < cardiacFoam.calls | tr -d ' ')" "three solver starts"
    assert_eq 4 "$(wc -l < foamDictionary.calls | tr -d ' ')" "the controlDict is capped once"
    assert_eq "" "$(grep -hiv 'smoke: capped' e1 e2 e3)" "no rank reports an error"
}

test_shim_forces_ascii_fields()
{
    makeStubs
    mkdir -p case/system
    echo 'endTime 1;' > case/system/controlDict
    (cd case && PATH="$(dirname "${SHIM}"):${PWD}/../stubs:${PATH}" "${SHIM}" 2> /dev/null)
    assert_contains foamDictionary.calls 'system/controlDict -entry writeFormat -set ascii' \
        "fields written as text, so the finite check can read them"
}

test_runner_nothing_selected_fails()
{
    makeTree
    makeLibCase tree/a 'regression_record pass x'
    runRunner regression --only 'zzz'
    assert_eq 2 "${RUNNER_RC}" "a selection that matches nothing is an error"
    assert_contains out 'no case selected' "says so"
    runRunner regression --only 'a('
    assert_eq 2 "${RUNNER_RC}" "an invalid pattern is an error"
    assert_contains out 'invalid --only pattern' "says so"
}

# makeSmokeCase <dir> <Allrun body>
makeSmokeCase()
{
    mkdir -p "$1"
    printf '#!/usr/bin/env bash\ncd "${0%%/*}" || exit 1\n%s\n' "$2" > "$1/Allrun"
    chmod +x "$1/Allrun"
}

GOOD_LOG='printf "Time = 1\\nTime = 2\\nEnd\\n" > log.cardiacFoam'

test_smoke_passes_clean_case()
{
    makeTree
    makeSmokeCase tree/a "${GOOD_LOG}"
    runRunner smoke
    assert_eq 0 "${RUNNER_RC}" "clean case passes"
    assert_matches out '^\[ 1/1\] a +PASS +[0-9]+/[0-9]+ checks +[0-9]+ s$' "case line"
    assert_contains testRoot/summary.json '"level":"smoke"' "summary level"
}

test_smoke_allrun_exit()
{
    makeTree
    makeSmokeCase tree/a "${GOOD_LOG}; exit 4"
    runRunner smoke
    assert_eq 1 "${RUNNER_RC}" "Allrun failure fails"
    assert_matches out '^          FAIL allrun-exit: exit 4$' "reason"
}

test_smoke_needs_solver_log()
{
    makeTree
    makeSmokeCase tree/a 'echo nothing'
    runRunner smoke
    assert_matches out 'FAIL solver-ran: no log.cardiacFoam' "a case that never ran the solver fails"
}

test_smoke_multiple_solver_logs()
{
    makeTree
    makeSmokeCase tree/a "${GOOD_LOG}; printf 'End\\n' > log.cardiacFoam.prepace"
    runRunner smoke
    assert_eq 1 "${RUNNER_RC}" "a solver log without steps fails"
    assert_matches out 'FAIL advanced log.cardiacFoam.prepace' "names the log"
}

test_smoke_fatal_in_any_log()
{
    makeTree
    makeSmokeCase tree/a "${GOOD_LOG}; echo 'FOAM FATAL ERROR' > log.decomposePar"
    runRunner smoke
    assert_matches out 'FAIL log-complete log.decomposePar' "fatal in a utility log fails"
}

test_nan_token_only()
{
    makeTree
    makeSmokeCase tree/ok "${GOOD_LOG}; echo 'Information infinite' >> log.cardiacFoam"
    makeSmokeCase tree/bad "${GOOD_LOG}; echo 'Courant max: nan' >> log.cardiacFoam"
    runRunner smoke
    assert_matches out 'ok +PASS' "Information/infinite are not Inf"
    assert_matches out 'FAIL finite log.cardiacFoam' "nan token fails"
}

test_nan_in_latest_fields()
{
    makeTree
    makeSmokeCase tree/a "${GOOD_LOG}; mkdir -p 0.1 0.2; echo 'internalField uniform 1;' > 0.1/Vm; echo 'internalField uniform -nan;' > 0.2/Vm"
    runRunner smoke
    assert_matches out 'FAIL finite 0.2' "nan in the latest time directory fails"
}

test_warnings_counted_not_failing()
{
    makeTree
    makeSmokeCase tree/a "${GOOD_LOG}; printf -- '--> FOAM Warning : x\\n--> FOAM Warning : y\\n' >> log.cardiacFoam"
    runRunner smoke
    assert_matches out 'a +PASS +[0-9]+/[0-9]+ checks, 2 warnings' "warnings counted"
    assert_contains testRoot/summary.json '"warnings":2' "in the summary"
}

test_smoke_marker_skip()
{
    makeTree
    makeSmokeCase tree/s "${GOOD_LOG}"
    mkdir -p tree/s/regression && touch tree/s/regression/needs-solids4foam
    runRunner smoke
    assert_matches out 's +SKIP +needs solids4foam \(lightweight build\)$' "marker honoured"
}

test_no_smoke_excluded()
{
    makeTree
    makeSmokeCase tree/a "${GOOD_LOG}"
    makeSmokeCase tree/c "${GOOD_LOG}"
    mkdir -p tree/c/regression && echo 'runs its own regression' > tree/c/regression/no-smoke
    runRunner smoke --list
    assert_matches out '^a$' "a listed"
    assert_matches out '^c +\(not in Alltest: runs its own regression\)$' "c noted, not run"
    runRunner smoke
    assert_matches out '^\[ 1/1\] a ' "only a runs"
}

test_smoke_args_passed_to_allrun()
{
    makeTree
    makeSmokeCase tree/a '[[ "$1" == lbbb ]] || exit 1; echo "$@" > args; '"${GOOD_LOG}"
    mkdir -p tree/a/regression && printf 'lbbb\n# rbbb is the other variant\n' > tree/a/regression/smoke-args
    runRunner smoke
    assert_eq 0 "${RUNNER_RC}" "the case runs with its smoke arguments"
    assert_contains testRoot/a/args 'lbbb' "Allrun received the first line of smoke-args"
    assert_not_contains testRoot/a/args 'rbbb' "only the first line is used"
}

test_smoke_relative_test_root()
{
    makeTree
    makeSmokeCase tree/a "${GOOD_LOG}"
    makeSmokeCase tree/b "${GOOD_LOG}"
    RUNNER_RC=0
    CARDIAC_TUTORIALS_ROOT="${PWD}/tree" CARDIAC_TEST_ROOT=testRoot \
        CARDIAC_REGRESSION_LIB="${LIB}" CARDIAC_REGRESSION_BUILD_MODE=lightweight \
        bash "${RUNNER}" smoke > out 2>&1 || RUNNER_RC=$?
    assert_eq 0 "${RUNNER_RC}" "both cases pass with a relative test root"
    assert_matches out '^\[ 2/2\] b +PASS' "the second case runs from the right place"
}

test_summary_json_valid_with_control_characters()
{
    makeTree
    makeSmokeCase tree/a "${GOOD_LOG}; printf 'Courant nan\\r\\001x\\n' >> log.cardiacFoam"
    runRunner smoke
    assert_eq 1 "${RUNNER_RC}" "nan fails the case"
    local ok=0
    python3 -c 'import json,sys; json.load(open(sys.argv[1]))' testRoot/summary.json 2> json.err || ok=$?
    assert_eq 0 "${ok}" "summary.json parses: $(cat json.err)"
}

test_smoke_shim_on_path()
{
    makeTree
    makeSmokeCase tree/a 'command -v cardiacFoam > where; '"${GOOD_LOG}"
    runRunner smoke
    assert_contains testRoot/a/where 'smoke/bin/cardiacFoam' "the shim is first on PATH"
}

# ------------------------------------------------------------
# Driver
# ------------------------------------------------------------

mapfile_tests()
{
    if (( $# > 0 )); then
        printf '%s\n' "$@"
    else
        declare -F | awk '{print $3}' | grep '^test_'
    fi
}

failed=0
total=0
while IFS= read -r t; do
    total=$((total + 1))
    work="$(mktemp -d "${TMPDIR:-/tmp}/cardiacRegressionTest.XXXXXX")"
    TEST_FAILURES=0
    ( cd "${work}" && "${t}"; exit "${TEST_FAILURES}" ) > "${work}.out" 2>&1
    rc=$?
    if (( rc == 0 )); then
        echo "ok      ${t}"
    else
        echo "not ok  ${t}"
        sed 's/^/  /' "${work}.out"
        failed=$((failed + 1))
    fi
    [[ -n "${KEEP_TEST_DIRS:-}" ]] || rm -rf "${work}" "${work}.out"; [[ -n "${KEEP_TEST_DIRS:-}" ]] && echo "    kept ${work}"
done < <(mapfile_tests "$@")

echo "${total} tests, ${failed} failed"
(( failed == 0 ))
