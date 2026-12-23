#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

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

# The two helpers this script uses, in the library's names
regressionDumpLog() { regression_log_tail "$(basename "$1")" "$1" "${2:-30}"; }
checkSolverLogs() { regression_check_solver_logs "$@"; }

# OpenFOAM run functions; also restore DYLD_LIBRARY_PATH on macOS, where
# System Integrity Protection clears it for child shells. RunFunctions
# reads unset variables, so relax 'set -u' while sourcing it.
set +u
. "${WM_PROJECT_DIR:?}/bin/tools/RunFunctions"
set -u

# ============================================================
# Configuration checks
#
# Runs every check listed in ./checks: a short cardiacFoam run of one
# dictionary configuration on a small base case. A "pass" check must run to
# completion and write exactly the files listed in
# regression/manifests/<name>; a "fail:<text>" check must stop with a FOAM
# FATAL error whose message contains <text>, in cardiacFoam or in the case
# preparation (Allprepare). Then ./comparisons checks that
# options change (or leave unchanged) the results they should.
#
# Usage: regression/regressionTest.sh [--update-manifests] [--report PATH] [check ...]
#
#   check               run only the named checks (default: all)
#   --update-manifests  rewrite the manifests of the passing checks that ran
#   --report PATH       write every check and comparison as JSON (lib.sh)
#
# Each check and each comparison is one check of tutorials/regression/lib.sh:
# it prints PASS, FAIL or SKIP with its name, and the run ends with the
# library's verdict line.
# ============================================================

caseDir="$(cd "${BASH_SOURCE[0]%/*}/.." && pwd)"
manifestDir="${caseDir}/regression/manifests"
runRoot="${caseDir}/runs"

updateManifests=0
selected=()
reportArgs=()
while (( $# > 0 )); do
    case "$1" in
        --update-manifests) updateManifests=1 ;;
        --report)
            (( $# >= 2 )) || { echo "--report requires a path" >&2; exit 2; }
            reportArgs=(--report "$2"); shift ;;
        -h|--help)
            sed -n '/^# Usage:/,/^# ====/p' "${BASH_SOURCE[0]}" | sed '$d; s/^# \{0,1\}//'
            exit 0
            ;;
        -*) echo "Unknown option: $1"; exit 2 ;;
        *) selected+=("$1") ;;
    esac
    shift
done

# Files a run wrote, relative to the run directory: every time directory
# except the initial one, postProcessing/, and constant/*.withDefaultValues
writtenFiles()
{
    (
        cd "$1"
        {
            find . -mindepth 1 -maxdepth 1 -type d -name '[0-9]*' ! -name 0 \
                -exec find {} -type f \; 2>/dev/null
            [[ -d postProcessing ]] && find postProcessing -type f
            find constant -maxdepth 2 -name '*.withDefaultValues' -type f
        } | sed 's|^\./||' | LC_ALL=C sort
    )
}

# True when no checks were named on the command line, or <name> was
isSelected()
{
    local s
    (( ${#selected[@]} == 0 )) && return 0
    for s in "${selected[@]}"; do
        [[ "${s}" == "$1" ]] && return 0
    done
    return 1
}

# Apply the edits to the dictionaries in constant/ after the case
# preparation, so that a preparation step such as buildLeadFields sees the
# variant's own dictionaries: "<file>:<path>=<value>" sets an entry of
# constant/<file>, "<file>:<path>!" removes it and "<file>!" removes
# constant/<file>. The run options "np=N", "post=<script>", "skip=<version>",
# "needs=solids4foam" and "needs=cuda" are handled by runCheck and skipped
# here. An edit
# that names a file that does not exist, or that foamDictionary cannot
# apply, returns 1.
applyEdits()
{
    local edit file entry value
    for edit in "$@"; do
        if [[ "${edit}" == np=* || "${edit}" == post=* \
            || "${edit}" == skip=* || "${edit}" == needs=* ]]; then
            continue
        fi

        if [[ "${edit}" == *:* ]]; then
            file="${edit%%:*}"
            entry="${edit#*:}"
        elif [[ "${edit}" == *'!' ]]; then
            file="${edit%!}"
            entry=""
        else
            echo "edit ${edit}: not <file>:<path>=<value>, <file>:<path>!" \
                "or <file>!" >&2
            return 1
        fi

        if [[ -z "${file}" || ! -f "constant/${file}" ]]; then
            echo "edit ${edit}: constant/${file} does not exist" >&2
            return 1
        fi

        if [[ -z "${entry}" ]]; then
            rm "constant/${file}"
        elif [[ "${entry}" == *'!' ]]; then
            foamDictionary -precision 17 "constant/${file}" \
                -entry "${entry%!}" -remove > /dev/null || return 1
        elif [[ "${entry}" == *=* ]]; then
            # A value cannot hold a space in the checks file, so it is
            # written as ~, as in fail:<text>
            value="${entry#*=}"
            foamDictionary -precision 17 "constant/${file}" \
                -entry "${entry%%=*}" -set "${value//\~/ }" > /dev/null \
                || return 1
        else
            echo "edit ${edit}: not <file>:<path>=<value> or" \
                "<file>:<path>!" >&2
            return 1
        fi
    done
}

# runCheck <name> <base> <variant> <expect> [edit ...]
# True when libionicModels carries the CUDA kernels (CARDIAC_ENABLE_CUDA
# build) and nvidia-smi lists a device
cudaAvailable()
{
    local dir lib=""
    for dir in "${FOAM_USER_LIBBIN:-}" "${FOAM_MODULE_LIBBIN:-}" \
        "${FOAM_SITE_LIBBIN:-}" "${FOAM_LIBBIN:-}"; do
        if [[ -n "${dir}" && -f "${dir}/libionicModels.so" ]]; then
            lib="${dir}/libionicModels.so"
            break
        fi
    done
    [[ -n "${lib}" ]] || return 1
    nm -D --defined-only "${lib}" 2>/dev/null \
        | grep -q launchBatchedVmExtrapolantKernel || return 1
    command -v nvidia-smi > /dev/null 2>&1 || return 1
    nvidia-smi -L 2>/dev/null | grep -q '^GPU '
}

runCheck()
{
    local name="$1" base="$2" variant="$3" expect="$4"
    shift 4
    local runDir="${runRoot}/${name}"
    local rc=0
    local nProcs=1 post="" edit

    for edit in "$@"; do
        [[ "${edit}" == np=* ]] && nProcs="${edit#np=}"
        [[ "${edit}" == post=* ]] && post="${edit#post=}"
    done

    rm -rf "${runDir}"

    # needs=solids4foam: the check needs cardiacFoam built with solids4foam
    # (the lead-field conductor solve goes through its PETSc layer); skipped
    # in lightweight mode
    # needs=cuda: the check needs libionicModels built with
    # CARDIAC_ENABLE_CUDA and a visible NVIDIA device
    for edit in "$@"; do
        if [[ "${edit}" == needs=* && "${edit}" != needs=solids4foam \
            && "${edit}" != needs=cuda ]]; then
            regression_record fail "${name}" "unknown requirement ${edit}"
            return 0
        fi
        if [[ "${edit}" == needs=cuda ]] && ! cudaAvailable; then
            regression_record skip "${name}" "needs a CUDA build and device"
            return 0
        fi
        if [[ "${edit}" == needs=solids4foam \
            && "${CARDIAC_REGRESSION_BUILD_MODE:-}" == lightweight ]]; then
            regression_record skip "${name}" "needs solids4foam (lightweight build)"
            return 0
        fi
    done

    # skip=<version>[,<version>...]: known OpenFOAM version limitation
    for edit in "$@"; do
        if [[ "${edit}" == skip=* \
            && ",${edit#skip=}," == *",${WM_PROJECT_VERSION:-},"* ]]; then
            regression_record skip "${name}" "skips on OpenFOAM ${WM_PROJECT_VERSION}"
            return 0
        fi
    done

    mkdir -p "${runRoot}"
    cp -a "${caseDir}/base/${base}" "${runDir}"
    cp -a "${caseDir}/variants/${variant}/." "${runDir}/"

    (
        cd "${runDir}"
        ./Allprepare > log.Allprepare 2>&1
    ) || {
        if [[ "${expect}" == fail:* ]]; then
            # The preparation's applications write their own logs
            expectFatal "${name}" "${expect}" "${runDir}"/log.*
            return
        fi
        regression_record fail "${name}" "case preparation failed"
        regressionDumpLog "${runDir}/log.Allprepare"
        return 1
    }

    if (( nProcs > 1 )); then
        # Deterministic decomposition, so that the run is reproducible
        cat > "${runDir}/system/decomposeParDict" <<DICT
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      decomposeParDict;
}

numberOfSubdomains ${nProcs};
method          simple;
coeffs
{
    n           (${nProcs} 1 1);
}
DICT
        (
            # RunFunctions is not written for 'set -eu'
            set +eu
            cd "${runDir}"
            runApplication decomposePar > /dev/null || exit 1
            # A case's Allprepare.parallel prepares the decomposed case
            if [[ -x Allprepare.parallel ]]; then
                ./Allprepare.parallel > log.Allprepare.parallel 2>&1 || exit 5
            fi
            applyEdits "$@" > log.edits 2>&1 || exit 6
            runParallel cardiacFoam > /dev/null || exit 2
            runApplication reconstructPar > /dev/null || exit 3
            runApplication redistributeRestartState > /dev/null || exit 4
        ) || rc=$?
        if (( rc == 1 || rc == 3 || rc == 4 )); then
            regression_record fail "${name}" "decomposePar, reconstructPar or redistributeRestartState failed"
            regressionDumpLog "${runDir}/log.decomposePar"
            regressionDumpLog "${runDir}/log.reconstructPar"
            regressionDumpLog "${runDir}/log.redistributeRestartState"
            return 1
        fi
        if (( rc == 5 )); then
            regression_record fail "${name}" "Allprepare.parallel failed"
            regressionDumpLog "${runDir}/log.Allprepare.parallel"
            return 1
        fi
    else
        (
            cd "${runDir}" || exit 1
            applyEdits "$@" > log.edits 2>&1 || exit 6
            cardiacFoam > log.cardiacFoam 2>&1
        ) || rc=$?
    fi

    if (( rc == 6 )); then
        regression_record fail "${name}" "an edit could not be applied"
        regressionDumpLog "${runDir}/log.edits"
        return 1
    fi

    if [[ "${expect}" == pass ]]; then
        if (( rc != 0 )); then
            regression_record fail "${name}" "cardiacFoam exited with status ${rc}"
            regressionDumpLog "${runDir}/log.cardiacFoam"
            return 1
        fi
        local logs=(log.cardiacFoam) log
        (( nProcs > 1 )) && logs+=(log.decomposePar log.reconstructPar log.redistributeRestartState)
        # Lead fields built in the case preparation, serial and parallel
        for log in "${runDir}"/log.buildLeadFields*; do
            [[ -f "${log}" ]] && logs+=("${log##*/}")
        done

        # Post-processing utility run on the result, from post/<script>
        if [[ -n "${post}" ]]; then
            cp "${caseDir}/post/${post}" "${runDir}/Allpost"
            (cd "${runDir}" && ./Allpost > log.Allpost 2>&1) || {
                regression_record fail "${name}" "post-processing (post/${post}) failed"
                regressionDumpLog "${runDir}/log.Allpost"
                return 1
            }
            logs+=("log.${post}")
        fi
        (cd "${runDir}" && checkSolverLogs "${logs[@]}" > /dev/null) || {
            regression_record fail "${name}" "run did not complete cleanly"
            regressionDumpLog "${runDir}/log.cardiacFoam"
            return 1
        }

        local manifest="${manifestDir}/${name}"
        if (( updateManifests )); then
            mkdir -p "${manifestDir}"
            writtenFiles "${runDir}" > "${manifest}"
            regression_record pass "${name}" "manifest updated"
            return 0
        fi
        if [[ ! -f "${manifest}" ]]; then
            regression_record fail "${name}" "no manifest ${manifest#"${caseDir}"/}"
            return 1
        fi
        if ! diff -u "${manifest}" <(writtenFiles "${runDir}") \
            > "${runDir}/manifest.diff"; then
            regression_record fail "${name}" "written files differ from the manifest"
            cat "${runDir}/manifest.diff"
            return 1
        fi
        regression_record pass "${name}"
        return 0
    fi

    if (( rc == 0 )); then
        regression_record fail "${name}" "cardiacFoam succeeded, expected a fatal error"
        return 1
    fi
    expectFatal "${name}" "${expect}" "${runDir}/log.cardiacFoam"
}

# expectFatal <name> <fail:text> <log>...: one of the logs holds a FOAM
# FATAL error mentioning text
expectFatal()
{
    local name="$1" expect="$2"
    shift 2
    local text="${expect#fail:}" log
    text="${text//\~/ }"
    if ! grep -aqs 'FOAM FATAL' "$@"; then
        regression_record fail "${name}" "failed without a FOAM FATAL error"
        for log in "$@"; do regressionDumpLog "${log}"; done
        return 1
    fi
    for log in "$@"; do
        if tr -d '\000' < "${log}" \
            | sed -n '/FOAM FATAL/,$p' | grep -qF -- "${text}"; then
            regression_record pass "${name}" "fails as expected, mentions '${text}'"
            return 0
        fi
    done
    regression_record fail "${name}" "fatal error does not mention '${text}'"
    for log in "$@"; do regressionDumpLog "${log}"; done
    return 1
}

regression_init "Configuration checks" "" "${reportArgs[@]+"${reportArgs[@]}"}"

# runComparison <relation> <checkA> <checkB> <file>: one line of
# ./comparisons. "same" requires identical files, "differ" different ones,
# and "close:<rtol>:<atol>" requires everything both runs wrote to match
# within the tolerances (applications/scripts/cardiacCompareCases). A line
# whose checks did not both run is recorded as skipped.
runComparison()
{
    local relation="$1" nameA="$2" nameB="$3" file="$4" fileOfB="${5:-$4}"
    local label="${relation} ${nameA} ${nameB}" missing
    local fileA="${runRoot}/${nameA}/${file}" fileB="${runRoot}/${nameB}/${fileOfB}"

    for missing in "${nameA}" "${nameB}"; do
        if [[ ! -d "${runRoot}/${missing}" ]]; then
            regression_record skip "${label}" "check ${missing} did not run"
            return 0
        fi
    done

    if [[ "${relation}" == close:* ]]; then
        local rtol atol compareLog="${runRoot}/compare.${nameA}.${nameB}.log"
        IFS=: read -r _ rtol atol <<< "${relation}"
        # A parallel run records "../constant" as the location of its
        # *.withDefaultValues, so leave those out. The <model>State restart
        # files are compared: redistributeRestartState gathers them after
        # reconstructPar, so serial and parallel runs both have them.
        if "${compareTool}" --rtol "${rtol}" --atol "${atol:-0}" \
            --exclude system --exclude '*.withDefaultValues' \
            --exclude manifest.diff "${fileA}" "${fileB}" \
            > "${compareLog}" 2>&1
        then
            regression_record pass "${label}" "match within rtol ${rtol}, atol ${atol:-0}"
        else
            regression_record fail "${label}" "differ beyond rtol ${rtol}, atol ${atol:-0}"
            grep -v '^$' "${compareLog}" | head -20
        fi
    elif [[ ! -f "${fileA}" || ! -f "${fileB}" ]]; then
        regression_record fail "${label}" "${file} missing"
    elif cmp -s "${fileA}" "${fileB}"; then
        if [[ "${relation}" == same ]]; then
            regression_record pass "${label}" "same ${file}"
        else
            regression_record fail "${label}" "same ${file}, expected a difference"
        fi
    elif [[ "${relation}" == differ ]]; then
        regression_record pass "${label}" "different ${file}"
    else
        regression_record fail "${label}" "different ${file}, expected the same"
    fi
}

selectedChecks=0
while IFS=$' \t' read -r name base variant expect edits; do
    [[ -z "${name}" || "${name}" == \#* ]] && continue

    isSelected "${name}" || continue

    selectedChecks=$((selectedChecks + 1))
    IFS=' ' read -r -a editList <<< "${edits:-}"
    runCheck "${name}" "${base}" "${variant}" "${expect}" \
        "${editList[@]+"${editList[@]}"}" || true
done < "${caseDir}/checks"

if (( selectedChecks == 0 )); then
    echo "no check matched: $(printf '%s ' "${selected[@]+"${selected[@]}"}")" >&2
    exit 2
fi

compareTool="${caseDir}"
until [[ -x "${compareTool}/applications/scripts/cardiacCompareCases" \
    || "${compareTool}" == / ]]
do
    compareTool="$(dirname "${compareTool}")"
done
compareTool="${compareTool}/applications/scripts/cardiacCompareCases"

while IFS=$' \t' read -r relation nameA nameB file fileOfB; do
    [[ -z "${relation}" || "${relation}" == \#* ]] && continue
    isSelected "${nameA}" && isSelected "${nameB}" || continue
    runComparison "${relation}" "${nameA}" "${nameB}" "${file}" "${fileOfB}"
done < "${caseDir}/comparisons"

regression_finish
