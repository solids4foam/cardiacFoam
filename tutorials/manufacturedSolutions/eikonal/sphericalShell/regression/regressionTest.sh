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

# The eikonal sealed-shell solution with the case defaults (hex cubed sphere,
# N = 12), run in parallel on four ranks (scotch); the verifier writes
# postProcessing/3D_hex_12_cells.dat, whose summary values and error norms are
# compared against the reference.
regression_init "Eikonal sealed-shell manufactured-solution regression test" \
    regression/sphericalShell.reference "$@"

regression_run_or_fail parallel

REGRESSION_SUMMARY_FILE="$(regression_find_output \
    'Eikonal sealed-shell manufactured solution error summary' 'postProcessing/*_cells.dat')" \
    || REGRESSION_SUMMARY_FILE=""
regression_require_output "eikonal sealed-shell manufactured error summary" \
    "${REGRESSION_SUMMARY_FILE}" '# field L1 L2 Linf'

regression_compare || true

# Keep the parallel Picard outputs available for --check-only. Run Newton
# in a clean copy so the test never changes the user's PETSc options.
if (( ! REGRESSION_CHECK_ONLY )); then
    newtonDir="$(mktemp -d)"
    regression_add_exit_hook 'rm -rf "${newtonDir}"'
    mkdir "${newtonDir}"/{0,constant,system}
    cp 0/activationTime "${newtonDir}/0/"
    cp Allrun "${newtonDir}/"
    cp constant/{electroProperties.noECG,myocardiumProperties,physicsProperties} "${newtonDir}/constant/"
    cp system/{blockMeshDict,controlDict,fvSchemes,fvSolution} "${newtonDir}/system/"
    cd "${newtonDir}"
    echo 'eikonalNewtonPicardIterations 2;' >> constant/myocardiumProperties
    echo '-snes_view' > system/petscOptions.eikonal

    echo "Newton, serial, two initial Picard sweeps"
    if ./Allrun -nonlinearSolver newton > log.Allrun 2>&1 && regression_check_solver_logs; then
        if grep -Eq '^eikonalSnes: reason [1-9][0-9]*,' log.cardiacFoam; then
            regression_record pass "Newton converged"
        else
            regression_fail "Newton did not converge"
        fi
        # N = 12 has 2916 cells. The first tolerances line is for SNES.
        atol="$(awk -F 'absolute=' '/tolerances: relative=/ {print $2+0; exit}' log.cardiacFoam)"
        regression_check "Newton absolute tolerance" "${atol}" 5.4e-10 1e-15 || true
        regression_compare "${REGRESSION_CASE_DIR}/${REGRESSION_REF_FILE}" || true

        # Manufactured pins already suppress first arrival. Reuse the mesh
        # without the verifier, giving adjacent cells unequal seed times.
        foamDictionary constant/myocardiumProperties -entry verificationModel -remove
        rest="$(awk 'BEGIN {for (i=2; i<2916; ++i) printf "-1 "}')"
        foamDictionary 0/activationTime -entry internalField \
            -set "nonuniform List<scalar> 2916 (0 10 ${rest})" > /dev/null 2>&1
        if cardiacFoam > log.seeds 2>&1 \
            && regression_check_solver_logs log.seeds \
            && grep -Eq '^eikonalSnes: reason [1-9][0-9]*,' log.seeds \
            && grep -q '^Activation seeds: 2 cells, 2 held,' log.seeds; then
            regression_record pass "Newton holds both seeds through the Picard sweeps"
        else
            regression_log_tail seeds log.seeds 40
            regression_fail "Newton with unequal seed times"
        fi
    elif grep -q 'newton needs cardiacFoam built with PETSc' log.cardiacFoam; then
        regression_record skip "Newton" "cardiacFoam built without PETSc"
    else
        regression_dump_logs
        regression_fail "Newton run failed"
    fi
    cd "${REGRESSION_CASE_DIR}"
fi
regression_finish
