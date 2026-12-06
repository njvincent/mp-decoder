#!/bin/bash
set -euo pipefail

# Memory depth test for cnot_primitive_xz.jl under the current noise convention (plans/xz_noise_hub_cnot.md):
# whether the memory, with no CNOT, shows the hub's fall of the crossings with size and its need for a buffer
# depth that grows with L (docs/implementation.md Sections 5.2.13-5.2.17). One block, T = 2d noisy rounds
# (SCHEDULE=memory, d = L), then the default 2d ideal cleanup and readout; single-qubit noise 0.1p and q = p, as
# in the hub's rounds without a CNOT. The depths are the hub tests': the default Z = ceil(log_1.5 L) and, for each
# slope a in DEPTH_SLOPES (default 0.5 0.75), Z = max(ceil(log_1.5 L), ceil(a L)):
#   default:  Z = 4, 5, 6, 7, 8, 9, 10 at L = 5, 7, 9, 13, 19, 27, 39;
#   a = 0.5:  Z = 4, 5, 6, 7, 10, 14, 20;
#   a = 0.75: Z = 4, 6, 7, 10, 15, 21, 30.
# A depth that two rules share at one size is submitted once (16 depths over L = 5-39).
#
# For each size in L_LIST (default 5 7 9 13 19 27 39) and each depth it submits
# jobs/cnot_primitive_xz_memory_full_scan.sh with ZVAL = Z, T_MULTIPLES (default 2, T = 2d) and a fixed
# TOTAL_TRIALS per point (default 2 x 10^4, as the hub depth tests), one Slurm array per (L, Z) with NREPEATS
# (default 1) tasks per point. Results go to results/cnot_primitive_xz/p_2q/memory_depth/T<c>d/; the file names
# carry _Z<depth> and _T<rounds>. Jobs and logs are named cnot_primitive_xz_memory_depth_test (SBATCH_JOB_NAME,
# SBATCH_OUTPUT, SBATCH_ERROR, SBATCH_TIMELIMIT override the memory full-scan script's #SBATCH lines).
#
# Grid: 1.8-3.4% in 0.1% steps (17 values) at every size and depth. A local probe (8 threads, 160-3000 trials
# per point) put the crossings near 3.0-3.1% at 5/9 and 9/13 (T = d) and below 3% at 19/27 and 27/39 (T = 2d),
# lower at the default depth than at Z = ceil(L / 2).
#
# Task size: 4 CPUs for L <= 27, 16 above (THREADS_PER_TASK overrides). RCC cost per trial at the default depth
# and T = 2d, estimated from the probe (p = 3%) times the hub's RCC/local ratio (1.75): 0.03, 0.10, 0.33 and
# 1.2 CPU-s at L = 13, 19, 27, 39, and about Z / Z_default times that at a deeper depth. Limits: three times
# that estimate for the task's trials, threads and T, at least 1 h, at most 36 h. By default 272 tasks and
# about 900 CPU-h, three quarters at L = 39 (about 1.3 h per task at a = 0.75).
#
# Submit from projects/mp-decoder:
#   bash jobs/cnot_primitive_xz_memory_depth_test.sh
#   DEPTH_SLOPES=0.5 L_LIST="27 39" bash jobs/cnot_primitive_xz_memory_depth_test.sh
#   MAX_CONCURRENT=100 bash jobs/cnot_primitive_xz_memory_depth_test.sh
# MAX_CONCURRENT (default 30) applies to each array. Other sizes need SBATCH_TIMELIMIT.

TEST_L_LIST=${L_LIST:-"5 7 9 13 19 27 39"}
SLOPES=${DEPTH_SLOPES:-"0.5 0.75"}
DEFAULT_P="0.018 0.019 0.020 0.021 0.022 0.023 0.024 0.025 0.026 0.027 0.028 0.029 0.030 0.031 0.032 0.033 0.034"
P_VALUES=${P_LIST:-${DEFAULT_P}}
T_LIST=${T_MULTIPLES:-2}                  # T = c d
TOTAL_TRIALS=${TOTAL_TRIALS:-20000}       # per point, summed over its NREPEATS tasks
REPS=${NREPEATS:-1}
for a in ${SLOPES//,/ }; do
    [[ "${a}" =~ ^[0-9]+([.][0-9]+)?$ ]] || { echo "DEPTH_SLOPES entries must be positive numbers; got '${a}'." >&2; exit 1; }
done
for c in ${T_LIST//,/ }; do
    [[ "${c}" =~ ^[1-9][0-9]*$ ]] || { echo "T_MULTIPLES entries must be positive integers; got '${c}'." >&2; exit 1; }
done
[[ "${REPS}" =~ ^[1-9][0-9]*$ ]] || { echo "NREPEATS must be a positive integer." >&2; exit 1; }
T_MAX=$(printf '%s\n' ${T_LIST//,/ } | sort -n | tail -1)

export SBATCH_JOB_NAME=cnot_primitive_xz_memory_depth_test
export SBATCH_OUTPUT="logs/cnot_primitive_xz_memory_depth_test_%A_%a.out"
export SBATCH_ERROR="logs/cnot_primitive_xz_memory_depth_test_%A_%a.err"

ceil_depth() {   # ceil(log_1.5 L)
    awk -v L="$1" 'BEGIN { x = log(L) / log(1.5); z = int(x); if (z < x) z++; print z }'
}

linear_depth() {   # max(ceil(log_1.5 L), ceil(a L))
    awk -v L="$1" -v a="$2" -v z0="$(ceil_depth "$1")" \
        'BEGIN { x = a * L; z = int(x); if (z < x - 1e-9) z++; print (z > z0 ? z : z0) }'
}

for L in ${TEST_L_LIST//,/ }; do
    case "${L}" in    # estimated RCC CPU-s per trial at the default depth and T = 2d
        5)  cpu_s=0.0015 ;;
        7)  cpu_s=0.004 ;;
        9)  cpu_s=0.009 ;;
        13) cpu_s=0.03 ;;
        19) cpu_s=0.10 ;;
        27) cpu_s=0.33 ;;
        39) cpu_s=1.2 ;;
        *)  cpu_s="" ;;
    esac
    [[ -n "${cpu_s}" || -n "${SBATCH_TIMELIMIT:-}" ]] ||
        { echo "L = ${L} has no cost estimate; set SBATCH_TIMELIMIT." >&2; exit 1; }
    if (( L <= 27 )); then threads=${THREADS_PER_TASK:-4}; else threads=${THREADS_PER_TASK:-16}; fi
    max_trials=$(( (TOTAL_TRIALS + REPS - 1) / REPS ))
    z_default=$(ceil_depth "${L}")
    depths="${z_default}"
    for a in ${SLOPES//,/ }; do
        z=$(linear_depth "${L}" "${a}")
        [[ " ${depths} " == *" ${z} "* ]] || depths+=" ${z}"
    done
    for z in ${depths}; do
        if [[ -n "${SBATCH_TIMELIMIT:-}" ]]; then
            limit=${SBATCH_TIMELIMIT}
        else
            limit=$(awk -v s="${cpu_s}" -v n="${max_trials}" -v t="${threads}" -v z="${z}" -v z0="${z_default}" -v c="${T_MAX}" \
                'BEGIN { x = 3 * s * (z / z0) * (c / 2) * n / t / 3600; k = int(x); if (k < x) k++;
                         if (k < 1) k = 1; if (k > 36) k = 36; printf "%02d:00:00", k }')
        fi
        echo "L = ${L}: ZVAL = ${z} (default ${z_default})"
        ZVAL="${z}" L_LIST="${L}" P_LIST="${P_VALUES}" T_MULTIPLES="${T_LIST}" NREPEATS="${REPS}" TOTAL_TRIALS="${TOTAL_TRIALS}" \
        THREADS_PER_TASK="${threads}" SBATCH_TIMELIMIT="${limit}" \
        OUTPUT_DIR="${OUTPUT_DIR:-results/cnot_primitive_xz/p_2q/memory_depth}" \
            bash "$(dirname "$0")/cnot_primitive_xz_memory_full_scan.sh"
    done
done
