#!/bin/bash
set -euo pipefail

# Coarse test of a buffer depth that grows linearly with L, for the hub crossings of cnot_primitive_xz.jl
# (plans/xz_noise_hub_cnot.md, Stage 2). At Z = ceil(c log_1.5 L) no fixed c makes the crossings level, and
# the best depth grows roughly as L / 2 (docs/implementation.md Section 5.2.14). Taking that test's depths
# Z = 10, 15, 17 at L = 13, 19, 27 (about 0.75 L) gives target crossings of 2.09, 2.16 and 2.10% at 7/13,
# 13/19 and 19/27, against 2.20, 2.02 and 1.79% at the default depth. This test runs, for each slope a in
# DEPTH_SLOPES (default 0.5 0.75), Z = max(ceil(log_1.5 L), ceil(a L)), never shallower than the default:
#   a = 0.5:  Z = 4, 5, 6, 7, 10, 14, 20 at L = 5, 7, 9, 13, 19, 27, 39;
#   a = 0.75: Z = 4, 6, 7, 10, 15, 21, 30.
# A depth that the buffer-depth test already ran on this grid (Z = ceil(c log_1.5 L) with c = 1, 1.5, 2, 3,
# L <= 27; results/cnot_primitive_xz/p_2q/hub_buffer_depth/ and the default depth's data) is skipped, so by
# default a = 0.5 runs L = 19, 27 and a = 0.75 runs L = 7, 9, 27. With P_LIST set nothing is skipped. A
# depth that two slopes share at one size is submitted once.
#
# For each size in L_LIST (default 5 7 9 13 19 27; L = 39 runs if listed) and each a it submits
# jobs/cnot_primitive_xz_hub_full_scan.sh with ZVAL = Z, k = 5, N = L and a fixed TOTAL_TRIALS per point
# (default 2 x 10^4, STOP_MODE=trials), one Slurm array per (L, a). Everything else (noise convention
# p = p2 = q, decoder, schedule, 2L cleanup, frame snapshots) is the full scan's; the 2L cleanup is at least
# 2.3 Z here. Results go to results/cnot_primitive_xz/p_2q/hub_linear_depth/k_5/NL/; the file names carry
# _Z<depth>. Jobs and logs are named cnot_primitive_xz_hub_linear_depth_test (SBATCH_JOB_NAME,
# SBATCH_OUTPUT, SBATCH_ERROR, SBATCH_TIMELIMIT override the full-scan script's #SBATCH lines).
#
# Grid: the buffer-depth test's, the same 12 values at every size: 1.76, 1.86, 1.96, 2.06, 2.14%, and
# 2.26-2.86% in 0.1% steps.
#
# Task size and limits as the buffer-depth test: 16 CPUs per task; 1 task per point for L <= 19, 2 of 10^4
# trials at L = 27, 4 of 5000 at L = 39; a trial costs about Z / Z_default times the default depth's; limits
# of twice the RCC default-depth median scaled by Z / Z_default and the trials and threads per task, at
# least 1 h, at most 36 h. By default 84 tasks and about 2,900 CPU-h, over 90% at L = 27 (about 2.8 h per task at
# a = 0.5, 4.1 h at a = 0.75). L = 39 adds 48 tasks per slope: about 6,200 CPU-h at a = 0.5 (8 h per task)
# and 9,300 CPU-h at a = 0.75 (12 h per task). NREPEATS, THREADS_PER_TASK, SBATCH_TIMELIMIT and
# TOTAL_TRIALS override.
#
# Submit from projects/mp-decoder:
#   bash jobs/cnot_primitive_xz_hub_linear_depth_test.sh
#   DEPTH_SLOPES=0.75 L_LIST=39 bash jobs/cnot_primitive_xz_hub_linear_depth_test.sh
#   MAX_CONCURRENT=100 bash jobs/cnot_primitive_xz_hub_linear_depth_test.sh
# MAX_CONCURRENT (default 30) applies to each array. Other sizes need NREPEATS and SBATCH_TIMELIMIT; another
# gap needs P_LIST (used at every size).

GAP=${GAP_ROUNDS:-5}
TEST_L_LIST=${L_LIST:-"5 7 9 13 19 27"}
SLOPES=${DEPTH_SLOPES:-"0.5 0.75"}
DEFAULT_P="0.0176 0.0186 0.0196 0.0206 0.0214 0.0226 0.0236 0.0246 0.0256 0.0266 0.0276 0.0286"
TOTAL_TRIALS=${TOTAL_TRIALS:-20000}       # per point, summed over its NREPEATS tasks
THREADS=${THREADS_PER_TASK:-16}
[[ "${GAP}" == 5 || -n "${P_LIST:-}" ]] ||
    { echo "The default grid is for k = 5; set P_LIST for GAP_ROUNDS=${GAP}." >&2; exit 1; }
for a in ${SLOPES//,/ }; do
    [[ "${a}" =~ ^[0-9]+([.][0-9]+)?$ ]] || { echo "DEPTH_SLOPES entries must be positive numbers; got '${a}'." >&2; exit 1; }
done

export SBATCH_JOB_NAME=cnot_primitive_xz_hub_linear_depth_test
export SBATCH_OUTPUT="logs/cnot_primitive_xz_hub_linear_depth_test_%A_%a.out"
export SBATCH_ERROR="logs/cnot_primitive_xz_hub_linear_depth_test_%A_%a.err"

ceil_depth() {   # ceil(c log_1.5 L)
    awk -v L="$1" -v c="$2" 'BEGIN { x = c * log(L) / log(1.5); z = int(x); if (z < x) z++; print z }'
}

linear_depth() {   # max(ceil(log_1.5 L), ceil(a L))
    awk -v L="$1" -v a="$2" -v z0="$(ceil_depth "$1" 1)" \
        'BEGIN { x = a * L; z = int(x); if (z < x - 1e-9) z++; print (z > z0 ? z : z0) }'
}

measured_factor() {   # the buffer-depth test's c whose depth at L <= 27 is Z ($2), if any
    local c
    (( $1 <= 27 )) || return 0
    for c in 1 1.5 2 3; do
        if (( $(ceil_depth "$1" "${c}") == $2 )); then echo "${c}"; return 0; fi
    done
}

submitted=" "
for L in ${TEST_L_LIST//,/ }; do
    case "${L}" in    # default tasks per point, and RCC hours per 10^4 trials on 16 CPUs at the default depth
        5)  reps=1; hours_per_1e4=0.002 ;;
        7)  reps=1; hours_per_1e4=0.007 ;;
        9)  reps=1; hours_per_1e4=0.02 ;;
        13) reps=1; hours_per_1e4=0.091 ;;
        19) reps=1; hours_per_1e4=0.43 ;;
        27) reps=2; hours_per_1e4=1.77 ;;
        39) reps=4; hours_per_1e4=8.04 ;;
        *)  reps=""; hours_per_1e4="" ;;
    esac
    reps=${NREPEATS:-${reps}}
    [[ -n "${reps}" && ( -n "${hours_per_1e4}" || -n "${SBATCH_TIMELIMIT:-}" ) ]] ||
        { echo "L = ${L} has no default task size; set NREPEATS and SBATCH_TIMELIMIT." >&2; exit 1; }
    p_list=${P_LIST:-${DEFAULT_P}}
    max_trials=$(( (TOTAL_TRIALS + reps - 1) / reps ))
    z_default=$(ceil_depth "${L}" 1)
    for a in ${SLOPES//,/ }; do
        z=$(linear_depth "${L}" "${a}")
        c=$(measured_factor "${L}" "${z}")
        if [[ -z "${P_LIST:-}" && -n "${c}" ]]; then
            echo "L = ${L}, slope ${a}: ZVAL = ${z} skipped (buffer-depth test, c = ${c})"
            continue
        fi
        if [[ "${submitted}" == *" ${L}:${z} "* ]]; then
            echo "L = ${L}, slope ${a}: ZVAL = ${z} skipped (already submitted)"
            continue
        fi
        submitted+="${L}:${z} "
        if [[ -n "${SBATCH_TIMELIMIT:-}" ]]; then
            limit=${SBATCH_TIMELIMIT}
        else
            limit=$(awk -v h="${hours_per_1e4}" -v n="${max_trials}" -v t="${THREADS}" -v z="${z}" -v z0="${z_default}" \
                'BEGIN { x = 2 * h * (n / 1e4) * (16 / t) * (z / z0); k = int(x); if (k < x) k++;
                         if (k < 1) k = 1; if (k > 36) k = 36; printf "%02d:00:00", k }')
        fi
        echo "L = ${L}, slope ${a}: ZVAL = ${z} (default ${z_default})"
        ZVAL="${z}" NREPEATS="${reps}" MAX_TRIALS="${max_trials}" SBATCH_TIMELIMIT="${limit}" THREADS_PER_TASK="${THREADS}" \
        GAP_ROUNDS="${GAP}" L_LIST="${L}" P_LIST="${p_list}" CNOT_COUNTS=L STOP_MODE=trials \
        OUTPUT_DIR="${OUTPUT_DIR:-results/cnot_primitive_xz/p_2q/hub_linear_depth}" \
            bash "$(dirname "$0")/cnot_primitive_xz_hub_full_scan.sh"
    done
done
