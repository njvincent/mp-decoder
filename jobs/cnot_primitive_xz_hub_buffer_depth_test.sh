#!/bin/bash
set -euo pipefail

# Coarse buffer-depth test of the hub crossings for cnot_primitive_xz.jl (plans/xz_noise_hub_cnot.md,
# Stage 2). At the default depth Z = ceil(log_1.5 L) the crossings keep falling with size up to L = 39
# (docs/implementation.md Section 5.2.13); this tests whether a deeper buffer stops the drift, and how deep
# it must be. For each depth factor c in DEPTH_FACTORS (default 1.5 2 3) the depth is Z = ceil(c log_1.5 L):
#   c = 1.5: Z = 6, 8, 9, 10, 11, 13, 14 at L = 5, 7, 9, 13, 19, 27, 39;
#   c = 2:   Z = 8, 10, 11, 13, 15, 17, 19;
#   c = 3:   Z = 12, 15, 17, 19, 22, 25, 28   (default depth, c = 1: 4, 5, 6, 7, 8, 9, 10).
# The default depth is not rerun: its data are the full scan's (L <= 19) and the large-L test's (L = 27, 39).
#
# For each size in L_LIST (default 5 7 9 13 19 27; L = 39 runs if listed) and each c it submits
# jobs/cnot_primitive_xz_hub_full_scan.sh with ZVAL = ceil(c log_1.5 L), k = 5, N = L and a fixed
# TOTAL_TRIALS per point (default 2 x 10^4, STOP_MODE=trials), one Slurm array per (L, c). Everything else
# (noise convention p = p2 = q, decoder, schedule, 2L cleanup, frame snapshots) is the full scan's. Results go
# to results/cnot_primitive_xz/p_2q/hub_buffer_depth/k_5/NL/; the file names carry _Z<depth>. Jobs and logs
# are named cnot_primitive_xz_hub_buffer_depth_test (SBATCH_JOB_NAME, SBATCH_OUTPUT, SBATCH_ERROR,
# SBATCH_TIMELIMIT override the full-scan script's #SBATCH lines).
#
# Grid, 0.1% steps, every value with default-depth data: 1.76, 1.86, 1.96, 2.06, 2.14% at every size, plus
# 2.26, 2.36, 2.46, 2.56% for L <= 19, where the default depth's 5/7, 7/13 and 13/19 crossings lie (2.48,
# 2.20, 2.04%; 19/27: 1.80%, 27/39: below 1.76%).
#
# Task size: 16 CPUs per task. A trial costs about Z / Z_default times the default depth's: at c = 2
# (k = 5, p = 1.94%, 8 local threads) 2.6, 10.7 and 53 CPU-s at L = 19, 27, 39, against 1.3, 5.5 and 27 at
# the default depth; peak memory 1.0 GB at L = 39. Default tasks per point: 1 for L <= 19, 2 of 10^4 trials
# at L = 27, 4 of 5000 at L = 39 (about 7.7 h each at c = 2 on RCC). Limits: twice the RCC default-depth
# median scaled by Z / Z_default and the trials and threads per task, at least 1 h, at most 36 h (16 h at
# L = 39, c = 2). By default 165 tasks and about 2,700 CPU-h, two thirds at L = 27 (about 4.9 h per task
# at c = 3); L = 39 adds 60 tasks and about 7,800 CPU-h. NREPEATS, THREADS_PER_TASK, SBATCH_TIMELIMIT and
# TOTAL_TRIALS override.
#
# Submit from projects/mp-decoder:
#   bash jobs/cnot_primitive_xz_hub_buffer_depth_test.sh
#   DEPTH_FACTORS=2 L_LIST="27 39" bash jobs/cnot_primitive_xz_hub_buffer_depth_test.sh
#   MAX_CONCURRENT=100 bash jobs/cnot_primitive_xz_hub_buffer_depth_test.sh
# MAX_CONCURRENT (default 30) applies to each array. Other sizes need NREPEATS and SBATCH_TIMELIMIT; another
# gap needs P_LIST (used at every size).

GAP=${GAP_ROUNDS:-5}
TEST_L_LIST=${L_LIST:-"5 7 9 13 19 27"}
FACTORS=${DEPTH_FACTORS:-"1.5 2 3"}
BASE_P="0.0176 0.0186 0.0196 0.0206 0.0214"
SMALL_L_P="0.0226 0.0236 0.0246 0.0256"   # added for L <= 19
TOTAL_TRIALS=${TOTAL_TRIALS:-20000}       # per point, summed over its NREPEATS tasks
THREADS=${THREADS_PER_TASK:-16}
[[ "${GAP}" == 5 || -n "${P_LIST:-}" ]] ||
    { echo "The default grid is for k = 5; set P_LIST for GAP_ROUNDS=${GAP}." >&2; exit 1; }
for c in ${FACTORS//,/ }; do
    [[ "${c}" =~ ^[0-9]+([.][0-9]+)?$ ]] || { echo "DEPTH_FACTORS entries must be positive numbers; got '${c}'." >&2; exit 1; }
done

export SBATCH_JOB_NAME=cnot_primitive_xz_hub_buffer_depth_test
export SBATCH_OUTPUT="logs/cnot_primitive_xz_hub_buffer_depth_test_%A_%a.out"
export SBATCH_ERROR="logs/cnot_primitive_xz_hub_buffer_depth_test_%A_%a.err"

ceil_depth() {   # ceil(c log_1.5 L)
    awk -v L="$1" -v c="$2" 'BEGIN { x = c * log(L) / log(1.5); z = int(x); if (z < x) z++; print z }'
}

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
    if [[ -n "${P_LIST:-}" ]]; then p_list=${P_LIST}
    elif (( L <= 19 )); then p_list="${BASE_P} ${SMALL_L_P}"
    else p_list=${BASE_P}; fi
    max_trials=$(( (TOTAL_TRIALS + reps - 1) / reps ))
    z_default=$(ceil_depth "${L}" 1)
    for c in ${FACTORS//,/ }; do
        z=$(ceil_depth "${L}" "${c}")
        (( z >= 2 )) || { echo "Depth ${z} at L = ${L}, c = ${c} is below 2." >&2; exit 1; }
        if [[ -n "${SBATCH_TIMELIMIT:-}" ]]; then
            limit=${SBATCH_TIMELIMIT}
        else
            limit=$(awk -v h="${hours_per_1e4}" -v n="${max_trials}" -v t="${THREADS}" -v z="${z}" -v z0="${z_default}" \
                'BEGIN { x = 2 * h * (n / 1e4) * (16 / t) * (z / z0); k = int(x); if (k < x) k++;
                         if (k < 1) k = 1; if (k > 36) k = 36; printf "%02d:00:00", k }')
        fi
        echo "L = ${L}, depth factor ${c}: ZVAL = ${z} (default ${z_default})"
        ZVAL="${z}" NREPEATS="${reps}" MAX_TRIALS="${max_trials}" SBATCH_TIMELIMIT="${limit}" THREADS_PER_TASK="${THREADS}" \
        GAP_ROUNDS="${GAP}" L_LIST="${L}" P_LIST="${p_list}" CNOT_COUNTS=L STOP_MODE=trials \
        OUTPUT_DIR="${OUTPUT_DIR:-results/cnot_primitive_xz/p_2q/hub_buffer_depth}" \
            bash "$(dirname "$0")/cnot_primitive_xz_hub_full_scan.sh"
    done
done
