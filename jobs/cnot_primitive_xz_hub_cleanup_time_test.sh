#!/bin/bash
set -euo pipefail

# Coarse cleanup-time test of the hub crossings for cnot_primitive_xz.jl (plans/xz_noise_hub_cnot.md,
# Stage 2). The crossings fall with size at the default cleanup, CLEANUP_TIME = 2L ideal rounds
# (docs/implementation.md Sections 5.2.12-5.2.13), and a deeper buffer removes only part of the drop
# (Section 5.2.14); this tests whether a longer cleanup changes the crossings. For each cleanup factor f in
# CLEANUP_FACTORS (default 4 8) the cleanup is CLEANUP_TIME = ceil(f L):
#   f = 4: 20, 28, 36, 52, 76, 108, 156 rounds at L = 5, 7, 9, 13, 19, 27, 39;
#   f = 8: 40, 56, 72, 104, 152, 216, 312   (default, f = 2: 10, 14, 18, 26, 38, 54, 78).
# The default cleanup is not rerun: its data are the full scan's (L <= 19), the large-L test's (L = 27, 39)
# and the buffer-depth test's (deeper buffers).
#
# Cleanup stops once both buffers are empty, so a longer cleanup changes only trials whose hub cleanup is
# unfinished after 2L rounds (hub_cleanup_failures), and the target's error rate moves by at most that
# fraction. Over 1.76-2.14% at the default depth it is at most 8.5e-4 of trials for L <= 19, 4e-4 to
# 2.9e-3 at L = 27 and 2.3e-3 to 1.4e-2 at L = 39; with deeper buffers up to 3.1e-2 (L = 5, c = 3, 2.56%,
# where Z = 12 > 2L). The standard error of a 6% rate over 2 x 10^4 trials is 1.7e-3, so at the default
# depth and L <= 27 the test can resolve only a larger change than the cleanup can make. A task's run
# time is about the default cleanup's, since only unfinished trials run the extra rounds.
#
# For each size in L_LIST (default 5 7 9 13 19 27; L = 39 runs if listed), each depth factor c in
# DEPTH_FACTORS (default 1, the default depth; 1.5 2 3 repeat the buffer-depth test's depths) and each f it
# submits jobs/cnot_primitive_xz_hub_full_scan.sh with ZVAL = ceil(c log_1.5 L), CLEANUP_TIME = ceil(f L),
# k = 5, N = L and a fixed TOTAL_TRIALS per point (default 2 x 10^4, STOP_MODE=trials), one Slurm array per
# (L, c, f). Everything else (noise convention p = p2 = q, decoder, schedule, frame snapshots) is the full
# scan's. Results go to results/cnot_primitive_xz/p_2q/hub_cleanup_time/cleanup_<f>L/k_5/NL/: the file
# names carry _Z<depth> but not the cleanup time, so each f has its own directory. Jobs and logs are named
# cnot_primitive_xz_hub_cleanup_time_test (SBATCH_JOB_NAME, SBATCH_OUTPUT, SBATCH_ERROR, SBATCH_TIMELIMIT
# override the full-scan script's #SBATCH lines).
#
# Grid: the buffer-depth test's, so every value has default-cleanup data at every depth: 1.76, 1.86, 1.96,
# 2.06, 2.14% at every size, plus 2.26, 2.36, 2.46, 2.56% for L <= 19.
#
# Task size: 16 CPUs per task, as the buffer-depth test. Default tasks per point: 1 for L <= 19, 2 of 10^4
# trials at L = 27, 4 of 5000 at L = 39. Limits: twice the RCC default-depth median scaled by Z / Z_default
# and the trials and threads per task, at least 1 h, at most 36 h (4 h at L = 27, 9 h at L = 39, c = 1).
# At c = 1 each f is 55 tasks and about 440 CPU-h, two thirds at L = 27; L = 39 adds 20 tasks and about
# 1,300 CPU-h per f. Deeper buffers cost about Z / Z_default as much. NREPEATS, THREADS_PER_TASK,
# SBATCH_TIMELIMIT and TOTAL_TRIALS override.
#
# Submit from projects/mp-decoder:
#   bash jobs/cnot_primitive_xz_hub_cleanup_time_test.sh
#   CLEANUP_FACTORS=8 L_LIST="27 39" bash jobs/cnot_primitive_xz_hub_cleanup_time_test.sh
#   DEPTH_FACTORS=3 L_LIST="5 7 9 13" bash jobs/cnot_primitive_xz_hub_cleanup_time_test.sh
#   MAX_CONCURRENT=100 bash jobs/cnot_primitive_xz_hub_cleanup_time_test.sh
# MAX_CONCURRENT (default 30) applies to each array. Other sizes need NREPEATS and SBATCH_TIMELIMIT; another
# gap needs P_LIST (used at every size).

GAP=${GAP_ROUNDS:-5}
TEST_L_LIST=${L_LIST:-"5 7 9 13 19 27"}
FACTORS=${CLEANUP_FACTORS:-"4 8"}
DEPTHS=${DEPTH_FACTORS:-1}
BASE_P="0.0176 0.0186 0.0196 0.0206 0.0214"
SMALL_L_P="0.0226 0.0236 0.0246 0.0256"   # added for L <= 19
TOTAL_TRIALS=${TOTAL_TRIALS:-20000}       # per point, summed over its NREPEATS tasks
THREADS=${THREADS_PER_TASK:-16}
[[ "${GAP}" == 5 || -n "${P_LIST:-}" ]] ||
    { echo "The default grid is for k = 5; set P_LIST for GAP_ROUNDS=${GAP}." >&2; exit 1; }
for f in ${FACTORS//,/ } ${DEPTHS//,/ }; do
    [[ "${f}" =~ ^[0-9]+([.][0-9]+)?$ ]] ||
        { echo "CLEANUP_FACTORS and DEPTH_FACTORS entries must be positive numbers; got '${f}'." >&2; exit 1; }
done

export SBATCH_JOB_NAME=cnot_primitive_xz_hub_cleanup_time_test
export SBATCH_OUTPUT="logs/cnot_primitive_xz_hub_cleanup_time_test_%A_%a.out"
export SBATCH_ERROR="logs/cnot_primitive_xz_hub_cleanup_time_test_%A_%a.err"

ceil_depth() {   # ceil(c log_1.5 L)
    awk -v L="$1" -v c="$2" 'BEGIN { x = c * log(L) / log(1.5); z = int(x); if (z < x) z++; print z }'
}
ceil_cleanup() { # ceil(f L)
    awk -v L="$1" -v f="$2" 'BEGIN { x = f * L; t = int(x); if (t < x) t++; print t }'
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
    for c in ${DEPTHS//,/ }; do
        z=$(ceil_depth "${L}" "${c}")
        (( z >= 2 )) || { echo "Depth ${z} at L = ${L}, c = ${c} is below 2." >&2; exit 1; }
        if [[ -n "${SBATCH_TIMELIMIT:-}" ]]; then
            limit=${SBATCH_TIMELIMIT}
        else
            limit=$(awk -v h="${hours_per_1e4}" -v n="${max_trials}" -v t="${THREADS}" -v z="${z}" -v z0="${z_default}" \
                'BEGIN { x = 2 * h * (n / 1e4) * (16 / t) * (z / z0); k = int(x); if (k < x) k++;
                         if (k < 1) k = 1; if (k > 36) k = 36; printf "%02d:00:00", k }')
        fi
        for f in ${FACTORS//,/ }; do
            cleanup=$(ceil_cleanup "${L}" "${f}")
            echo "L = ${L}, depth factor ${c}, cleanup factor ${f}: ZVAL = ${z}, CLEANUP_TIME = ${cleanup} (default ${z_default}, $(( 2 * L )))"
            ZVAL="${z}" CLEANUP_TIME="${cleanup}" NREPEATS="${reps}" MAX_TRIALS="${max_trials}" SBATCH_TIMELIMIT="${limit}" \
            THREADS_PER_TASK="${THREADS}" GAP_ROUNDS="${GAP}" L_LIST="${L}" P_LIST="${p_list}" CNOT_COUNTS=L STOP_MODE=trials \
            OUTPUT_DIR="${OUTPUT_DIR:-results/cnot_primitive_xz/p_2q/hub_cleanup_time}/cleanup_${f}L" \
                bash "$(dirname "$0")/cnot_primitive_xz_hub_full_scan.sh"
        done
    done
done
