#!/bin/bash
set -euo pipefail

# Larger-L test of the hub crossings for cnot_primitive_xz.jl (plans/xz_noise_hub_cnot.md,
# Stage 2). The full scan's crossings still fall with size (Section 5.2.12 of
# docs/implementation.md), so this runs one gap, k = 5, at L = 27 and 39 to see
# whether the 19/27 and 27/39 crossings settle.
#
# For each size in L_LIST it submits jobs/cnot_primitive_xz_hub_full_scan.sh with
# N = L, a fixed 10^5 trials per point (STOP_MODE=trials) and the grid below, one
# Slurm array per size. Everything else (noise convention p = p2 = q, decoder
# settings, CNOT schedule) is the full scan's. Results go to
# results/cnot_primitive_xz/p_2q/hub_large_L/k_5/NL/; the L = 19 data for the
# 19/27 crossing are the full scan's (results/cnot_primitive_xz/p_2q/hub/k_5/NL/).
# The jobs get their own name, log files and time limit through sbatch's
# SBATCH_JOB_NAME, SBATCH_OUTPUT, SBATCH_ERROR and SBATCH_TIMELIMIT, which
# override the full-scan script's #SBATCH lines.
#
# Grid: 0.02% steps over 1.76-2.14% (20 values) at both sizes, so the 27/39
# crossing has both sizes at every value. A power law through the 5/7, 7/13 and
# 13/19 crossings puts the target's 19/27 crossing at 1.97% and its 27/39
# crossing at 1.93% (13/19: 2.04%); if the drift does not slow, they would be at
# 1.92% and 1.81%. The target and X have at least 4 values on each side within
# 0.1% of their 19/27 crossings whether the drift follows the power law, does not
# slow, or stops; so does the target's 27/39 crossing unless the drift does not
# slow (then 3 below). The L = 19 full-scan grid has every value but 1.78%.
#
# Task size: 16 CPUs per task. On 8 threads of the development machine (k = 5,
# N = L, p = 1.94%) a trial took 1.3, 5.5 and 27 CPU-s at L = 19, 27 and 39; the
# full scan's L = 19 tasks took 2.5 CPU-s per trial on RCC (median), so about 11
# and 53 CPU-s are expected there. Defaults:
#   L = 27: 10 tasks of 10^4 trials per point, about 1.9 h each, 5 h limit;
#   L = 39: 20 tasks of 5000 trials per point, about 4.6 h each, 10 h limit.
# That is 200 and 400 tasks, about 5,900 and 29,000 CPU-h (the full scan used
# 55,600). The limits scale with the trials and threads per task (at most 36 h);
# NREPEATS, THREADS_PER_TASK and SBATCH_TIMELIMIT override.
#
# Submit from projects/mp-decoder:
#   bash jobs/cnot_primitive_xz_hub_large_L_test.sh
#   L_LIST=27 bash jobs/cnot_primitive_xz_hub_large_L_test.sh       # one size
#   MAX_CONCURRENT=100 bash jobs/cnot_primitive_xz_hub_large_L_test.sh
# MAX_CONCURRENT (default 30) applies to each array. Other sizes need NREPEATS and
# SBATCH_TIMELIMIT; another gap needs P_LIST.

GAP=${GAP_ROUNDS:-5}
TEST_P_LIST=${P_LIST:-"0.0176 0.0178 0.018 0.0182 0.0184 0.0186 0.0188 0.019 0.0192 0.0194 0.0196 0.0198 0.02 0.0202 0.0204 0.0206 0.0208 0.021 0.0212 0.0214"}
TEST_L_LIST=${L_LIST:-"27 39"}
TOTAL_TRIALS=${TOTAL_TRIALS:-100000}   # per point, summed over its NREPEATS tasks
THREADS=${THREADS_PER_TASK:-16}
[[ "${GAP}" == 5 || -n "${P_LIST:-}" ]] ||
    { echo "The default grid is for k = 5; set P_LIST for GAP_ROUNDS=${GAP}." >&2; exit 1; }

export SBATCH_JOB_NAME=cnot_primitive_xz_hub_large_L_test
export SBATCH_OUTPUT="logs/cnot_primitive_xz_hub_large_L_test_%A_%a.out"
export SBATCH_ERROR="logs/cnot_primitive_xz_hub_large_L_test_%A_%a.err"

for L in ${TEST_L_LIST//,/ }; do
    case "${L}" in    # default tasks per point, and time limit in hours per 10^4 trials on 16 CPUs
        27) reps=10; hours_per_1e4=5 ;;
        39) reps=20; hours_per_1e4=20 ;;
        *)  reps=""; hours_per_1e4="" ;;
    esac
    reps=${NREPEATS:-${reps}}
    [[ -n "${reps}" && ( -n "${hours_per_1e4}" || -n "${SBATCH_TIMELIMIT:-}" ) ]] ||
        { echo "L = ${L} has no default task size; set NREPEATS and SBATCH_TIMELIMIT." >&2; exit 1; }
    max_trials=$(( (TOTAL_TRIALS + reps - 1) / reps ))
    if [[ -n "${SBATCH_TIMELIMIT:-}" ]]; then
        limit=${SBATCH_TIMELIMIT}
    else              # scaled with the trials and threads per task, at most 36 h
        hours=$(( (hours_per_1e4 * max_trials * 16 + 10000 * THREADS - 1) / (10000 * THREADS) ))
        (( hours > 36 )) && hours=36
        limit=$(printf '%02d:00:00' "${hours}")
    fi
    NREPEATS="${reps}" MAX_TRIALS="${max_trials}" SBATCH_TIMELIMIT="${limit}" THREADS_PER_TASK="${THREADS}" \
    GAP_ROUNDS="${GAP}" L_LIST="${L}" P_LIST="${TEST_P_LIST}" CNOT_COUNTS=L STOP_MODE=trials \
    OUTPUT_DIR="${OUTPUT_DIR:-results/cnot_primitive_xz/p_2q/hub_large_L}" \
        bash "$(dirname "$0")/cnot_primitive_xz_hub_full_scan.sh"
done
