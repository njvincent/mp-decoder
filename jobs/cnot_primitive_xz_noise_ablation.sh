#!/bin/bash
#SBATCH --partition=caslake
#SBATCH --account=pi-liangjiang
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=logs/noise_ablation_%A_%a.out
#SBATCH --error=logs/noise_ablation_%A_%a.err
set -euo pipefail

# From projects/mp-decoder, e.g.
# L_LIST="19 29" NREPEATS=10 bash jobs/cnot_primitive_xz_noise_ablation.sh Hprev
# Preview the identical array without submission with the extra argument --dry-run.
# Export L_LIST, P_LIST, DEPTH, TOTAL_TRIALS, NREPEATS, BATCH, SEED_BASE as needed.
run=${1:?Specify M1check, M1, M1.5, M15, Hprev or Hhom}
if type module >/dev/null 2>&1; then module load "${JULIA_MODULE:-julia}"; fi
if [[ ${2:-} == --dry-run ]]; then
    exec julia --startup-file=no noise_ablation.jl "$run" --dry-run
fi
[[ $# == 1 ]] || { echo "Unexpected arguments" >&2; exit 1; }
if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    exec julia --startup-file=no --threads="${SLURM_CPUS_PER_TASK}" noise_ablation.jl "$run" "$SLURM_ARRAY_TASK_ID"
fi
count=$(julia --startup-file=no noise_ablation.jl "$run" --count)
(( count < 1000 )) || { echo "Split $count tasks by L_LIST or P_LIST." >&2; exit 1; }
mkdir -p logs
sbatch --job-name="ablation_$run" --cpus-per-task="${THREADS_PER_TASK:-8}" \
    --export=ALL --array="1-${count}%${MAX_CONCURRENT:-20}" "$0" "$run"
