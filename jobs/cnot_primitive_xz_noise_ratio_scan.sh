#!/bin/bash
#SBATCH --job-name=cnot_primitive_xz_noise_ratio_scan
#SBATCH --partition=caslake
#SBATCH --account=pi-liangjiang
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --output=logs/cnot_primitive_xz_noise_ratio_scan_%A_%a.out
#SBATCH --error=logs/cnot_primitive_xz_noise_ratio_scan_%A_%a.err

set -euo pipefail

# Hybrid diagnostics for cnot_primitive_xz.jl (plans/meeting_12_11_plan.md §3).
# From projects/mp-decoder, submit one array per run, e.g.
#   L_LIST="19 29" NREPEATS=10 bash jobs/cnot_primitive_xz_noise_ratio_scan.sh Hprev
# Append --dry-run to list paths, --count to check the array size, or --local
# to run locally. Direct sbatch arrays use 1-based indices, repeat fastest.
die() { echo "$*" >&2; exit 1; }
RUN=${1:-}
ACTION=${2:-submit}
[[ $# -le 2 ]] || die "Expected RUN [--dry-run|--count|--local]"
case "$ACTION" in
    submit|--dry-run|--count|--local) ;;
    *) die "Unknown action: $ACTION" ;;
esac

# p is the two-qubit rate. M1check matches the X-only grid at T = L.
# Hprev and Hhom have equal ordinary noise at p_prev = 10 p_hom.
SCHEDULE=memory
T_MULTIPLE=2
QRAT=1
case "$RUN" in
    M1check)
        P1_RATIO=1.5
        T_MULTIPLE=1
        L_LIST=${L_LIST-"5 7 13 19"}
        P_LIST=${P_LIST-"0.010 0.011 0.012 0.013 0.014 0.015 0.016 0.017 0.018 0.019 0.020"} ;;
    M1)
        P1_RATIO=1.5
        P_LIST=${P_LIST-"0.011 0.0115 0.012 0.0125 0.013 0.0135 0.014 0.0145 0.015 0.0155 0.016 0.0165 0.017"} ;;
    M1.5)
        P1_RATIO=1
        P_LIST=${P_LIST-"0.009 0.012 0.014 0.015 0.016 0.017 0.018 0.019 0.020 0.021 0.022 0.023 0.027"} ;;
    M15)
        P1_RATIO=0.1
        P_LIST=${P_LIST-"0.018 0.020 0.022 0.024 0.025 0.026 0.027 0.028 0.029 0.030 0.031 0.032 0.033 0.034 0.035 0.036 0.038"} ;;
    Hprev)
        SCHEDULE=hub
        P1_RATIO=0.1
        QRAT=0.1
        P_LIST=${P_LIST-"0.030 0.035 0.040 0.045 0.050 0.055 0.060 0.065 0.070 0.075 0.080 0.085 0.090 0.100"} ;;
    Hhom)
        SCHEDULE=hub
        P1_RATIO=1
        P_LIST=${P_LIST-"0.006 0.007 0.008 0.009 0.010 0.011 0.012 0.013 0.014 0.015 0.016 0.017 0.018 0.019 0.020 0.021 0.022"} ;;
    *) die "Specify M1check, M1, M1.5, M15, Hprev or Hhom" ;;
esac

L_LIST=${L_LIST-"5 7 11"}
DEPTH=${DEPTH-default}
TOTAL_TRIALS=${TOTAL_TRIALS-20000}
NREPEATS=${NREPEATS-1}
BATCH=${BATCH-scan}
SEED_BASE=${SEED_BASE-12112026}
MAX_CONCURRENT=${MAX_CONCURRENT:-20}
THREADS_PER_TASK=${THREADS_PER_TASK:-${SLURM_CPUS_PER_TASK:-8}}
SUBMIT_DIR=${SLURM_SUBMIT_DIR:-$PWD}
PROJECT_DIR=${PROJECT_DIR:-$SUBMIT_DIR}
[[ "$PROJECT_DIR" == /* ]] || PROJECT_DIR="$SUBMIT_DIR/$PROJECT_DIR"
JULIA_SCRIPT=${JULIA_SCRIPT:-cnot_primitive_xz.jl}
OUTPUT_DIR=${OUTPUT_DIR:-results/cnot_primitive_xz/p_2q/noise_ratio}
[[ "$JULIA_SCRIPT" == /* ]] || JULIA_SCRIPT="$PROJECT_DIR/$JULIA_SCRIPT"
[[ "$OUTPUT_DIR" == /* ]] || OUTPUT_DIR="$PROJECT_DIR/$OUTPUT_DIR"
TASK_DIR="$OUTPUT_DIR/$RUN/$BATCH"

[[ "$BATCH" =~ ^[A-Za-z0-9_-]+$ ]] || die "Invalid BATCH name"
[[ "$DEPTH" == default || "$DEPTH" == linear || "$DEPTH" == both ]] || die "DEPTH must be default, linear or both"
for key in NREPEATS TOTAL_TRIALS MAX_CONCURRENT THREADS_PER_TASK; do
    [[ "${!key}" =~ ^[1-9][0-9]*$ ]] || die "$key must be a positive integer"
done
(( NREPEATS <= TOTAL_TRIALS )) || die "NREPEATS cannot exceed TOTAL_TRIALS"
[[ -f "$JULIA_SCRIPT" ]] || die "Missing driver: $JULIA_SCRIPT"
if type module >/dev/null 2>&1; then module load "${JULIA_MODULE:-julia}"; fi

# Fixed protocol. Use the driver's defaults TVAL = L, CNOT_COUNT = TVAL,
# cleanup = 2L and frame tracking only on hub runs, even after another scan.
unset TVAL CNOT_COUNT OUT_ADJ
export SCHEDULE P1_RATIO QRAT P2_RATIO=1 RVAL=3 GAP_ROUNDS=5 HUB_ROLE=target
export GATE_MODE=cnot CNOT_RULE=primitive SYNCH=true LOGZ=true CLEANUP_TIME=auto TRACK_FRAMES=auto
export STOP_MODE=trials STOP_COUNT=any ACC_ERRORS=1000 TRIAL_PARALLEL=true VERBOSE=false

# One row per point and repeat. Count a shared depth once and distribute
# leftover trials to the first repeats so the total is exact.
task_grid() {
    local L Z p rep trials z0 zl
    local -a sizes rates depths
    read -r -a sizes <<< "${L_LIST//[[:space:],]/ }"
    read -r -a rates <<< "${P_LIST//[[:space:],]/ }"
    [[ -n "${sizes[0]:-}" && -n "${rates[0]:-}" ]] || die "Empty grid"
    for L in "${sizes[@]}"; do
        [[ "$L" =~ ^[1-9][0-9]*$ ]] || die "Invalid size: $L"
        z0=$(awk -v L="$L" 'BEGIN { z = log(L)/log(1.5); print int(z) + (z > int(z)) }')
        zl=$(( (L + 1) / 2 ))
        depths=("$z0")
        if (( zl > z0 )); then
            case "$DEPTH" in
                linear) depths=("$zl") ;;
                both) depths+=("$zl") ;;
            esac
        fi
        for Z in "${depths[@]}"; do
            for p in "${rates[@]}"; do
                for ((rep=1; rep<=NREPEATS; rep++)); do
                    trials=$(( TOTAL_TRIALS / NREPEATS + (rep <= TOTAL_TRIALS % NREPEATS) ))
                    echo "$L $Z $p $((T_MULTIPLE * L)) $trials $rep"
                done
            done
        done
    done
}

# Ask the driver for canonical filenames and use Julia's original tuple hash.
# A point keeps its seed when submitted on its own or in a reordered grid.
tasks=$(task_grid | julia --startup-file=no -L "$JULIA_SCRIPT" -e '
    run, base = ARGS[1], parse(UInt64, ARGS[2])
    env = copy(ENV)
    env["SEED"] = "0"
    names = Set{String}()
    for row in eachline()
        env["LVAL"], env["ZVAL"], env["PVAL"], env["MEMORY_ROUNDS"], env["MAX_TRIALS"], repeat = split(row)
        cfg = config_from_env(env)
        validate(cfg)
        seed = hash((base, run, cfg.L, cfg.Z, cfg.p, parse(Int, repeat)))
        name = result_filename(cfg)
        ARGS[3] != "1" && (name = replace(name, ".txt" => "_rep$(repeat).txt"))
        name in names && error("duplicate output path, check grid and filename precision: $name")
        push!(names, name)
        println(row, " ", seed, " ", name)
    end
' "$RUN" "$SEED_BASE" "$NREPEATS")

# Workers check only the selected path. Other tasks may already have finished.
if [[ "$ACTION" == submit && -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    [[ "$SLURM_ARRAY_TASK_ID" =~ ^[1-9][0-9]*$ ]] || die "Array indices start at 1"
    tasks=$(sed -n "${SLURM_ARRAY_TASK_ID}p" <<< "$tasks")
    [[ -n "$tasks" ]] || die "Task $SLURM_ARRAY_TASK_ID outside the grid"
    ACTION=--local
fi

# Check every path before submitting or starting a local grid.
count=0
while read -r row; do
    count=$((count + 1))
    path="$TASK_DIR/${row##* }"
    if [[ "$ACTION" == --dry-run ]]; then
        echo "$path"
    else
        [[ ! -e "$path" ]] || die "Refusing to overwrite $path"
    fi
done <<< "$tasks"

case "$ACTION" in
    --dry-run) exit 0 ;;
    --count) echo "$count"; exit 0 ;;
    submit)
        (( count < 1000 )) || die "Split $count tasks by L_LIST or P_LIST."
        export L_LIST P_LIST DEPTH TOTAL_TRIALS NREPEATS BATCH SEED_BASE
        export THREADS_PER_TASK PROJECT_DIR JULIA_SCRIPT OUTPUT_DIR
        mkdir -p logs
        exec sbatch --job-name="cnot_primitive_xz_noise_ratio_scan_$RUN" \
            --cpus-per-task="$THREADS_PER_TASK" --export=ALL \
            --array="1-${count}%${MAX_CONCURRENT}" "$0" "$RUN" ;;
esac

export LVAL ZVAL PVAL MEMORY_ROUNDS MAX_TRIALS SEED
while read -r LVAL ZVAL PVAL MEMORY_ROUNDS MAX_TRIALS rep SEED name; do
    export OUTPUT_FILE="$TASK_DIR/$name"
    [[ ! -e "$OUTPUT_FILE" ]] || die "Refusing to overwrite $OUTPUT_FILE"
    echo "$RUN: L=$LVAL Z=$ZVAL p=$PVAL repeat=$rep -> $OUTPUT_FILE"
    julia --startup-file=no --threads="$THREADS_PER_TASK" "$JULIA_SCRIPT"
done <<< "$tasks"
