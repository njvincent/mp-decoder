# Hybrid noise diagnostics from plans/meeting_12_11_plan.md §3.
# Run with Julia directly, or one point/repeat per Slurm task via jobs/.
include("cnot_primitive_xz.jl")

const ABLATION_ROOT = joinpath(@__DIR__, "results", "cnot_primitive_xz", "p_2q", "noise_ablation")
# M1check uses the archived X-only grid. Hhom shares ordinary noise with
# Hprev at p_hom = p_prev / 10. Extend its grid to bracket its own crossing.
const ABLATIONS = Dict(
    "M1check" => (p1=1.5, q=1.0, grid=10:20,                 scale=1000),
    "M1"      => (p1=1.5, q=1.0, grid=22:34,                 scale=2000),
    "M1.5"    => (p1=1.0, q=1.0, grid=[9,12,14:23...,27],    scale=1000),
    "M15"     => (p1=0.1, q=1.0, grid=[18,20,22,24:36...,38], scale=1000),
    "Hprev"   => (p1=0.1, q=0.1, grid=[6:18...,20],          scale=200),
    "Hhom"    => (p1=1.0, q=1.0, grid=6:22,                  scale=1000),
)

function ablation_tasks(id, env=ENV)
    spec = ABLATIONS[id]
    hub = startswith(id, "H")
    sizes = parse_int_list(get(env, "L_LIST", id == "M1check" ? "5 7 13 19" : "5 7 11"))
    ps = haskey(env, "P_LIST") ? parse.(Float64, split(strip(env["P_LIST"]), r"[\s,]+")) :
         spec.grid ./ spec.scale
    depth = get(env, "DEPTH", "default")
    depth in ("default", "linear", "both") || error("DEPTH must be default, linear or both")
    total = parse(Int, get(env, "TOTAL_TRIALS", "20000"))
    repeats = parse(Int, get(env, "NREPEATS", "1"))
    1 <= repeats <= total || error("require 1 <= NREPEATS <= TOTAL_TRIALS")
    quotas = split_quota(total, repeats)
    batch = get(env, "BATCH", "scan")
    occursin(r"^[A-Za-z0-9_-]+$", batch) || error("invalid BATCH name")
    base = parse(UInt64, get(env, "SEED_BASE", "12112026"))
    tasks = NamedTuple[]
    for L in sizes
        z0 = ceil(Int, log(1.5, L))
        zl = max(z0, cld(L, 2))
        depths = depth == "both" ? unique([z0, zl]) : [depth == "linear" ? zl : z0]
        schedule = hub ? hub_schedule(L, L, 5; hub_role=:target) :
                         memory_schedule(id == "M1check" ? L : 2L)
        for Z in depths, p in ps, rep in 1:repeats
            # A point's stream is independent of the order or subset submitted.
            seed = UInt64(hash((base, id, L, Z, p, rep)))
            cfg = XZConfig(; L, Z, p, schedule, p1_ratio=spec.p1, qrat=spec.q,
                           p2_ratio=1.0, cleanup_time=2L, track_frames=hub,
                           max_trials=quotas[rep], seed)
            validate(cfg)
            name = result_filename(cfg)
            repeats > 1 && (name = replace(name, ".txt" => "_rep$(rep).txt"))
            push!(tasks, (; cfg, path=joinpath(ABLATION_ROOT, id, batch, name)))
        end
    end
    isempty(tasks) && error("empty grid")
    allunique(t.path for t in tasks) || error("duplicate output path, check grid and filename precision")
    return tasks
end

function run_ablation(task)
    (; cfg, path) = task
    ispath(path) && error("refusing to overwrite $path")
    data = simulate(cfg)
    write_result(path, data, params_record(cfg))
    println(basename(path), "  hub=", data["hub_failures"], "/", data["trials"],
            "  X=", data["hub_x_failures"], "  Z=", data["hub_z_failures"],
            "  cleanup=", data["hub_cleanup_failures"], "  seconds=", round(data["wall_seconds"], digits=2))
    flush(stdout)
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) in (1, 2) || error("usage: noise_ablation.jl RUN [--count|--dry-run|TASK_INDEX]")
    tasks = ablation_tasks(ARGS[1])
    action = get(ARGS, 2, "--run")
    if action in ("--run", "--count")
        for task in tasks
            ispath(task.path) && error("refusing to overwrite $(task.path)")
        end
    end
    if action == "--count"
        println(length(tasks))
    elseif action == "--dry-run"
        foreach(t -> println(t.path), tasks)
    elseif action == "--run"
        foreach(run_ablation, tasks)
    else
        run_ablation(tasks[parse(Int, action)])
    end
end
