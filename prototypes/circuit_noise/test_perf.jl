# Cost of circuit-level extraction relative to the decoder, and threaded determinism.
using Random, Printf, Base.Threads
module Circ
include(joinpath(@__DIR__, "cnot_primitive_xz_circ.jl"))
end
const C = Circ
defaultZ(L) = ceil(Int, log(1.5, L))

"Steady-state cost per block-round (both sectors), microseconds."
function bench(L, p; rounds=4000, warm=300)
    Z = defaultZ(L)
    res = Dict{Symbol,Tuple{Float64,Float64}}()
    for model in (:hybrid, :circuit)
        ctx = C.KernelContext(L, Z, 3); b = C.LogicalBlock(L, Z); rng = Xoshiro(11)
        tdec = 0; tnoise = 0
        for r in 1:(warm + rounds)
            t0 = time_ns()
            C.decode_block!(b, ctx, rng)
            t1 = time_ns()
            if model === :hybrid
                C.apply_single_qubit_depolarizing!(b, p / 10, ctx, rng)
                C.measure_block!(b, p, ctx, rng)
            else
                C.extract_circuit!(b, p, p, ctx, rng)
            end
            t2 = time_ns()
            r > warm && (tdec += t1 - t0; tnoise += t2 - t1)
        end
        res[model] = (tdec / rounds / 1e3, tnoise / rounds / 1e3)
    end
    return res
end

bench(5, 0.004; rounds=200, warm=10)   # compile
println("== Per block-round cost at p = 0.4% (us; decode | noise+measurement) ==")
for L in (13, 19, 29)
    r = bench(L, 0.004)
    (hd, hn), (cd, cn) = r[:hybrid], r[:circuit]
    println(@sprintf("L=%2d Z=%d  hybrid %7.1f | %5.1f   circuit %7.1f | %5.1f   extraction/decode = %4.1f%%   round cost ratio circuit/hybrid = %.2f",
                     L, defaultZ(L), hd, hn, cd, cn, 100cn / cd, (cd + cn) / (hd + hn)))
end

function simrun(model, sched, L, p, trials; frames=false, parallel=false, seed=0x5eed)
    cfg = C.XZConfig(L=L, Z=defaultZ(L), p=p, schedule=sched, cleanup_time=2L, max_trials=trials,
                     trial_parallel=parallel, track_frames=frames, seed=seed, noise_model=model)
    return C.simulate(cfg)
end
simrun(:circuit, C.memory_schedule(5), 5, 0.004, 20); simrun(:hybrid, C.memory_schedule(5), 5, 0.004, 20)

println("\n== Whole-trial wall time, one worker, p = 0.4% ==")
for (name, sched, L, frames, n) in (("memory T=13", C.memory_schedule(13), 13, false, 400),
                                     ("hub k=1 N=13 frames", C.hub_schedule(13, 13, 1), 13, true, 60))
    h = simrun(:hybrid, sched, L, 0.004, n; frames=frames)
    c = simrun(:circuit, sched, L, 0.004, n; frames=frames)
    println(@sprintf("%-22s L=%d: hybrid %.2f ms/trial, circuit %.2f ms/trial, ratio %.2f",
                     name, L, 1e3h["wall_seconds"] / n, 1e3c["wall_seconds"] / n, c["wall_seconds"] / h["wall_seconds"]))
end

println("\n== Threaded determinism (circuit, hub k=1 L=7, frames, $(nthreads()) workers) ==")
a = simrun(:circuit, C.hub_schedule(7, 7, 1), 7, 0.005, 800; frames=true, parallel=true, seed=0xabc)
b = simrun(:circuit, C.hub_schedule(7, 7, 1), 7, 0.005, 800; frames=true, parallel=true, seed=0xabc)
println(all(k -> k == "wall_seconds" || a[k] == b[k], keys(a)) ? "PASS" : "FAIL",
        "  repeated threaded runs identical (failures $(a["failures"]) / $(a["trials"]), own-fault trials $(a["own_failure_trials"]), cleanup failures $(a["cleanup_failures"]))")
