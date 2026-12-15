# Pilot: memory schedule under circuit-level noise (prototype). Small, local, not a scan.
using Random, Printf, Base.Threads
module Circ
include(joinpath(@__DIR__, "cnot_primitive_xz_circ.jl"))
end
const C = Circ
defaultZ(L) = ceil(Int, log(1.5, L))
Ls = (5, 7, 11, 13)
ps = (0.001, 0.0015, 0.002, 0.003, 0.004, 0.005)
println("memory, NOISE_MODEL=circuit, T = L, Z = ceil(log_1.5 L), cleanup 2T, q = p, P1_RATIO = 0; ",
        "stop at 100 failures or 4000 trials; $(nthreads()) threads")
print("p        "); for L in Ls; print(@sprintf("    L=%-2d (Z=%d)     ", L, defaultZ(L))); end; println()
t0 = time()
for p in ps
    print(@sprintf("%.2f%%  ", 100p))
    for L in Ls
        cfg = C.XZConfig(L=L, Z=defaultZ(L), p=p, schedule=C.memory_schedule(L), cleanup_time=2L,
                         stop_mode="capped", acc_errors=100, max_trials=4000, seed=hash((L, p)), noise_model=:circuit)
        d = C.simulate(cfg)
        f = d["fail_rate"]; n = d["trials"]
        print(@sprintf("  %.4f ± %.4f [%d/%d]", f, sqrt(f * (1 - f) / n), d["cleanup_failures"], n))
    end
    println()
end
println(@sprintf("wall %.0f s", time() - t0))
