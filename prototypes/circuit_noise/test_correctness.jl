# Validation of the circuit-level extraction prototype (plan meeting_12_11 §5.5, items 1-4).
using Random, Printf

module Orig
include(joinpath(@__DIR__, "..", "..", "cnot_primitive_xz.jl"))
end
module Circ
include(joinpath(@__DIR__, "cnot_primitive_xz_circ.jl"))
end
const C = Circ

const NFAIL = Ref(0)
check(ok, msg) = (println(ok ? "PASS  " : "FAIL  ", msg); ok || (NFAIL[] += 1); ok)
section(s) = println("\n== ", s, " ==")

# ---------------------------------------------------------------------------
section("1. Geometry")
geom_ok = true
for L in (3, 4, 5, 7, 13)
    ctx = C.KernelContext(L, 2, 3)
    for l in 1:4
        cnt = zeros(Int, L, L, 2)
        for j in 1:L, i in 1:L
            cnt[C.vertex_layer_edge(i, j, l, ctx)...] += 1
            cnt[C.plaquette_layer_edge(i, j, l, ctx)...] += 1
        end
        global geom_ok &= all(==(1), cnt)
    end
    for j in 1:L, i in 1:L
        star = Set([(i, j, 1), (i, j, 2), (mod1(i - 1, L), j, 1), (i, mod1(j - 1, L), 2)])
        global geom_ok &= Set(C.vertex_layer_edge(i, j, l, ctx) for l in 1:4) == star
        # plaquette support mapped by sigma must be the dual star used by get_synds on z
        global geom_ok &= Set(C.dual_edge(C.plaquette_layer_edge(i, j, l, ctx)..., L) for l in 1:4) == star
    end
end
check(geom_ok, "every layer uses each data qubit exactly once; check supports match get_synds (L = 3,4,5,7,13)")

# ---------------------------------------------------------------------------
section("2. Noiseless extraction equals get_synds")
ok2 = true
for L in (3, 4, 5, 7, 13)
    ctx = C.KernelContext(L, 3, 3)
    b = C.LogicalBlock(L, 3)
    rng = Xoshiro(L)
    for _ in 1:50
        b.x.state.errors .= rand(rng, Bool, L, L, 2)
        b.z.state.errors .= rand(rng, Bool, L, L, 2)
        x0 = copy(b.x.state.errors); z0 = copy(b.z.state.errors)
        C.extract_circuit!(b, 0.0, 0.0, ctx, rng)
        global ok2 &= b.x.state.new_synds == C.get_synds(x0) && b.z.state.new_synds == C.get_synds(z0)
        global ok2 &= b.x.state.errors == x0 && b.z.state.errors == z0
    end
end
check(ok2, "random X and Z errors, 50 rounds per L: outcomes = get_synds, errors unchanged")

# ---------------------------------------------------------------------------
section("3. Stabilizer property (Heisenberg back-propagation)")
# direction d = 1..4 is N, W, E, S
vdir(i, j, d, L) = d == 1 ? (i, j, 2) : d == 2 ? (mod1(i - 1, L), j, 1) : d == 3 ? (i, j, 1) : (i, mod1(j - 1, L), 2)
fdir(i, j, d, L) = d == 1 ? (i, mod1(j + 1, L), 1) : d == 2 ? (i, j, 2) : d == 3 ? (mod1(i + 1, L), j, 2) : (i, j, 1)

mutable struct Frames
    x::BitArray{3}; z::BitArray{3}; vx::BitMatrix; vz::BitMatrix; fx::BitMatrix; fz::BitMatrix
end
Frames(L) = Frames(falses(L, L, 2), falses(L, L, 2), falses(L, L), falses(L, L), falses(L, L), falses(L, L))

function cnot_layer!(F, l, vord, ford, L)
    for j in 1:L, i in 1:L
        e = vdir(i, j, vord[l], L); d = C.dual_edge(e..., L)
        F.vx[i, j] ⊻= F.x[e...]; F.z[d...] ⊻= F.vz[i, j]
        e = fdir(i, j, ford[l], L); d = C.dual_edge(e..., L)
        F.x[e...] ⊻= F.fx[i, j]; F.fz[i, j] ⊻= F.z[d...]
    end
end

# vertex N,S use vertical edges, plaquette N,S horizontal: a layer is conflict-free iff the two directions are both in or both out of (N,S)
conflict_free(vord, ford) = all(l -> ((vord[l] in (1, 4)) == (ford[l] in (1, 4))), 1:4)

"Measured ancilla observables, propagated back to the start, must be (own ancilla) x (own stabilizer)."
function stabilizer_ok(vord, ford, L)
    for j0 in 1:L, i0 in 1:L
        F = Frames(L); F.vz[i0, j0] = true
        for l in 4:-1:1; cnot_layer!(F, l, vord, ford, L); end
        ez = falses(L, L, 2); for d in 1:4; ez[C.dual_edge(vdir(i0, j0, d, L)..., L)...] = true; end
        (F.z == ez && !any(F.x) && count(F.vz) == 1 && F.vz[i0, j0] && !any(F.vx) && !any(F.fx) && !any(F.fz)) || return false
        F = Frames(L); F.fx[i0, j0] = true
        for l in 4:-1:1; cnot_layer!(F, l, vord, ford, L); end
        ex = falses(L, L, 2); for d in 1:4; ex[fdir(i0, j0, d, L)...] = true; end
        (F.x == ex && !any(F.z) && count(F.fx) == 1 && F.fx[i0, j0] && !any(F.fz) && !any(F.vx) && !any(F.vz)) || return false
    end
    return true
end

let L = 5, ctx = C.KernelContext(5, 2, 3)
    # the test routine's maps must be the prototype's maps for the N,W,E,S order
    same = all(vdir(i, j, l, L) == C.vertex_layer_edge(i, j, l, ctx) &&
               fdir(i, j, l, L) == C.plaquette_layer_edge(i, j, l, ctx) for i in 1:L, j in 1:L, l in 1:4)
    check(same, "test maps reproduce the prototype's layer maps")
end
fowler = (1, 2, 3, 4)
check(all(L -> stabilizer_ok(fowler, fowler, L), (3, 4, 5, 6, 7, 13)),
      "N,W,E,S for both check types measures every stabilizer deterministically (L = 3,4,5,6,7,13)")
let perms = collect(Iterators.filter(p -> allunique(p), Iterators.product(1:4, 1:4, 1:4, 1:4)))
    cf = [(v, f) for v in perms for f in perms if conflict_free(v, f)]
    good = [(v, f) for (v, f) in cf if stabilizer_ok(v, f, 5)]
    names = "NWES"
    sh(o) = join(names[d] for d in o)
    println(@sprintf("      order pairs: %d conflict-free, %d of them stabilizer-preserving", length(cf), length(good)))
    println("      stabilizer-preserving pairs (vertex/plaquette): ", join(["$(sh(v))/$(sh(f))" for (v, f) in good], " "))
    bad = ((1, 2, 3, 4), (4, 2, 3, 1))
    check(conflict_free(bad...) && !stabilizer_ok(bad..., 5),
          "negative control: vertices NWES + plaquettes SWEN is conflict-free but is rejected")
    # frame simulation of errors alone cannot see the bad order: outcomes still equal get_synds
    L = 5; rng = Xoshiro(3); blind = true
    for _ in 1:50
        F = Frames(L); F.x .= rand(rng, Bool, L, L, 2); F.z .= rand(rng, Bool, L, L, 2)
        x0 = copy(F.x); z0 = copy(F.z)
        for l in 1:4; cnot_layer!(F, l, bad..., L); end
        blind &= F.vx == C.get_synds(x0) && F.fz == C.get_synds(z0)
    end
    check(blind, "with the bad order, error-frame outcomes still equal get_synds (frame simulation is blind to it)")
end

# ---------------------------------------------------------------------------
section("4. Bit-exactness")
function compare_sim(cfgO, cfgC)
    dO = Orig.simulate(cfgO); dC = C.simulate(cfgC)
    all(k -> k == "wall_seconds" || dO[k] == dC[k], keys(dO)), dO
end
let seed = 0x2026121401
    okm, dm = compare_sim(Orig.XZConfig(L=5, Z=4, p=0.012, schedule=Orig.memory_schedule(5), cleanup_time=10,
                                        max_trials=3000, seed=seed),
                          C.XZConfig(L=5, Z=4, p=0.012, schedule=C.memory_schedule(5), cleanup_time=10,
                                     max_trials=3000, seed=seed))
    check(okm, "hybrid mode = original driver, memory L=5 p=1.2% ($(dm["failures"]) failures / $(dm["trials"]))")
    okh, dh = compare_sim(Orig.XZConfig(L=7, Z=5, p=0.01, qrat=0.5, p2_ratio=2.0, schedule=Orig.hub_schedule(7, 7, 1),
                                        cleanup_time=14, max_trials=600, track_frames=true, seed=seed),
                          C.XZConfig(L=7, Z=5, p=0.01, qrat=0.5, p2_ratio=2.0, schedule=C.hub_schedule(7, 7, 1),
                                     cleanup_time=14, max_trials=600, track_frames=true, seed=seed))
    check(okh, "hybrid mode = original driver, hub k=1 L=7 with frames ($(dh["failures"]) failures / $(dh["trials"]))")
end

function run_many(params, cs, L, Z, ntr, seed)
    rng = Xoshiro(seed); ctx = C.KernelContext(L, Z, 3)
    pool = [C.LogicalBlock(L, Z) for _ in 1:cs.nslots]
    ft = C.FrameTracker(L, Z, length(cs.schedule.blocks), Xoshiro(seed + 1))
    c = C.Counters(cs.partner_count)
    for _ in 1:ntr; C.run_trial!(cs, pool, params, ctx, rng, c, ft); end
    return c
end
let cs = C.compile_schedule(C.hub_schedule(5, 5, 1))
    ph = C.SimParams(0.0, 0.03, 0.0, :cnot, :primitive, 10, :hybrid, 0.0)
    pc = C.SimParams(0.0, 0.03, 0.0, :cnot, :primitive, 10, :circuit, 0.0)
    c1 = run_many(ph, cs, 5, 4, 2000, 7); c2 = run_many(pc, cs, 5, 4, 2000, 7)
    check(all(n -> getfield(c1, n) == getfield(c2, n), fieldnames(C.Counters)),
          "circuit mode with extraction noise off = hybrid with p1 = p2 = 0, q = 3%, hub L=5 ($(c1.failures) failures / $(c1.trials))")
end

# ---------------------------------------------------------------------------
section("5. Single-fault enumeration")
mutable struct FaultRNG <: AbstractRNG
    edge_calls::Int; site_calls::Int
    layer::Int; idx::NTuple{3,Int}; val::Float64
    flip_call::Int; flip_idx::NTuple{2,Int}
end
function Random.rand!(r::FaultRNG, A::Array{Float64,3})
    r.edge_calls += 1; fill!(A, 1.0)
    r.edge_calls == r.layer && (A[r.idx...] = r.val)
    return A
end
function Random.rand!(r::FaultRNG, A::Array{Float64,2})
    r.site_calls += 1; fill!(A, 1.0)
    r.site_calls == r.flip_call && (A[r.flip_idx...] = 0.0)
    return A
end

plaq(i, j, L) = [fdir(i, j, d, L) for d in 1:4]     # also the dual-indexed vertex star pattern
function weff(err, L)
    w = count(err)
    for j in 1:L, i in 1:L
        e2 = copy(err); for e in plaq(i, j, L); e2[e...] ⊻= true; end
        w = min(w, count(e2))
    end
    return w
end
torus(a, b, L) = min(mod(a - b, L), mod(b - a, L))

"Classify one sector after a faulty round from a clean start (round t) and a perfect round t+1."
function classify(err, outc, L)
    d0 = findall(outc); d1 = findall(C.get_synds(err) .⊻ outc)
    n = length(d0) + length(d1)
    kind = n == 0 ? :none :
           n != 2 ? :many :
           length(d0) == 2 || length(d1) == 2 ? :space :
           d0[1] == d1[1] ? :time : :diagonal
    return (w=weff(err, L), n=n, kind=kind, d0=d0, d1=d1)
end

let L = 7, Z = 3, ctx = C.KernelContext(7, 3, 3), b = C.LogicalBlock(7, 3), P = 0.5
    maxw = 0; maxn = 0; local_ok = true; nfault = 0
    etaX = 0.0; etaZ = 0.0; muX = 0.0; muZ = 0.0
    kinds = Dict{Symbol,Float64}()                              # first-order weight (units of p) per defect pattern, X sector
    for k in 1:2, l in 1:4, j in 1:L, i in 1:L, m in 1:15
        C.reset!(b)
        rng = FaultRNG(0, 0, l, (i, j, k), P * (m - 0.5) / 15, 0, (0, 0))
        C.extract_circuit!(b, P, 0.0, ctx, rng)
        x = b.x.state.errors; z = b.z.state.errors
        cx = classify(x, b.x.state.new_synds, L); cz = classify(z, b.z.state.new_synds, L)
        nfault += 1
        maxw = max(maxw, cx.w, cz.w); maxn = max(maxn, cx.n, cz.n)
        # locality: every resulting data error lies on the faulty check's own support
        own = k == 1 ? Set(vdir(i, j, d, L) for d in 1:4) : Set(fdir(i, j, d, L) for d in 1:4)
        for e in findall(x); local_ok &= Tuple(e) in own; end
        for e in findall(z)  # z is dual-indexed: map back to primal edges
            local_ok &= any(C.dual_edge(f..., L) == Tuple(e) for f in own)
        end
        etaX += cx.w / 15; etaZ += cz.w / 15                   # in units of p, summed over all locations
        cx.w == 0 && (muX += length(cx.d0) / 15)
        cz.w == 0 && (muZ += length(cz.d0) / 15)
        kinds[cx.kind] = get(kinds, cx.kind, 0.0) + 1 / 15
    end
    nq = 2L^2; nc = L^2
    check(maxw <= 2, "max effective data weight of a single fault = $maxw (per sector, modulo stabilizers)")
    check(maxn <= 2, "max detection events per sector per single fault = $maxn")
    check(local_ok, "all data errors of a fault lie on its own check (no cascade), $nfault faults at L=$L")
    println(@sprintf("      X sector: eta = %.4f p per qubit-round (plan 40/15 = %.4f), mu = %.4f p per check (plan 16/15 = %.4f)",
                     etaX / nq, 40 / 15, muX / nc, 16 / 15))
    println(@sprintf("      Z sector: eta = %.4f p, mu = %.4f p", etaZ / nq, muZ / nc))
    check(isapprox(etaX / nq, 40 / 15) && isapprox(muX / nc, 16 / 15) &&
          isapprox(etaZ / nq, 40 / 15) && isapprox(muZ / nc, 16 / 15), "first-order budget matches plan §5.3 in both sectors")
    tot = sum(values(kinds)) - get(kinds, :none, 0.0)
    println("      X-sector detection patterns (share of faults with defects): ",
            join([@sprintf("%s %.1f%%", s, 100 * get(kinds, s, 0.0) / tot) for s in (:space, :time, :diagonal, :many)], ", "))
    # outcome flips
    okf = true
    for s in 1:2, j in 1:L, i in 1:L
        C.reset!(b)
        C.extract_circuit!(b, 0.0, 0.5, ctx, FaultRNG(0, 0, 0, (0, 0, 0), 1.0, s, (i, j)))
        sec, other = s == 1 ? (b.x, b.z) : (b.z, b.x)
        okf &= count(sec.state.new_synds) == 1 && sec.state.new_synds[i, j] && !any(other.state.new_synds) &&
               !any(b.x.state.errors) && !any(b.z.state.errors)
    end
    check(okf, "outcome flips: one wrong outcome, no data error, other sector untouched")
end

println("\n", NFAIL[] == 0 ? "ALL CHECKS PASSED" : "$(NFAIL[]) CHECK(S) FAILED")
