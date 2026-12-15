# Plan: Noise-Model Diagnosis, Circuit-Level Noise, and Buffer-Depth Scaling (meeting of 2026-12-11)

Status (2026-12-14): proposed; nothing here is implemented. Source:
`docs/meeting_12_11_transcript.md` Sections 1-5 and 7 (speakers LJ and JJ as
in the transcript; Sections 6 and 8 are not project items). Builds on `plans/xz_noise_hub_cnot.md`
and `docs/implementation.md` Sections 4.6 and 5.2.8-5.2.18, cited below as
impl §4.6 and impl §5.2.x. The CNOT decoder rule stays the mirrored primitive merge
throughout; rule comparisons resume once the noise model is settled.

## 1. Meeting decisions

| # | Decision or request (LJ) | Plan |
| --- | --- | --- |
| D1 | Find the cause of the falling, non-monotonic finite-size crossings before claiming a threshold or a buffer depth; the depth sets the classical overhead. | §§2-4 |
| D2 | Anchor to Lake: memory with measurement error equal to the data error (Lake's model) must reproduce the earlier result; then the current 10x measurement ratio. | §3 (M1, M15) |
| D3 | Separate measurement error, single-qubit error and the two-qubit gate as causes, including a gate without measurement error and a single-qubit error equal to the two-qubit error. | §3 |
| D4 | Re-examine Lake's argument for a `log L` depth, and whether an abruptly noisier gate slice changes it. | §4 |
| D5 | Move to circuit-level noise: two-qubit depolarizing noise on every CNOT (syndrome extraction and transversal) plus measurement error, with no independent single-qubit error. Qualitative agreement with Lake suffices. | §5 |
| D6 | Order the extraction CNOTs as in Fowler et al., PRA 86, 032324 (2012), App. B, so that errors do not propagate. | §5.2 |
| D7 | Under circuit-level noise: memory threshold first, then gates. Is a depth beyond `log L` needed, and does the non-monotonic size dependence persist? | §6 |
| D8 | Use prime `L`. | §2.3 |
| D9 | If the noise stays inhomogeneous in time, weight the gate slice in the decoder. | §7 |
| D10 | Run more, smaller Slurm tasks; tell LJ before using more than about 10% of the allocation; confirm the model change with the collaborator (transcribed as "Rossoneri"). | §8 |

## 2. Evidence

### 2.1 Noise composition

Per sector and round: `η` = data flip probability per qubit, `μ` = outcome
flip probability per check, `ρ = μ/η`, and `g` = a block's data flips in a CNOT
round divided by those in an ordinary round.

| Model | `η` | `μ` | `ρ` | `g` |
| --- | --- | --- | --- | --- |
| Hybrid, current (`p1 = 0.1p`, `q = p`, `p2 = p`) | `p/15` | `p` | 15 | 9 |
| Hybrid, previous (= current with `QRAT = 0.1`, impl §4.6.2) | `p/15` | `0.1p` | 1.5 | 9 |
| Lake's numerics; legacy X-only driver (`q = p`) | `p` | `p` | 1 | - |
| Circuit level, first order (§5.3) | `40p/15 ≈ 2.7p` | `16p/15 + q ≈ 2.1p` | 0.78 | 1.2 |

LJ's "ten times" is `q/p1`; per sector it is `ρ = 15`. In the hybrid model
`g = 1 + (8p2/15)/η`.

### 2.2 Facts

Crossings in %, hub at `k = 5`, `N = L`.

1. Hub at the default depth `Z = ceil(log_1.5 L)`: the target crosses at 2.48,
   2.20, 2.02, 1.79 and `< 1.76` at 5/7, 7/13, 13/19, 19/27, 27/39 (impl §5.2.14,
   impl §5.2.17).
2. Memory under the same noise, with no CNOT (analyzed after the meeting): 2.98,
   2.76, 2.53, 2.28 at 7/13 to 27/39 at the default depth; 2.88, 2.90, 2.90,
   2.87 at `Z = ceil(0.75L)` (impl §5.2.18). The default-depth fall is therefore the
   decoder's window under this noise, not the gate's. This answers the second
   half of D2.
3. The best depth is about `L/2` for `L >= 19` in memory and hub. In memory it
   is already the best of the three depths tested at 0.7 of the crossing.
   Deeper buffers are worse for `L <= 13` (impl §5.2.14, impl §5.2.16-5.2.18). With a
   fixed deeper factor the crossings are non-monotonic: `c = 2` gives 2.15,
   2.18, 2.28, 2.10 (impl §5.2.14).
4. Hub at `Z ≈ L/2`: the target crosses at 2.13, 2.03, 1.97 at 13/19, 19/27,
   27/39, still falling, and the target and X cross at 70% of the memory
   crossing (impl §5.2.17-5.2.18). Whether this residual drift is the decoder's or
   the CNOT's is open.
5. An ideal cleanup of `4L` or `8L` rounds instead of `2L` changes nothing
   (impl §5.2.15). This is probably the "ideal [parameter]" plot of transcript §2.
6. Under the previous convention (`ρ = 1.5`, same `g = 9`) the crossings are
   level or rising up to `L = 19` in the hub (impl §5.2.9) and level up to
   `L = 13` in memory (impl §5.2.10). The legacy X-only driver (`ρ = 1`) crosses
   near 1.5-1.6% for `L = 5-19` (impl §5.2.1), matching Lake's 1.5%.
7. `L = 9` fails 5-17% more often than the log-linear interpolation between
   `L = 7` and 13 under both conventions. Its cleanup failures peak in the
   legacy driver too. The cause is unknown (impl §5.2.9-5.2.12).

Inference: the two hybrid conventions differ only in `QRAT` and share `g = 9`,
yet only the high-`ρ` one falls, with or without gates. The data therefore
implicate `ρ`, not the gate slice, as the cause of the default-depth fall.
Low-`ρ` data stop at `L = 19`, as do Lake's toric-code numerics.

### 2.3 Sizes (D8)

`L in {5, 7, 11, 13, 19, 29, 41}`: this keeps the prime sizes that already have
data and replaces 9, 27, 39 with 11, 29, 41. `L = 5` is used only in coarse
scans, and `L = 41` only where a decision depends on it (hub cost grows as
`L^4 Z`).

- The current set follows Lake's rule: the smallest odd `L` at each new
  `ceil(log_1.5 L)` (Lake, Fig. 7 caption). The prime set keeps one size per
  depth (`Z = 4-10`), but at 11, 29, 41 the buffer is shallower relative to
  `L` (`Z/L` = 0.55, 0.31, 0.24, against 0.67, 0.33, 0.26 at 9, 27, 39). That
  alone lowers the default-depth crossings that involve them, so compare the
  two sets at the linear depth.
- The linear depth `max(ceil(log_1.5 L), ceil(L/2))` gives `Z = 4, 5, 6, 7, 10,
  15, 21`; it equals the default depth for `L <= 13`.
- The meeting gives no reason for primes [transcript unclear]. One candidate is
  commensurability with the decoder's integers: `r = 3` message sweeps per
  round, or the steps of `ceil(log_1.5 L)`. That could explain `L = 9`
  (diagnostic X1, §3.4).

## 3. Hybrid-model diagnostics (D2, D3)

### 3.1 Hypotheses

- H1 (measurement entropy): the required depth grows with `ρ`. At `ρ ≈ 1` the
  default depth keeps the crossings level to larger `L`.
- H2 (gate slice): at equal `ρ`, a CNOT round with `g >> 1` needs more depth
  than memory.
- H3 (arithmetic): composite `L`, or the steps of `ceil(log_1.5 L)`, bias
  individual sizes.
- H4 (near-threshold prefactor): Lake's sufficient depth (§4) diverges as
  `p -> p_c`. A best depth near `L/2` close to threshold at `L <= 41` may then
  still be polylogarithmic asymptotically.

### 3.2 Code change

Add `P1_RATIO` (`p1 = P1_RATIO * p`, default 0.1) to `cnot_primitive_xz.jl`:

- keep `p1 = p/10` for the default, since `p * 0.1` differs in the last bit
  for some grid values (e.g. `p = 0.0176`) and would break bit-identity;
- add the filename tag `_P1r<r>` only for non-default values;
- record the value in `params_record` and in `docs/implementation.md` §4.6.2.

Then `ρ = 1.5 QRAT / P1_RATIO` and `g = 1 + 0.8 P2_RATIO / P1_RATIO`.

### 3.3 Runs

Common settings:

- memory runs use `T = 2d`; hub runs use `k = 5`, `N = L`;
- run the default depth first, and the linear depth only for configurations
  that fall;
- 2 * 10^4 trials per point, on 12-17 values of `p` around the crossing; if
  the crossing is unknown, locate it first at `L = 5, 7, 11`;
- crossings use the saturation cut and the resampled 68% intervals of
  impl §5.2.17;
- output goes to `results/cnot_primitive_xz/p_2q/noise_ablation/<ID>/`.

| ID | Schedule | `P1_RATIO` | `QRAT` | `P2_RATIO` | `ρ` | `g` | Purpose | Crossing near | Priority |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| M1 | memory | 1.5 | 1 | - | 1 | - | Lake anchor (`η = μ = p`, Lake's `p` axis); H1. At `T = d` its X sector must match `2d_windowed_baseline.jl` (`q = p`) within statistics. | 1.5% | 1 |
| M1.5 | memory | 1 | 1 | - | 1.5 | - | Memory reference for Hprev and Hhom (it is the previous-convention memory). | 1.8% | 1 |
| M15 | memory | 0.1 | 1 | - | 15 | - | impl §5.2.18 extended to `L = 11, 29, 41`. | 2.3-3.0% | 1 |
| Hprev | hub | 0.1 | 0.1 | 1 | 1.5 | 9 | H2 at low `ρ`; extends impl §5.2.9 beyond `L = 19`. | 7% (10x impl §5.2.9) | 2 |
| Hhom | hub | 1 | 1 | 1 | 1.5 | 1.8 | H2 at the same `ρ`, nearly homogeneous (LJ: `p1 = p2`). | unknown | 2 |
| Hgate | hub | 0 | 0 | 1 | - | inf | Gate noise only, perfect measurement (LJ). | unknown | 3 |

Dropping `p1` at `q = p`, LJ's other suggestion, only raises `ρ`. Run it only
if H1 remains in doubt.

| Outcome | Conclusion |
| --- | --- |
| M1 and M1.5 level at the default depth to `L = 41`, M15 falling | H1: a `log L` depth is adequate only at low `ρ`. |
| M1 also falls by `L = 29-41` | `log L` fails near threshold generally (H4 or worse); the depth rule comes from X2 (§4). |
| Hprev falls relative to M1.5, Hhom does not | H2 holds; §7 matters if circuit-level noise keeps `g` large. |
| Hprev and Hhom track M1.5 | The CNOT needs no extra depth; fact 4 is a `ρ` effect. |

Cost on RCC, scaled from the per-trial times of impl §4.6.6 (as `L^3 Z` for memory,
`L^4 Z` for the hub):

- memory: about 150-200 CPU-h per configuration at the default depth up to
  `L = 41`, and twice that at the linear depth;
- hub: about 1,100 CPU-h per configuration at the default depth up to
  `L = 29`; `L = 41` adds about 3,700 CPU-h per configuration and depth.

### 3.4 Optional diagnostic X1 (H3, about 60 CPU-h)

Run memory M15 at `p = 2.9%` for every odd `L` from 7 to 25, with 10^5
trials, at the default depth (saw-tooth `Z/L`) and at `Z = ceil(L/2)`
(smooth).

- Composite sizes off the prime trend at both depths: the effect is arithmetic.
- Off-trend only at the default depth: the effect is depth rounding.

## 4. Lake's depth argument (D4)

Facts (arXiv:2510.08056v3):

- Theorem 3 (Sec. IV A) proves a threshold for a modified dynamics (`v > 2`, a
  `+x` bias, faster flow along `+z`) under `p`-bounded noise. The condition is
  `Z >= a (log L / log(p_c/p))^(1/ζ)`, with `0 < ζ = log_n 2 < 1`, where `n` is
  the scale ratio of the cluster hierarchy (Def. 2). The sufficient depth
  therefore grows faster than `log L` and diverges as `p -> p_c`. The
  implemented decoder, like Lake's numerics, uses the unmodified rules.
- The "effective attraction" is simulated confinement by messages. Lemma 1: a
  `k`-cluster with `k < k_Z = log_n(Z/c)` annihilates before the back wall,
  which then sees renormalized noise `p_Z = p^((Z/c)^ζ)` (Eq. 37).
- Numerics (Sec. IV D, `v = 3`): `Z = ceil(log_3/2 L)` was chosen "so that an
  array of different Z values may be reached without going to very large
  system sizes". The paper notes that this scaling is "strictly speaking not
  fast enough with L to guarantee a threshold from the results of theorem 3",
  attributing that to loose proof bounds. Toric-code data cover `L = 5-19`
  with equal data and measurement flips; the threshold is about 1.5%. The
  paper conjectures a threshold even for `Z = poly(log log L)`.

Inferences:

- Nothing in the paper establishes a `log L` depth. Falling crossings at
  `Z = c log L` are expected wherever the required depth grows faster, most
  strongly near threshold.
- `p`-bounded noise allows time-inhomogeneous rates with `p` set by the worst
  slice, so a noisier gate slice is covered, conservatively. The transversal
  copy of the control's residual errors and the decoder merge are not covered.

To do:

1. Read arXiv:2609.11457 (Selub, Bhardwaj and Lake, 2026). It is probably the
   gate paper JJ mentioned. Its abstract describes a new
   time-translation-invariant CA decoder that runs through state injection,
   state preparation, lattice surgery and transversal readout with "a constant
   density of quantum and classical resources", under phenomenological noise.
   Check whether it treats transversal CNOTs and gate-slice noise, and how it
   avoids a growing buffer. Both bear on the novelty and framing of any depth
   claim.
2. Correct `docs/lake_2025_simulated_confinement.md`: define `ζ`, add the
   numerical-choice quote and the `L <= 19` range, and state that Theorem 3
   covers the modified dynamics. Add 2609.11457 to `docs/qec_paper_index.md`.
3. X2 (tests H4), in the final noise model: find the best depth `Z*(L)` at
   `p/p_c in {0.5, 0.7}`, over `Z in {ceil(log_1.5 L), ceil(0.25L),
   ceil(0.375L), ceil(0.5L)}` and `L in {13, 19, 29}`, with 10^5 trials or a
   failure-count stop.
   - `Z*/L` constant down to `0.5 p_c`: the depth must be linear, about
     `12 L^3` words per block (`24NZ`), the same scaling as storing an
     `O(L)`-round window.
   - `Z*/L` falling: the depth is polylogarithmic with a near-threshold
     prefactor.

## 5. Circuit-level noise (D5, D6)

### 5.1 Model

The layout follows the code's convention (implementation doc Section 2.1):

- one data qubit per edge `e = (i,j,a)`;
- a Z-check ancilla at each vertex `v = (i,j)`, on E `(i,j,1)`, N `(i,j,2)`,
  W `(i-1,j,1)` and S `(i,j-1,2)`; it detects X errors (X sector);
- an X-check ancilla at each plaquette `f = (i,j)` (lower-left corner), on
  S `(i,j,1)`, W `(i,j,2)`, N `(i,j+1,1)` and E `(i+1,j,2)`; it detects
  Z errors (Z sector, stored at `σ(e)`);
- `2L^2` data and `2L^2` ancilla qubits per block.

Extraction circuit:

1. prepare Z-check ancillas in `|0>` and X-check ancillas in `|+>`;
2. apply CNOT layers `ℓ = 1..4` on each check's N, W, E, S neighbour
   (data -> ancilla for Z-checks, ancilla -> data for X-checks);
3. measure Z-check ancillas in Z and X-check ancillas in X.

Noise:

- every CNOT, extraction or transversal, is followed by two-qubit depolarizing
  noise of total `p` (each Pauli `p/15`);
- every outcome flips with probability `q = QRAT p` (default `p`). Preparation
  errors are equivalent to outcome flips and are included in `q`;
- there is no single-qubit, idle or reset noise (`P1_RATIO` remains, default 0
  in this mode). Corrections are noiseless frame updates;
- `P2_RATIO` keeps a noisier inter-block CNOT as an option (LJ: platform
  dependent, equal for neutral atoms).

Round order: decode; in a CNOT round, snapshot, ideal transversal CNOT,
primitive merge and transversal noise; extraction circuit; RG cycle and
insertion. As now, the first post-gate syndrome is that round's. Cleanup and
snapshots use noiseless rounds, whose syndromes equal `get_synds` of the error
arrays.

### 5.2 CNOT schedule

Use Fowler et al.'s zig-zag `abcd` order for both check types (Sec. IV and
App. B). The properties below were checked by hand in the code's coordinates;
the tests must assert them.

1. Conflict-free. Each layer uses every vertical edge once and every
   horizontal edge once (layer 1: vertices N, plaquettes N). A horizontal edge
   `(i,j,1)` meets layers 3, 2, 4, 1 (as E of vertex `(i,j)`, W of vertex
   `(i+1,j)`, S of plaquette `(i,j)`, N of plaquette `(i,j-1)`). A vertical
   edge `(i,j,2)` meets layers 1, 4, 2, 3.
2. Stabilizer-preserving (App. B). On the two data qubits shared by
   neighbouring checks, the same check acts first on both. Vertex `(i,j)` acts
   before plaquettes `(i,j)` and `(i-1,j)`, and after plaquettes `(i,j-1)` and
   `(i-1,j-1)`. The rule depends only on direction and is translation
   invariant, so it holds for every `L`, including odd and prime sizes; no
   checkerboard parity is needed.
3. Bounded spread. Ancilla faults reach only later data qubits of the same
   check: Z-check ancilla Z errors become data Z errors, and X-check ancilla X
   errors become data X errors.
   - A fault after layer 1 or 3 reduces to weight 1 modulo the check.
   - A fault after layer 2 leaves the pair (E, S). Its defects are diagonal
     neighbours, so it advances a chain by at most one unit along each axis,
     like a single error, and the circuit distance stays `L`.
   - Data errors reach ancillas only as outcome flips and spread no further,
     so there is no ancilla -> data -> ancilla -> data cascade (LJ's concern).

### 5.3 First-order noise budget (inference)

For each CNOT, the 12 of 15 Paulis that matter for the X sector split evenly
into data-only, ancilla-only and both (`4p/15` each).

- On a Z-check CNOT, data-only and both are data flips, and ancilla-only is an
  outcome flip.
- On an X-check CNOT, data-only is a data flip. Ancilla-only and both are hooks
  with effective weights `(1,2,1,0)` and `(0,1,2,1)` by layer.

Per round, in the X sector (the Z sector is identical by symmetry):

- `η = 16p/15` (two Z-check CNOTs) `+ 24p/15` (two X-check CNOTs, hook pairs
  counted per qubit) `= 40p/15 ≈ 2.7p`, LJ's "about three CNOT errors";
- `μ = 16p/15 + q ≈ 2.1p` at `q = p`;
- `ρ ≈ 0.78`;
- a transversal CNOT adds `8p/15` per qubit, so `g ≈ 1.2` (LJ: 25-30%).

Expectations:

- Circuit-level noise sits in the low-`ρ`, low-`g` regime where the hybrid data
  stayed level at the default depth up to `L = 19`.
- Equating `2.7p` with Lake's 1.5% gives `p_c ≲ 0.55%`. Hooks and mid-round
  detection should lower it, which sets the coarse grid in §6.

### 5.4 Implementation

Add `NOISE_MODEL=hybrid|circuit` to `cnot_primitive_xz.jl`, default `hybrid`.

- `KernelContext` gets per-worker ancilla bits `vx, vz` (vertices) and `fx, fz`
  (plaquettes), each `L x L`. Each layer draws one `unif_edges` buffer
  (`L^2` vertex pairs plus `L^2` plaquette pairs).
- `extract_circuit!(b, p, q, ctx, rng)`:
  1. clear the ancilla bits;
  2. for each layer, apply the CNOTs: vertices `vx[v] ⊻= x[e]`,
     `z[σ(e)] ⊻= vz[v]`; plaquettes `x[e] ⊻= fx[f]`, `fz[f] ⊻= z[σ(e)]`;
  3. apply the two-qubit channel to each pair, skipping the draws when `p = 0`;
  4. set the X-sector syndrome to `vx` and the Z-sector syndrome to `fz`, each
     XORed with outcome flips drawn exactly as in `measure_and_insert!`;
  5. run the existing RG cycle and insertion.
- `run_trial!`: in circuit mode, call `extract_circuit!` after the CNOT events
  in place of the measurement step. The single-qubit step runs only if
  `P1_RATIO > 0`. The decoder, merge, schedules, snapshots, cleanup, readout
  and failure criterion are unchanged.
- Output: filename tag `_circ`, results under
  `results/cnot_primitive_xz/circuit/`, and the model recorded in
  `params_record`. The loaders in `notebooks/analysis_utils.py` must accept the
  new tags, and the scan scripts must pass `NOISE_MODEL` and `P1_RATIO`
  through.
- Cost: `O(L^2)` per block-round (`8L^2` CNOT updates and draws), against the
  decoder's `Θ(rNZ)` per sector. The expected overhead is at most about 30%;
  measure it before setting Slurm limits. Memory grows by `O(L^2)` per worker;
  per-block state stays at `24NZ` words.

### 5.5 Validation before scans

1. Hybrid mode stays bit-identical to the current driver (existing tests,
   fixed `SEED`).
2. With no noise, the measured syndromes equal `get_synds` of `x` and of the
   dual `z` in every round, for randomly injected errors.
3. With extraction noise off and `q > 0`, circuit mode is bit-exact against
   hybrid mode with `p1 = p2 = 0`.
4. Single-fault enumeration at `L = 5, 7`: every CNOT location with each of
   the 15 Paulis, and every outcome flip, followed by noiseless rounds.
   Property 3 of §5.2 holds, no fault winds, and the fault counts reproduce §5.3
   (`16/15`, `24/15`, `16/15`).
5. The detection-event density at small `p` matches §5.3. Optionally,
   cross-check with an independent Stim circuit at `L = 5`.
6. Serial and threaded runs agree at a fixed seed and worker count.

Then update `docs/implementation.md` §4.6 and the `AGENTS.md` code map.

## 6. Circuit-level scans (D7)

| Step | Runs | `L` | Depth | `p` | Trials per point | Question |
| --- | --- | --- | --- | --- | --- | --- |
| C1 | memory, `T = 2d` | 5, 7, 11 | default | 12 values, log-spaced 0.1-1.2% | 10^4 | Locate `p_m`. |
| C2 | memory, `T = 2d` | 7, 11, 13, 19, 29, 41 | default, linear | 12-15 values within ±25% of `p_m` | 2 * 10^4 (10^5 within ±5% for `L >= 19`) | D5 pass test: default-depth crossings level to 29/41? If not, run X2. |
| C3 | hub, `k = 5`, `N = L` | 5, 7, 11 | default | `0.5-1 p_m` | 10^4 | Locate `p_h`. |
| C4 | hub, `k = 5`, `N = L` | 7, 11, 13, 19, 29 (41 if needed) | rule from C2 | 12 values around `p_h` | 2 * 10^4 | Extra depth for the hub? Non-monotonicity with primes? Hub/memory ratio against the hybrid 0.70? |
| C5 | hub, `k = 0, 1, 2, 10` | as C4 | chosen rule | around each `p_h` | 2 * 10^4 | Gap dependence. |

Cost, including the circuit overhead:

- C2: about 600-900 CPU-h;
- C4: about 1,100-1,500 CPU-h per depth up to `L = 29`, plus about 5,000 per
  depth at `L = 41`.

## 7. Conditional: gate-slice weighting (D9)

Trigger: under circuit-level noise, the hub needs more depth than memory or
falls at the memory's depth rule, and the excess sits in post-gate rounds
(the target's own-fault rate per gate, against memory per round). LJ expects
that `g ≈ 1.2` may make this unnecessary.

Candidates, each of which needs its own plan document:

- (a) extra message sweeps and feedback steps for `Z` rounds after a gate;
- (b) a lower spatial cost for defects inserted in gate rounds (per-layer
  distance weights, which need scaled-integer messages);
- (c) a temporary depth increase after a gate.

All three break Lake's homogeneity desideratum. That is acceptable, because
the controller knows the gate times, but it must be stated.

## 8. Operations

- Confirm the circuit-level model with the collaborator before C2 and C4.
- Split work into more, smaller Slurm tasks (4-8 CPUs, at most about 8 h) to
  cut queue time, within the 1000-task per-user submit limit (split arrays and
  stagger submissions, as for the full scans).
- Tell LJ before any campaign above about 10% of the allocation (e.g. hub runs
  at `L = 41`).
- Write new results only to new subdirectories.

## 9. Sequence and target

LJ expects most results by the end of summer 2027, and earlier if possible,
because competing groups are working on this (see also §4, to-do 1).

1. `P1_RATIO`; M1, M1.5, and M15 at the new sizes (about 1,000 CPU-h). In
   parallel, the Lake review (§4).
2. Circuit mode and its validation (§5). Meanwhile, Hprev and Hhom (about
   2,200 CPU-h).
3. C1-C2, then C3-C4, then C5; X2 in the final model.
4. §7, only if triggered.

Claims this enables:

- a gate-level noise model with two-qubit and measurement errors only;
- memory and hub thresholds in that model;
- the required buffer depth, which sets the classical memory (`O(L^2 log L)`
  or `O(L^3)` per block), and its mechanism (`ρ` or the gate slice).

## 10. Open questions and risks

- Whether any local decoder can remove measurement-dominated entropy with a
  polylogarithmic depth is unknown (LJ).
- After the model change, only qualitative agreement with Lake can be
  expected.
- The decoder is not hook-aware: a diagonal defect pair costs two moves. Some
  threshold loss is expected; it is not addressed here.
- Primes avoid the `L = 9` anomaly without explaining it (X1).
- The residual hub drift at the linear depth (fact 4) may survive the model
  change; C4 at `L = 41` decides.
- The small-`L` horizontal/vertical asymmetry (tie-break order, impl §5.2.12) is
  unaffected.
