# December 11, 2026 meeting plan — noise, thresholds and buffer depth

**Main question.** Does decoding repeated transversal CNOTs require a deeper
buffer than quantum memory under the same physical noise model?

**December 21 update.** The [main driver](../cnot_primitive_xz.jl) uses
hybrid noise. The [prototype](../prototypes/circuit_noise/README.md) adds
`P1_RATIO` and circuit-level extraction. Initial checks passed and a small
memory pilot is complete. Next, integrate the prototype and finish validation.

## 1. Priorities from the meeting

The [meeting notes](../docs/meeting_12_11_transcript.md) (§§1–5, 7) motivate
these priorities. Run names, grids and specific tests are project proposals.
Keep the mirrored primitive CNOT rule fixed throughout.

1. **Diagnose the falling crossings.** Reproduce the memory baseline, then vary
   measurement noise relative to data noise. Separately test whether the burst
   of errors in a CNOT round adds to the drift.
2. **Check the depth argument.** Review Lake’s evidence for logarithmic depth
   and how the newer decoder handles logical gates and classical storage.
3. **Integrate circuit-level noise.** Confirm the model with the collaborator.
   Include errors on extraction and transversal CNOTs plus measurement flips.
   Omit independent single-qubit noise.
4. **Estimate the memory threshold first, then the repeated-CNOT threshold.**
   Use prime sizes and check both the overall drift and non-monotonic changes
   between successive sizes.
5. **Measure classical overhead.** Compare logarithmic and linear depths near
   and below the crossings. Consider gate-specific weighting only if the data
   show a residual problem associated with gate rounds.

## 2. What the existing results establish

A crossing is the physical error rate where two sizes have equal logical
failure probability. The table gives crossings in percent for the current
hybrid model (`p₁ = 0.1p`, `q = p₂ = p`). Memory runs for `2L` rounds.
The hub is the target of `L` CNOTs separated by five ordinary rounds. See the
[implementation notes](../docs/implementation.md) §§5.2.14–5.2.18.

| Observable | Buffer depth | 7/13 | 13/19 | 19/27 | 27/39 |
| --- | --- | ---: | ---: | ---: | ---: |
| Memory block | Default | 2.98 | 2.76 | 2.53 | 2.28 |
| Hub target | Default | 2.20 | 2.02 | 1.79 | <1.76 |
| Memory block | Linear, `a = 0.5` | 2.98 | 2.86 | 2.78 | 2.85 |
| Hub target | Linear, `a = 0.5` | 2.20 | 2.13 | 2.03 | 1.97 |
| Memory block | Linear, `a = 0.75` | 2.88 | 2.90 | 2.90 | 2.87 |
| Hub target | Linear, `a = 0.75` | 2.17 | 2.16 | 2.05 | 2.02 |

- **Crossings fall even without CNOTs.** The memory results were analyzed
  after the meeting. Deeper buffers largely stabilize the memory crossings.
  Whether gates add to the remaining drift is unresolved. A lower crossing
  alone does not imply a deeper buffer.
- **Relative measurement noise is a candidate explanation.** Under the
  previous convention (`ρ = 1.5`, versus `15` now), memory crossings were
  roughly level through `L = 13` and hub crossings generally rose through
  `L = 19` at gap five. Larger sizes remain untested at that ratio
  (§§5.2.9–5.2.10).
- **Depth and cleanup have different effects.** Depth near `L/2` often gave
  the lowest failure rate among tested depths for `L ≥ 19`. At default depth
  through `L = 27`, increasing ideal hub cleanup from `2L` to `4L` or `8L`
  reduced unfinished cleanups without materially shifting crossings.

### Sizes and depths for new runs

Use `d = L`, default depth `Z₀ = ceil(log(L)/log(1.5))` and linear depth
`Zₐ = max(Z₀, ceil(aL))`, with `a = 0.5` unless specified.

| Prime `L` | 5 | 7 | 11 | 13 | 19 | 29 | 41 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Default | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| Linear | 4 | 5 | 6 | 7 | 10 | 15 | 21 |

Use 5 for coarse scans and 41 where it can resolve an open comparison. Run
identical depths once. Replacing 9, 27 and 39 changes `Z₀/L` as well as
primality. The cause of the excess failures at 9 remains open.

## 3. Hybrid diagnostics

### 3.1 Noise conventions

The scan parameter `p` sets the total single-qubit depolarizing rate `p₁`,
measurement flip rate `q` and total transversal two-qubit rate `p₂` through
`P1_RATIO`, `QRAT` and `P2_RATIO`, respectively.

- In either sector, the ordinary data flip probability is `η = 2p₁/3`.
  Thus `ρ = q/η`. The meeting’s tenfold ratio `q/p₁ = 10` gives `ρ = 15`.
- A transversal CNOT adds a local marginal flip probability `8p₂/15` per
  sector. Use `g = 1 + (8p₂/15)/η` as a first-order measure of the noise
  increase. It excludes errors copied from the other block by the ideal gate.

### 3.2 Run choices

| Run | Schedule | `p₁/p` | `q/p` | `p₂/p` | `ρ` | `g` | Purpose |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| M1 | Memory | 1.5 | 1 | — | 1 | — | Equal per-sector data and measurement flips |
| M1.5 | Memory | 1 | 1 | — | 1.5 | — | Gate-free reference for Hprev and Hhom |
| M15 | Memory | 0.1 | 1 | — | 15 | — | Extend current data to the new sizes |
| Hprev | Hub | 0.1 | 0.1 | 1 | 1.5 | 9 | Extend the previous noise convention past `L = 19` |
| Hhom | Hub | 1 | 1 | 1 | 1.5 | 1.8 | Make ordinary and gate rounds more similar |
| Hgate | Hub | 0 | 0 | 1 | — | — | Optional gate-only test with perfect measurements |

**First, check the baseline.** At `T = L`, compare M1’s X-sector failure rate
with [the X-only baseline](../2d_windowed_baseline.jl) at `q = p`, identical
depth and `2L` cleanup. Look for statistical agreement and the earlier
crossing near 1.5–1.6%. Use `T = 2L` for the main memory comparisons.

**Then vary the measurement ratio.** Compare crossing trends across M1,
M1.5 and M15 on the common data-error axis `η`. Stronger drift at high
`ρ` would support the measurement-noise explanation. Drift even in M1
would motivate testing depth dependence at low `ρ` as well.

**Test the gate-round noise increase in parallel with circuit work.**
Hprev and Hhom hold `ρ` fixed. At matched `η`, they have the same `p₁` and
`q`, while `p₂` differs by a factor of ten. Compare how crossings move
with size relative to M1.5. Extra drift only in Hprev would implicate
the stronger gate noise. The comparison changes total noise as well as its
time dependence, so it cannot isolate timing alone. Neither run blocks §6.

### 3.3 Scan settings

- Use the [hub schedule](xz_noise_hub_cnot.md) with target hub,
  `N = L` partners and gap `k = 5`. Start at default depth and repeat
  drifting configurations at linear depth.
- Locate unknown crossings at `L = 5, 7, 11`, then use 12–17 values of `p`
  and 20,000 trials per point. Initial guides on each run’s own `p` axis are
  1.5% (M1), 1.8% (M1.5), 2.3–3.0% (M15) and 7% (Hprev). Reuse matching
  data after converting the old hub convention via `p = 10 p_old`.
- **Optional X1.** To investigate the anomaly at 9, run M15 at `p = 2.9%`
  for odd `L` from 7 to 25, 100,000 trials each, at `Z₀` and `ceil(L/2)`.
  Check whether deviations follow depth rounding or persist at both depths.

## 4. What the papers establish

- [Lake, 2025](https://arxiv.org/pdf/2510.08056v3#page=14), Theorem 3,
  gives a **sufficient** depth `Z ≥ a (log L / log(p_c/p))^(1/ζ)` for modified
  memory dynamics with `v > 2`, biased motion and faster flow toward the back
  wall under `p`-bounded noise with `p < p_c`. Here `ζ = log_n 2 < 1` for scale ratio
  `n`. Small clusters disappear before the back wall (Lemma 1). The bound
  grows faster than `log L` and does not determine the minimum depth of the
  implemented decoder or cover its transversal merge.
- [Section IV D and Fig. 7](https://arxiv.org/pdf/2510.08056v3#page=18)
  use the unmodified rules, `v = 3` and `Z₀` to sample several depths at small
  sizes. The toric-code estimate near 1.5% uses `L = 5, 7, 9, 13, 19` and
  equal bit-flip and measurement rates (Table II). The numerical crossing and
  the proof’s `p_c` are distinct.
- [Selub, Bhardwaj and Lake, 2026](https://arxiv.org/pdf/2609.11457v1),
  §§7–8, achieve constant classical resource density under phenomenological
  noise using coarser spatial layers. Their 2D architecture implements CNOTs by
  lattice surgery. Its overhead result does not establish a depth rule for
  our full-resolution buffer or repeated transversal CNOTs.

Record these distinctions in the [Lake notes](../docs/lake_2025_simulated_confinement.md)
and add the newer paper to the [paper index](../docs/qec_paper_index.md).

## 5. Circuit-level noise

### 5.1 Model and round order

In hybrid mode, ordinary rounds apply single-qubit noise and compute check
parities directly. In circuit mode each block has `2L²` edge data qubits and
`2L²` check ancillas. Each data qubit participates in four extraction CNOTs
per round and one additional CNOT when its block participates in a gate.

1. Decode both sectors. On a gate round, take enabled logical-frame snapshots,
   apply the ideal transversal CNOT, perform the primitive merge and add gate
   noise. The first post-gate syndrome is measured in this round.
2. Prepare vertex Z-check ancillas in `|0⟩` and plaquette X-check ancillas in
   `|+⟩`. Run the four extraction layers in §5.2.
3. Measure the ancillas in their respective bases, apply outcome flips, then
   run the existing RG cycle and insert the change from the previous syndrome.
   Keep noiseless snapshots and cleanup, readout and failure criteria unchanged.

Each extraction CNOT is followed by a uniformly chosen nonidentity two-qubit
Pauli with total probability `p`. Transversal pairs use `p₂ = P2_RATIO × p`.
Each outcome flips independently with probability `q = QRAT × p`. Both
multipliers default to 1. The proposed runs use `P1_RATIO = 0` and omit
separate preparation, reset and idle faults.

### 5.2 Extraction order

Follow [Fowler et al., Fig. 1(b–c)](https://arxiv.org/pdf/1208.0928#page=6)
and [Appendix B](https://arxiv.org/pdf/1208.0928#page=41). Both check types
visit **north, west, east, south** in lockstep. Coordinates wrap modulo `L`.

| Check at `(i,j)` | CNOT direction | North | West | East | South |
| --- | --- | --- | --- | --- | --- |
| Vertex Z | Data → ancilla | `(i,j,2)` | `(i-1,j,1)` | `(i,j,1)` | `(i,j-1,2)` |
| Plaquette X | Ancilla → data | `(i,j+1,1)` | `(i,j,2)` | `(i+1,j,2)` | `(i,j,1)` |

1. Each layer uses each data qubit exactly once.
2. On both data qubits shared by neighboring X and Z checks, the same check
   acts first. Verify the measured stabilizers by propagating the observables
   backward. A conflict-free schedule can still measure the wrong observable.
3. An ancilla fault can spread to later data qubits on its check. In particular,
   a fault after layer two can leave an east–south pair (a hook). The tested
   single faults have weight at most two per sector modulo stabilizers.
   This local check alone cannot establish the full circuit distance.

### 5.3 First-order fault counts

For a single extraction fault, count the remaining data weight per sector
modulo the check, and count wrong outcomes separately when that weight is
zero. In the X sector, Z-check CNOTs contribute `16p/15` per data qubit and
X-check CNOTs contribute `24p/15` including hooks. The roles reverse for Z.

| Quantity | First-order estimate |
| --- | --- |
| Effective data weight per qubit | `40p/15` |
| Outcome-only errors per check | `16p/15 + q` |
| Ratio at `q = p` | `31/40 ≈ 0.78` |
| Relative data weight with one transversal gate at `p₂ = p` | `(40 + 8)/40 = 1.2` |

The estimated local increase is 1.2× in circuit mode versus 9× in the current
hybrid model. Neither includes errors inherited from the other block.
Correlations and mid-round detection prevent a direct conversion to independent
flip rates, detection-event density or a threshold.

### 5.4 Integration

Use the [prototype patch](../prototypes/circuit_noise/circuit_prototype.diff)
and preserve the unmodified reference at `48e3a47b` for regression tests.

- Integrate `NOISE_MODEL=hybrid|circuit` in `cnot_primitive_xz.jl`. Retain
  hybrid as default and compute its default `p₁` as `p/10` for bitwise
  reproducibility. The circuit default is zero.
- In `extract_circuit!`, reset per-worker ancilla bits `vx, vz, fx, fz`.
  For each pair propagate `x_target ⊻= x_control` and
  `z_control ⊻= z_target` using the existing dual-edge map for data Z.
  Apply pair noise after each CNOT. Use `vx` for the X-sector syndrome and
  `fz` for Z. Share the outcome-flip and insertion code across modes.
- Pass both options through the scan scripts. Record resolved parameters,
  support `_circ` and nondefault `_P1r` tags in
  [analysis_utils.py](../notebooks/analysis_utils.py), and keep legacy
  filenames readable. Update `docs/implementation.md` §4.6 and the
  `AGENTS.md` code map when integrated.

### 5.5 Validation before full scans

The [prototype tests](../prototypes/circuit_noise/test_correctness.jl)
compare against the original driver. Repeat them after integration with
that reference pinned and the integrated driver under test.

| Check | Current evidence and remaining work |
| --- | --- |
| 1. Hybrid regression | Fixed-seed memory and hub results match the original driver. |
| 2. Extraction | Geometry, stabilizer order and noiseless outcomes pass. Retain the negative control for an incorrect order. |
| 3. Measurement-only noise | With extraction and data faults disabled, both modes agree at `q = 3%`. |
| 4. Single faults | All 5,880 extraction CNOT faults at `L = 7` and the outcome flips pass. Repeat at `L = 5` and check noiseless follow-up rounds. |
| 5. Low-noise statistics | Compare measured detection-event density with the event patterns from single-fault enumeration, including outcome flips. Optional independent Stim check at `L = 5`. |
| 6. Reproducibility | Threaded repeatability was reported at fixed seed and worker count. Check serial and threaded results using identical worker streams or compare statistically if streams differ. |

## 6. Circuit-level scans and buffer depth

The [small memory pilot](../prototypes/circuit_noise/pilot_out.txt) used
`T = L`, default depth, `L = 5, 7, 11, 13` and a cap of 100 failures or
4,000 trials per point. The size trend reverses between 0.2% and 0.4%.
Use 0.3% to center the first scan. Recheck the crossing at `T = 2L` before
choosing the fine grid. Only qualitative agreement with Lake is expected
under circuit-level noise.

| Step | Schedule and purpose | Sizes | Depth | Grid and trials per point |
| --- | --- | --- | --- | --- |
| C1 | Locate the memory crossing `p_m` at `T = 2L` | 5, 7, 11 | Default | 12 log-spaced points from 0.1% to 1.2%, 10,000 trials |
| C2 | Measure memory drift at `T = 2L` and choose a depth rule | 7, 11, 13, 19, 29, 41 | Default and linear | 12–15 points within ±25% of `p_m`, 20,000 trials, increase to 100,000 within ±5% for `L ≥ 19` |
| C3 | Locate the hub crossing `p_h` at `k = 5` | 5, 7, 11 | Default | Start at `0.5–1.0` times `p_m`, widen if needed, 10,000 trials |
| C4 | Test whether the hub needs extra depth at `k = 5` | 7, 11, 13, 19, 29, optionally 41 | C2 rule first, compare the alternative if drift persists | 12 points around `p_h`, 20,000 trials |
| C5 | Vary the gap `k = 0, 1, 2, 10` | As C4 | Chosen rule | Around each gap’s crossing, 20,000 trials |

**Analysis for all scans.** Use final failure in either sector of the memory
block or hub target (`hub_failures`) after up to `2L` ideal cleanup rounds.
Report X and Z separately and track unfinished cleanups.
Exclude points above 7/8 of saturation for either size (saturation is 15/16
for a block, 3/4 for a sector). Use the existing resampled 68% intervals
(implementation notes §§5.2.17–5.2.18). Compare adjacent-size crossings and
their uncertainties at fixed depth rule and gap. If drift persists, report
the trend and range. Compare hub and memory crossings for the same size pair
and depth rule. The hybrid ratio at 27/39 and `a = 0.75` was about 0.70.

**Below-threshold depth test (X2).** For memory and the `k = 5` hub, use
`L = 13, 19, 29` at 50% and 70% of each schedule’s estimated crossing.
Use the same reference rate across depths within a schedule. Test `Z₀`
and `ceil(aL)` for `a = 0.25, 0.375, 0.5`, including depths below `Z₀`.
Use 100,000 trials per point or a prespecified failure-count stop.
Report failure rates, uncertainty and memory cost for each depth. Distinguish
the best tested depth from the minimum needed for a given performance target.
These sizes alone cannot establish an asymptotic scaling law.

**Classical cost.** The two sectors’ message arrays use `24 L² Z` integer
words per live block. This gives `O(L² log L)` at default depth and
`O(L³)` at linear depth. Report peak storage across live blocks and workers
separately. Each block-round adds `8L²` extraction CNOTs to decoder work
`Θ((r + 1)L² Z)`, with `r = 3` message sweeps and four `L × L` ancilla bit
arrays per worker.

## 7. When to try gate-specific weighting

If the hub shows additional drift or needs a deeper buffer, compare it with
memory runs of the same duration. Collect statistics by round. The current
logical-frame snapshots separate inherited and own faults at readout but
cannot locate a fault in time.

If the excess is concentrated after CNOTs, test a lower spatial cost
for defects created in those rounds. Alternatives include extra message
sweeps or a temporary depth increase. Specify the rule and its added cost
before implementation, then compare against the unchanged decoder.

## 8. Execution and resources

1. Preserve the reference driver, integrate the prototype and run the hybrid
   memory checks while completing circuit validation. Run Hprev and Hhom
   alongside this work. Check with the collaborator before full circuit scans.
2. Run C1–C2 before C3–C4, then C5 and X2. Liang’s target was to have most
   results by the end of summer 2027, earlier if possible.
3. Rebenchmark on RCC before submission. The prototype’s local whole-trial
   cost was about 1.42–1.44 times hybrid at `L = 13`, `p = 0.4%`.
   Rough hybrid budgets at default depth are 150–200 CPU-hours per memory
   configuration through `L = 41` and 1,100 per hub configuration through
   `L = 29`. Adding `L = 41` to a 12-point hub scan costs about 3,700 more
   CPU-hours at that depth.
4. Split Slurm arrays into smaller tasks (aim for 4–8 CPUs and at most
   8 hours each), stagger submissions within the 1,000-task limit and
   notify Liang before using more than about 10% of the allocation.
5. Write only to new subdirectories under
   `results/cnot_primitive_xz/p_2q/noise_ablation/<ID>/` for hybrid runs
   and `results/cnot_primitive_xz/circuit/` for circuit runs.
