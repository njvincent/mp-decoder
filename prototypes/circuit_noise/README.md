# Circuit-level noise prototype

Status: **prototype, not integrated.** It was written and validated on
2026-12-14 in a scratch folder and copied here on 2026-12-15. The main driver
`cnot_primitive_xz.jl` still uses hybrid noise.

It implements the circuit-level noise model of `plans/meeting_12_11_plan.md`
§5. Each round runs the four-layer syndrome-extraction circuit with Fowler et
al.'s zig-zag CNOT order (§5.1-5.2). Every CNOT, whether in extraction or
transversal, is followed by two-qubit depolarizing noise of total `p`. Every
outcome flips with probability `q` (§5.1).

The December 21 hybrid diagnostics added `P1_RATIO` to the main driver.
The archived patch below targets the original driver at `48e3a47b`.
It no longer applies directly to the working tree. The standalone circuit
prototype remains runnable.

The patch follows §5.4:

- a `NOISE_MODEL=hybrid|circuit` switch, default `hybrid`;
- `extract_circuit!`;
- per-worker ancilla frames `vx, vz, fx, fz` in `KernelContext`;
- `P1_RATIO`, which defaults to 0 in circuit mode;
- the filename tag `_circ`.

## Files

| File | Content |
| --- | --- |
| `circuit_prototype.diff` | The patch, +121/-7 lines, against `cnot_primitive_xz.jl` at commit `48e3a47b`. That file is unchanged through `a7f84300`. |
| `cnot_primitive_xz_circ.jl` | The patched driver (base plus diff). |
| `test_correctness.jl` | Validation checks; see below. It includes `../../cnot_primitive_xz.jl` as the unpatched reference. |
| `test_perf.jl` | Cost of extraction relative to decoding, whole-trial cost relative to hybrid mode, and threaded repeatability. |
| `pilot.jl`, `pilot_out.txt` | Small memory-schedule pilot under circuit noise and its output. |

Two changes from the scratch copy, neither affecting behavior:

- the include path in `test_correctness.jl` is now relative;
- the diff headers now read `a/cnot_primitive_xz.jl` and
  `b/cnot_primitive_xz.jl`, so `git apply` works. The hunks are unchanged.

## Validation

`test_correctness.jl` was rerun from this folder on 2026-12-15 (Julia 1.9.0,
1 thread). It ended with `ALL CHECKS PASSED`.

| Check (plan reference) | Test section | Status |
| --- | --- | --- |
| Conflict-free layers; check supports match `get_synds` (§5.2 property 1) | 1 | pass, L = 3, 4, 5, 7, 13 |
| Order measures every stabilizer deterministically, by Heisenberg back-propagation, with a negative control (§5.2 property 2) | 3 | pass, L = 3-7, 13 |
| Hybrid mode bit-identical to the original driver (§5.5 item 1) | 4 | pass: memory L = 5; hub k = 1, L = 7 with frames |
| Noiseless outcomes equal `get_synds` (§5.5 item 2) | 2 | pass |
| Circuit mode with extraction noise off equals hybrid with `p1 = p2 = 0` (§5.5 item 3) | 4 | pass, hub L = 5, `q = 3%` |
| Single-fault enumeration: spread at most weight 2, no cascade, budget `η = 40p/15` and `μ = 16p/15` in both sectors (§5.2 property 3, §5.3, §5.5 item 4) | 5 | pass at L = 7 (5880 faults); the plan also asks for L = 5 |
| Detection-event density at small `p`; optional Stim cross-check (§5.5 item 5) | none | **not done** |
| Repeated threaded runs identical at a fixed seed and worker count (§5.5 item 6) | `test_perf.jl` | pass on 2026-12-14 (hub k = 1, L = 7, 4 workers) |

Measured on 2026-12-14 with `test_perf.jl` at `p = 0.4%`. The output was not
saved; these numbers come from that session's log.

- Extraction costs 3.0-4.1% of decoding per block-round (L = 13, 19, 29).
- A block-round costs 1.18-1.20 times hybrid mode.
- Whole trials cost 1.42-1.44 times hybrid mode, for memory at L = 13 and for
  hub k = 1 with frames.

Rerun `test_perf.jl` on a compute node before setting Slurm limits.

## Pilot result

`pilot_out.txt` uses the memory schedule with these settings:

- `T = L` and `Z = ceil(log_1.5 L)`;
- cleanup `2T`;
- `q = p` and `P1_RATIO = 0`;
- L = 5, 7, 11, 13;
- each point stops at 100 failures or 4000 trials.

The curves cross between 0.2% and 0.3%, roughly at 0.25-0.3%. The plan's
first-order estimate (§5.3) was at most 0.55%. Center circuit-noise scans near
0.3%.

## Running

```bash
module load julia    # default 1.9.0, as in the scan scripts
julia --startup-file=no --threads=1 prototypes/circuit_noise/test_correctness.jl
julia --startup-file=no --threads=4 prototypes/circuit_noise/test_perf.jl
julia --startup-file=no --threads=4 prototypes/circuit_noise/pilot.jl   # 142 s on 4 threads
```

The patched driver also runs from the command line with the usual environment
variables plus `NOISE_MODEL` and `P1_RATIO`. `OUTPUT_DIR` defaults to the
current directory, so always set it to a new subdirectory. For example:

```bash
NOISE_MODEL=circuit SCHEDULE=memory LVAL=7 PVAL=0.003 MAX_TRIALS=1000 \
OUTPUT_DIR=results/cnot_primitive_xz/circuit/test \
julia --startup-file=no --threads=4 prototypes/circuit_noise/cnot_primitive_xz_circ.jl
```

## Integration (plan §5.4-5.5)

1. Run `test_correctness.jl` **before** applying the diff. Its section 4
   compares against `cnot_primitive_xz.jl`, which becomes the patched version
   afterwards. To rerun it later, point `Orig` at
   `git show 48e3a47b:cnot_primitive_xz.jl`.
2. Port the circuit portions of the diff to `cnot_primitive_xz.jl` and reconcile the model-specific defaults with the existing hybrid `P1_RATIO`.
3. Make the loaders in `notebooks/analysis_utils.py` accept the `_circ` and
   `_P1r` tags.
4. Have the scan scripts pass `NOISE_MODEL` and `P1_RATIO` through.
5. Finish §5.5 item 5, and item 4 at L = 5.
6. Update `docs/implementation.md` §4.6 and the `AGENTS.md` code map. Then
   remove this folder or keep only the tests.
