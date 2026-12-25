# mp-decoder Implementation Documentation

Last updated: 2026-12-21

This document describes the implemented Julia behavior, with emphasis on state
ownership, update order, and classical overhead. The Markdown paper notes
explain the physical motivation; the Julia source remains authoritative for
the actual simulator.

## 1. Orientation

### 1.1 Implementation hierarchy

The repository has two decoder-code lineages:

1. Legacy baseline kernel

   1. Serial memory driver: `2d_windowed_simulation.jl`

      - Reference one-block `update!` and baseline Monte Carlo modes.

   2. Trial-parallel memory driver: `2d_windowed_simulation_thread.jl`

      - Decoder helpers from `circle_distance` through `get_decoding_time` are
        byte-identical to the serial file.
      - Parallelism is across independent trials, not within a decoder round.

   3. Configurable trial-parallel memory driver: `2d_windowed_baseline.jl`

      - Retains the same one-block decoder update rules and trial-level
        parallelism.
      - Exposes only the fixed-time `Ft` experiment; legacy `hist`, `erode`,
        `quench`, `trel`, and `stats` branches are not present in this file.
      - In `Ft` mode, accepts independent noisy and ideal-cleanup durations
        through `UPDATE_TIME` and `CLEANUP_TIME`.
      - Supports either failure-limited or fixed-trial sampling through
        `STOP_MODE`.

   4. CNOT extensions that retain the same legacy `update!`

      1. Primitive merge: `2d_windowed_cnot_primitive.jl`

         - Keeps two baseline decoder states and merges control state directly
           into the target at the gate.

      2. Consecutive primitive merge: `cnot_primitive_consecutive.jl`

         - Keeps independent decoder blocks for an ordered list of controls
           and one persistent target.
         - Accepts every noisy interval independently through
           `CNOT_INTERVALS`.

      3. Legacy sheet-copy: `2d_windowed_cnot_sheetcopy.jl`

         - Keeps one complete baseline decoder state per lineage sheet and
           calls `update!` once per sheet.

      4. Physical snapshot: `2d_windowed_cnot_snapshot.jl`

         - Keeps exactly one physical error/syndrome channel per observable
           block and separate pre-/post-gate decoder histories.
         - Routes recovery contributions with `applies_to::BitVector` rather
           than deep-copying physical sheets.

      5. Two-pass causal junction: `2d_windowed_cnot_twopass.jl`

         - Keeps two physical blocks, a continuous control decoder, and three
           labeled target-output history streams connected at the CNOT.
         - Uses deterministic two-stage direction selection/routing and a
           primitive history only for finite back-wall retirement.
         - Owns the required synchronous baseline kernel copied from the
           primitive lineage; it imports no other CNOT driver.

      6. Moving Y-junction: `2d_windowed_cnot_yjunction.jl`

         - Keeps two pre-gate target branches only above a moving CNOT
           interface and one unlabeled post-gate target lane below it.
         - Propagates messages bidirectionally across the branched local graph,
           while every defect remains in exactly one lane.
         - XOR-collapses the pre-gate branches into the ordinary target back
           wall after one buffer depth, returning to two decoder lanes.

      7. Two-sector depolarizing primitive: `cnot_primitive_xz.jl`

         - Tracks both error sectors (X and Z) of every block under
           single-qubit depolarizing noise, measurement noise, and noisy
           transversal CNOT rounds (Section 4.6).
         - Applies the primitive rule mirrored per sector and runs schedules
           (memory, consecutive, hub) through one round engine, with optional
           logical-frame snapshots that separate each block's own faults.
         - Keeps the legacy synchronous decoder rules in a non-allocating
           form that is bit-exact against legacy `update!`.

2. Block-level fork

   1. Block CNOT driver: `2d_windowed_cnot_block.jl`

      - Not present in the working tree as of 2026-11-08, and the file has
        no git history; `test/runtests.jl` still includes it. The block
        descriptions in this document cannot currently be run or checked.
      - Keeps one observable decoder per physical block.
      - Preserves the synchronous feedback order but intentionally changes the
        asynchronous physical-round schedule.

   2. Block regression suite: `test/runtests.jl`

      - Includes only the import-guarded block driver.
      - Tests CNOT algebra, observable noise/measurement channels, ancestry
        invariance, combined decoding, and cleanup.

The CNOT drivers are separate algorithms, not selectable front ends for one
shared implementation. They also duplicate the baseline non-CNOT modes, so a
change in one file does not propagate automatically to the others.

## 2. Common Model, Notation, and Cost Unit

### 2.1 Physical and syndrome arrays

All implementations except `cnot_primitive_xz.jl` track one toric-code error
sector; Section 4.6 describes the two-sector model. The other CNOT prototypes
implement only the X-sector propagation

~~~text
control_out = control
target_out  = target xor control
~~~

They use an ideal instantaneous gate with no gate-fault channel. They do not
implement the complementary Z-sector rule, circuit-level syndrome extraction,
hook errors, or a full fault-tolerant logical CNOT.

An edge configuration has shape

~~~text
L x L x 2
~~~

where orientation 1 is the edge from `(i,j)` toward `(i+1,j)`, and
orientation 2 is the edge toward `(i,j+1)`. Main simulation paths use periodic
spatial boundaries. The syndrome is

~~~text
synds[i,j] =
    state[i,j,1] xor state[i,j,2] xor
    state[i-1,j,1] xor state[i,j-1,2]
~~~

with spatial indices wrapped by `mod1`.

The physical-error array and accumulated recovery array are kept separate.
The baseline names them `state` and `state_correction`; the block model
names them `errors` and `pauli_frame`. Decoder feedback changes the
recovery array and the buffered history, not the physical-error array. Readout
uses their XOR.

### 2.2 Buffer and scan parameters

`hist[i,j,k]` is a rolling buffer of syndrome-change events, not the current
syndrome:

~~~text
new front event = old_synds xor new_synds
~~~

The coordinate `k=1:Z` is a decoder buffer/RG coordinate. It is not physical
time and is not Pauli Z. The default depth is

~~~text
Z = ceil(Int, log(1.5, L))   when LOGZ=true
Z = ceil(Int, L/4)           when LOGZ=false
~~~

Common defaults are `r=3`, `q=p`, `SYNCH=true`, and `LOGZ=true`.

### 2.3 Cost notation

Let

~~~text
N = L^2
w = sizeof(Int)
~~~

and define one baseline block working state as

~~~text
M_block =
    12 N Z machine Ints
    + (6 N + 4 N Z) packed Boolean bits
    + Julia array/container overhead
~~~

The two field buffers supply the `12NZ` integer words and dominate memory.
On a 64-bit build, those buffers alone use `96NZ` bytes. Packed
`BitArray` storage is rounded to machine-word boundaries, so the bit formula
is a content count rather than an exact `Base.summarysize` result.

One synchronous block round, or one legacy asynchronous block round in
expectation, costs

~~~text
U_block = Theta((r + 1) N Z)
~~~

because field propagation and feedback both scan `Theta(NZ)` sites. The
current `onesite_field_update` also creates a fresh `3 x 2` integer array
for every updated buffer site, producing `Theta(rNZ)` small transient
allocations per global field-sweep sequence.

These units describe the live decoder working set. History/demo modes store
whole time series and add `Theta(TNZ)` output storage. Threaded execution
multiplies trial-local working state by the number of active workers.

## 3. Baseline Memory Decoder

This section is canonical for the serial baseline, threaded baseline,
primitive block arrays, and legacy sheet-copy sheets. The block file reuses
the same message and feedback rules but changes physical-round acquisition as
described in Section 4.4.2.

### 3.1 Per-block state

| Array | Shape and element type | Meaning |
| --- | --- | --- |
| `state` | `L x L x 2 BitArray` | Accumulated physical X errors. |
| `state_correction` | `L x L x 2 BitArray` | Accumulated spatial recovery chain/Pauli frame. |
| `old_synds` | `L x L BitArray` | Previous measured syndrome register. |
| `new_synds` | `L x L BitArray` | Latest measured syndrome register. |
| `hist` | `L x L x Z BitArray` | Buffered syndrome-change defects. |
| `hist_correction` | `L x L x Z x 3 BitArray` | Proposed recovery links in x, y, and buffer directions. |
| `fields` | `L x L x Z x 3 x 2 Array{Int}` | Current six directed distance messages. |
| `new_fields` | same as `fields` | Jacobi/synchronous field-update buffer and asynchronous column buffer. |

For `fields[i,j,k,a,s]`, `a=1,2,3` denotes x, y, and buffer directions.
Zero means “no message,” not distance zero. In the feedback convention:

| Field component | Selected move |
| --- | --- |
| `[1,1]`, `[1,2]` | `-x`, `+x` |
| `[2,1]`, `[2,2]` | `-y`, `+y` |
| `[3,2]` | toward larger `k` |

`nonzeromin(a,b)` is therefore required whenever two message values are
compared componentwise and one may be absent.

### 3.2 Update rules

#### 3.2.1 Message update

`onesite_field_update(i,j,k,fields,hist)` computes six outgoing messages.
For each axis and direction, it examines the nine sites in the neighboring
`3 x 3` plane one step away along that axis. The candidate value is the
minimum of:

- the 1-norm distance to an active history event; and
- a nonzero incoming message plus that distance.

If no source or incoming message exists, the result is zero. Spatial indices
are periodic; buffer-neighbor indices are clamped to `1:Z`.

`update_2d_windowed_fields!` computes every site into `new_fields` before
copying to `fields`. The asynchronous helper updates only one spatial
processor column `(i,j,:)`.

#### 3.2.2 Synchronous round

For `synch=true`, `update!` performs this ordered sequence:

1. Run `r` global message sweeps. With `pretty=true`, run `r-1` now and
   reserve one sweep for the end of the round.
2. Clear `hist_correction`.
3. For every active `hist[i,j,k]`, select the smallest positive local
   message. In the bulk, ties are resolved in this order:

   ~~~text
   +buffer, -x, -y, +y, +x
   ~~~

4. On the back wall `k=Z`, permit only spatial moves. A selected defect moves
   with probability `0.8`; the tie order is:

   ~~~text
   -x, -y, +y, +x
   ~~~

5. XOR the parity of all spatial `hist_correction` links in a buffer column
   into `state_correction`.
6. Apply every proposed link to `hist`. A spatial link toggles its two
   spatial endpoints; a buffer link toggles `k` and `k+1`.
7. Toggle every physical edge independently with probability `p`.
8. Set `old_synds = new_synds`, calculate `get_synds(state)`, and XOR an
   independent Bernoulli(`q`) measurement mask into `new_synds`.
9. Run the RG cycle:

   - XOR slice `Z-1` into the back-wall history;
   - shift intermediate history toward larger `k`;
   - clear history slice 1;
   - merge the old and incoming back-wall spatial fields with
     `nonzeromin`;
   - shift intermediate fields and clear field slice 1.

10. Insert `old_synds xor new_synds` into `hist[:,:,1]`.
11. With `pretty=true`, seed source-adjacent fields and run the reserved
    message sweep.

#### 3.2.3 Legacy asynchronous round

The serial baseline, threaded baseline, primitive, and sheet-copy files use the
same legacy asynchronous branch. It runs `(r+1)N` random-column microsteps.
Each microstep is:

- a field-column update with probability `r/(r+1)`; or
- a feedback/noise/syndrome/RG-column update with probability `1/(r+1)`.

Spatial corrections are applied immediately. Buffer-direction proposals use a
temporary `Z`-bit vector and are then applied to the selected column.

The physical stochastic meaning differs from the synchronous branch:

- a feedback microstep toggles one uniformly random edge with probability
  `p`, rather than sampling every edge once;
- only the selected syndrome site is refreshed with measurement probability
  `q`;
- the selected history/field column is cycled, so columns may be updated
  repeatedly or not at all during one outer call.

Consequently, `p` and `q` are not the same per-round Bernoulli channels in
the two update modes. Main performance scans use `SYNCH=true`.

### 3.3 Cleanup, readout, and logical test

The decoded edge configuration is

~~~text
decoded_state = state xor state_correction
~~~

`detect_logical_error(decoded_state)` is named misleadingly: it returns
`true` when both torus winding parities are trivial, hence when the logical
test succeeds. Callers negate it or subtract it from one to obtain failure.

`get_decoding_time` copies the physical, syndrome, and history state, creates
fresh decoder fields/corrections, and repeatedly calls `update!` with
`p=q=0`. Fixed-time modes similarly run ideal cleanup after the noisy
interval.

When cleanup empties `hist`, the drivers assert that the decoded state is
syndrome-free. Several paths still evaluate winding even if cleanup times out
with nonempty history. That implemented failure convention must not be changed
silently.

### 3.4 Execution variants and overhead

#### 3.4.1 Serial baseline

`2d_windowed_simulation.jl` owns one baseline block state per active
trajectory. Its main modes are:

| Mode | Behavior |
| --- | --- |
| `hist` | Save one trajectory’s history, decoded state, and fields. |
| `erode` | Decode random initial states with no later noise. |
| `quench` | Track preparation and offline-decoding time from a random state. |
| `trel` | Evolve online and periodically decode a copy to estimate memory lifetime. |
| `Ft` | Run `T` noisy rounds, then up to `2T` ideal cleanup rounds. |
| `stats` | Estimate steady-state buffered-defect density. |

For ordinary online or `Ft` evolution, persistent decoder storage is
`M_block` and round work is `U_block`. The `trel` path additionally keeps
an offline snapshot. Its dominant integer storage is three field arrays
(`fields`, `new_fields`, and copied `dfields`), or `18NZ` machine
integers, rather than the ordinary `12NZ`.

#### 3.4.2 Threaded baseline

`2d_windowed_simulation_thread.jl` changes trial orchestration, not the local
decoder. It parallelizes independent trials for `erode`, `trel`, and
`Ft`; it does not parallelize a field sweep within one trial.

If `W` trial workers are active, the leading working-set and work scaling are:

~~~text
memory:  Theta(W M_block)
wall time: ideally about serial trial work / W
~~~

`trel` gives every worker its own online state and offline snapshot. The
current `compute` closures also retain coordinator/scratch arrays, so
`W M_block` is the worker-dependent leading term, not an exact resident-byte
formula.

Random trajectories are not bitwise stable across thread counts because trial
assignment and random-number consumption change. `TRIAL_PARALLEL=false`
forces one trial worker even when Julia has multiple threads.

`2d_windowed_baseline.jl` is an `Ft`-only configurable trial-parallel driver;
setting `MODE` to any other value is an error. Each process runs one timing
pair. `UPDATE_TIME` and `CLEANUP_TIME` are nonnegative
multipliers of `L`, not absolute round counts. They default to `1` and `2`,
respectively. The driver resolves each duration independently with
`round(Int, factor * L)`, so fractional multipliers are accepted. Output
filenames include both `_Fu<factor>_Fc<factor>` and the resolved
`_Tu<rounds>_Tc<rounds>`; both forms are also written under `### params ###`.

The same driver accepts a positive `BUFFER_DEPTH` multiplier, defaulting to
`1`. With the default `LOGZ=true`, it resolves the history depth as
`Z = ceil(Int, BUFFER_DEPTH * log(1.5,L))`. When `LOGZ=false`, the corresponding
rule is `Z = ceil(Int, BUFFER_DEPTH * L/4)`. The factor is stored as
`buffer_depth_factor`, the resolved depth remains `Z`, and `Ft` filenames add
`_B<factor>`. The batch scan exposes this dimension as `BUFFER_DEPTH_LIST` and
submits each `(p,L,buffer,update,cleanup)` combination once. Results are grouped
under one directory per `(update,cleanup,buffer)` factor tuple, named
`update_<factor>L_cleanup_<factor>L_buffer_<factor>xlog1.5L` when `LOGZ=true`
and ending in `xLdiv4` when `LOGZ=false`. The scan has no separate repeat
dimension or repeat subdirectories.

`STOP_MODE=failures` runs until exactly `ACC_ERRORS` logical failures have been
accumulated across the worker targets. `STOP_MODE=trials` instead runs exactly
`MAX_TRIALS` trials. The defaults are `failures`, `ACC_ERRORS=1000`, and
`MAX_TRIALS=100000`. Workers receive integer quotas whose sum is the requested
target, including when the target is not divisible by the worker count. Result
data records integer `failures` and `trials` arrays in addition to `Ft`.
The batch script exports and displays only the active target: `MAX_TRIALS` in
trial mode or `ACC_ERRORS` in failure mode.

## 4. CNOT Decoder Family

### 4.1 Common experiment lifecycle

The CNOT fixed-time drivers start with one control and one target logical block
and run:

~~~text
T_PRE noisy rounds on both outputs
one ideal X-sector CNOT event
T_POST noisy rounds on both outputs
up to CLEANUP_TIME synchronous ideal rounds
logical readout of control and target
~~~

By default:

~~~text
T_PRE        = floor(T/2)
T_POST       = T - T_PRE
CLEANUP_TIME = 2T
T            = L
~~~

For odd `T`, the extra noisy round is post-gate. The primitive driver also
accepts paired `CNOT_T_PRE` and `CNOT_T_POST` overrides; the sheet-copy and
block drivers use the split above. All accept a `CLEANUP_TIME` override.
Alternatively, primitive accepts paired `CNOT_T_PRE_FRACTION` and
`CNOT_T_POST_FRACTION` values between zero and one. The requested fractions
must sum to one. It resolves `T_PRE = floor(T * pre_fraction)` and assigns the
remaining noisy rounds to `T_POST`, so `T_PRE + T_POST = T` for every lattice
size. Round and fraction overrides are mutually exclusive. Result parameters
record the requested fraction specifications, numeric requested fractions,
resolved round counts, and resolved fractions. If `OUT_ADJ` is not supplied,
an overridden schedule adds `_Tpre<rounds>_Tpost<rounds>` to the filename.

`jobs/cnot_primitive_split_scan.sh` treats the split as a Slurm-array
dimension. Its `CNOT_SPLITS` setting is a space-separated list of exact
`PRE:POST` pairs and defaults to:

~~~text
1:0  0:1  1/2:1/2  1/4:3/4  3/4:1/4
~~~

The script validates every pair before submission and writes each split under
its own directory in `results/cnot_primitive/split_scan`, using names such as
`T_CNOT_0`, `Tdiv2_CNOT_Tdiv2`, and `Tdiv4_CNOT_3Tdiv4`.
It exposes the same stopping interface as `2d_windowed_baseline.jl`:
`STOP_MODE=failures` uses `ACC_ERRORS`, while `STOP_MODE=trials` uses
`MAX_TRIALS`. The script defaults to failure stopping and exports only the
active target.
The primitive executable accepts only `MODE=CNOT_Ft`; its former memory,
visualization, and debug modes have been removed.

The primitive estimator defaults to `STOP_MODE=failures`,
`ACC_ERRORS=1000`. Trial stopping defaults to `MAX_TRIALS=100000`. Workers
receive integer quotas whose sum is exactly the requested target. Result
filenames include `_fail<target>` or `_trials<target>`, and result data includes
both `failures` and `trials` in addition to the detailed control, target, joint,
and cleanup counts. A positive legacy `SAMPS` value still selects trial
stopping for direct driver invocations, but the split-scan script uses only
`STOP_MODE` and `MAX_TRIALS`. Failure stopping at `p=q=0` is rejected because
it cannot terminate.

For the two-block CNOT models:

~~~text
logical_failure =
    control_logical_failure || target_logical_failure
~~~

`cleanup_failures` is a separate statistic and is not ORed into
`logical_failure`.

The consecutive primitive driver instead uses:

~~~text
logical_failure =
    any(control_logical_failures) || target_logical_failure
~~~

### 4.2 Primitive CNOT

#### 4.2.1 State ownership

`2d_windowed_cnot_primitive.jl` stores two independent baseline states:

~~~text
control:
    state_c, state_correction_c,
    old_synds_c, new_synds_c,
    hist_c, hist_correction_c,
    fields_c, new_fields_c

target:
    state_t, state_correction_t,
    old_synds_t, new_synds_t,
    hist_t, hist_correction_t,
    fields_t, new_fields_t
~~~

There are no structs, lineage objects, or per-gate persistent records.
`update_two_blocks!` simply calls the legacy baseline `update!` once on the
control and once on the target.

#### 4.2.2 Gate and round updates

`primitive_cnot_x_sector!` leaves the control physical state, frame, syndrome
registers, history, and current fields unchanged. It mutates the target:

~~~text
state_t            xor= state_c
state_correction_t xor= state_correction_c
old_synds_t        xor= old_synds_c
new_synds_t        xor= new_synds_c
hist_t             xor= hist_c
fields_t            = nonzeromin(fields_t, fields_c)

new_fields_c        = 0
new_fields_t        = 0
~~~

After the gate helper returns, the fidelity driver clears both
`hist_correction` scratch arrays. Normal two-block updates then resume.

The target retains only one Boolean history and one componentwise-minimized
message landscape. It no longer records which residual defects or messages
came from the pre-gate target versus the control. This provenance loss is an
implemented fact; whether it fully explains the observed threshold loss
remains a working hypothesis.

#### 4.2.3 Readout and overhead

Readout is local:

~~~text
decoded_control = state_c xor state_correction_c
decoded_target  = state_t xor state_correction_t
~~~

For one trial worker:

~~~text
persistent decoder state = 2 M_block
leading field storage     = 24 N Z machine Ints
round work                = 2 U_block
gate work                 = Theta(NZ)
~~~

The gate adds no persistent storage. Repeated CNOTs between a fixed set of
blocks therefore do not increase memory with gate count. Each gate still
performs full-array XOR, field merge, and buffer clears. With `W` trial
workers, the leading CNOT working set is `2W M_block`, plus small decoded-state
and orchestration buffers.

#### 4.2.4 Consecutive primitive driver

`cnot_primitive_consecutive.jl` packages the eight persistent arrays of one
baseline decoder into `DecoderBlock`. `make_decoder_block(L,Z)` allocates fresh
storage, and `run_cnot_trials` constructs one independently allocated block per
control plus one target block. A round calls `update_block!` once on every
control and once on the target. The calls sample separate noise; the number of
controls does not multiply the target's physical-noise or measurement stream.

`CNOT_INTERVALS` is a comma- or whitespace-separated list of nonnegative,
absolute round counts. A list `[I1,I2,...,I(N+1)]` creates `N` controls and
runs:

~~~text
I1 rounds on C1,...,CN,T; C1 -> T
I2 rounds on C1,...,CN,T; C2 -> T
...
IN rounds on C1,...,CN,T; CN -> T
I(N+1) rounds on C1,...,CN,T
CLEANUP_TIME ideal rounds on all blocks
~~~

For example, a bash job can export `CNOT_INTERVALS="${T},${T},${T}"` for
`T; C1 -> T; T; C2 -> T; T`. If the variable is absent, the driver uses that
two-CNOT schedule with `T=TVAL`, defaulting to `L`. Automatic cleanup remains
`2T`; `CLEANUP_TIME` can override it independently.

`jobs/cnot_primitive_consecutive_initial.sh` defines the editable Bash array
`CNOT_INTERVAL_FACTORS=(1 1 1)`. Each entry resolves independently as
`floor(TVAL * factor)` for every lattice-size task. Factors may be nonnegative
integers or fractions, the array must contain at least two entries, and the
control count is one less than its length. Results are grouped by the requested
factor schedule and repeat index; Julia filenames record the resolved interval
vector.

`jobs/cnot_primitive_consecutive_count_scan.sh` scans an explicit
`CNOT_COUNTS` list rather than an implicit range. The list accepts positive,
unique integers separated by spaces or commas, preserves their specified order
in the Slurm array mapping, and may be set in the script or overridden in the
environment (for example, `CNOT_COUNTS="1 3 8"`). Every interval factor remains
fixed at one, so a selected count `N` produces `N + 1` intervals of `TVAL`
rounds and writes under `cnot_count_<N>`.

Every gate applies the ordinary primitive merge to the same target
`DecoderBlock`. Thus the target's state, correction, syndrome registers,
history, and fields after one gate are the inputs to its next interval and
gate. Controls remain separate throughout. The result records the resolved
interval vector, CNOT count, total noisy rounds, per-control logical-failure
counts, any-control failures, target failures, joint any-control/target
failures, and cleanup failures. Output filenames include
`_seq<N>_I<I1>-...-<I(N+1)>`.

For `N` controls and one target, one worker uses `(N+1) M_block` persistent
decoder state, each round costs `(N+1) U_block`, and each gate costs
`Theta(NZ)`. Storage is linear in the number of live logical blocks and does
not grow with the number of gates applied to the existing target.

### 4.3 Legacy sheet-copy CNOT

#### 4.3.1 State ownership

`2d_windowed_cnot_sheetcopy.jl` stores one complete baseline decoder per
lineage:

~~~text
mutable struct DecoderSheet
    block
    lineage_id
    parent_lineage_id
    created_by_gate
    hist
    fields
    new_fields
    hist_correction
    state_component
    state_correction
    old_synds
    new_synds
end
~~~

`state_component` is that sheet’s contribution to its assigned output
block. Every other array has the same role and shape as its baseline
counterpart. `initial_sheet_set` creates exactly two sheets: control lineage
1 and target lineage 2.

A sheet is “active” if any physical, frame, syndrome, history, correction, or
field array is nonzero. Allocated inactive sheets are not deleted and are still
updated every round.

#### 4.3.2 Gate and round updates

At a control-to-target CNOT, `apply_cnot_x_sheetcopy!`:

1. finds every active sheet currently assigned to the control;
2. deep-copies the full `DecoderSheet`;
3. assigns the copy to the target;
4. gives it a fresh lineage ID and records its parent and gate;
5. appends it without changing existing control or target sheets.

Mutable-array alias checks verify that parent and child do not share storage.
No histories or fields are merged at the gate.

`update_sheets!` then calls the complete legacy `update!` on every allocated
sheet. This has a crucial stochastic consequence: after a CNOT creates two
target sheets, both target sheets independently sample physical noise,
measurement noise, syndromes, histories, fields, and corrections. The model
therefore exposes hidden component syndromes and gives one physical output
multiple post-gate noise channels. It is retained as a legacy algorithmic
comparison, not as the same physical model as the block implementation.

#### 4.3.3 Readout and overhead

Only final readout combines lineages:

~~~text
decoded_state(block) =
    xor over all sheets assigned to block of
        (sheet.state_component xor sheet.state_correction)
~~~

Cleanup succeeds only when every sheet history is empty. Logical testing is
then performed on the two merged output states.

Let `S` be the total allocated sheet count, `S_c` the allocated control-sheet
count, and `S_c_active` the number of active control sheets at a gate. Then:

~~~text
persistent decoder state = S M_block + O(S) lineage metadata
round work                = S U_block
gate memory increase      = S_c_active M_block
gate work                 = Theta(S + (S_c + S_c_active) NZ) in the worst case
~~~

The gate-time expression includes the sheet-list scan, activity scans over
control sheets, and deep copies of active control states. Its coarse upper
bound is `O(SNZ)`. Readout costs `Theta(SN)`; cleanup checks can scan
`Theta(SNZ)` bits.

For one noisy CNOT, the usual counts are:

~~~text
before gate: 2 sheets
after gate:  3 sheets
target:      2 full decoder sheets
~~~

At zero noise, the empty control sheet can be inactive, in which case no copy
is made and the count remains two.

If all sheets are active, a gate updates lineage counts as

~~~text
s_target <- s_target + s_control
s_control unchanged
~~~

Repeated gates in one direction therefore grow linearly when the control count
is fixed. Alternating gate direction produces the Fibonacci recurrence and
exponential-in-gate-count lineage growth. Both memory and per-round decoder
work follow the total allocated sheet count. With `W` trial workers, the
leading working set is `W S M_block`.

The saved sheet-count metrics are:

- `sheetcopy_final_sheet_count_mean`;
- `sheetcopy_final_active_sheet_count_mean`;
- `sheetcopy_max_sheet_count`;
- `sheetcopy_max_active_sheet_count`;
- first-trial total and active count traces.

#### 4.3.4 Physical snapshot CNOT

`2d_windowed_cnot_snapshot.jl` is a separate synchronous prototype derived
from the legacy sheet-copy driver. It implements one ideal X-sector CNOT
between two blocks and rejects a second CNOT or `SYNCH=false`.

Physical and decoder state are separated:

~~~text
PhysicalBlock:
    errors, old_synds, new_synds, saved_correction,
    noise_rounds, measurement_rounds

DecoderHistory:
    history_id, live_block, applies_to,
    hist, fields, new_fields, hist_correction, correction
~~~

Only the two `PhysicalBlock`s receive physical noise, measurement noise, and
syndrome calculation. A live history is attached to one physical block. An
old history has `live_block=nothing` and advances only its stored defects,
fields, and corrections with an empty new front slice.

At the CNOT `c -> t`:

~~~text
errors[t]           xor= errors[c]
saved_correction[t] xor= saved_correction[c]
for every existing history h:
    h.applies_to[t] xor= h.applies_to[c]
~~~

The two existing live histories then become old histories without copying
their arrays. Fresh empty live control and target histories are allocated with
unit `applies_to` vectors. The control syndrome baseline remains its last
measured value. The target baseline becomes the XOR of the last measured
control and target syndromes. No noise or measurement occurs at the gate.

After the gate there are at most four histories before deletion:

~~~text
pre-control:  applies_to = [control,target], old
pre-target:   applies_to = [target],         old
post-control: applies_to = [control],        live
post-target:  applies_to = [target],         live
~~~

An empty old history is folded into `saved_correction` for every selected
output and deleted. Readout XORs the physical error array, saved correction,
and the correction from every remaining history whose `applies_to` bit selects
that block. Cleanup runs live histories with `p=q=0`, old histories with the
history-only rule, and succeeds only when every remaining history is empty.

For one worker, the physical state remains fixed at two blocks. Decoder work
is at most four history updates per round immediately after the gate and falls
as old histories empty. The dominant field storage is at most `4 * 12NZ`
machine integers before deletion. This version has no threshold evidence and
does not yet provide a repeated-gate driver; `applies_to` is present to support
that later extension without a deep-copied lineage tree.

### 4.4 Two-pass causal-junction CNOT

#### 4.4.1 State ownership

`2d_windowed_cnot_twopass.jl` implements one synchronous ideal X-sector CNOT.
It is a standalone derivative of the primitive CNOT lineage and embeds only
the required synchronous baseline memory-decoder helpers. Its CNOT state is
separate:

~~~text
TwopassPhysicalBlock:
    errors, frame, old_synds, new_synds,
    noise_rounds, measurement_rounds

TwopassCNOTState:
    two physical blocks
    one continuous control TwopassHistory
    one TwopassTargetHistory
    cnot_applied
    fixed spatial and temporal decoding weights

TwopassRoundMasks:
    one data mask and one measurement mask per physical block
~~~

The target history owns three fixed Boolean histories and independent field
banks:

~~~text
PRE_CONTROL = stored control observations before the gate
PRE_TARGET  = target observations before the gate
POST_TARGET = observable target observations after the gate
~~~

These are observable spacetime-segment labels, not hidden physical fault
labels. The target also owns a primitive retirement history, two branch-message
buffers, proposal arrays, a frozen `L x L x 3` retirement mask, and the moving
junction depth. Every target spatial proposal updates the one physical target
frame. Different labeled histories never annihilate directly.

#### 4.4.2 Gate and physical channels

Before the gate, the control and target use the ordinary baseline `update!`;
the target data is stored in `PRE_TARGET`. At the gate:

~~~text
errors[target]     xor= errors[control]
frame[target]      xor= frame[control]
old_synds[target]  xor= old_synds[control]
new_synds[target]  xor= new_synds[control]
~~~

The continuous control history is unchanged. Its history and current fields
are copied once into `PRE_CONTROL`, the existing `PRE_TARGET` history is
retained, and `POST_TARGET` is cleared. Scratch fields, proposals, junction
messages, and the retirement history are cleared. The arrays do not alias the
control decoder. No noise, measurement, or syndrome event occurs at the gate.

After the gate, `update_twopass_round!` pre-samples one Bernoulli-`p` edge mask
and one Bernoulli-`q` measurement mask for each physical block, then calls the
ordinary control update once and the custom target update once. The masks are
applied at the inherited physical-noise stage. Callers may instead pass an
explicit `TwopassRoundMasks` and separate noise/decoder RNGs; this is the paired
primitive-comparison interface. If `decoder_rng` is omitted, the round derives
a distinct `Xoshiro` from `noise_rng` only after sampling the four masks.
Decoder back-wall draws therefore cannot change the physical noise tape.
Only the observed target syndrome change is inserted into `POST_TARGET`;
`PRE_CONTROL`, `PRE_TARGET`, and the retirement history receive empty fronts.
Post-CNOT control noise is not supplied to target inference.

#### 4.4.3 Two-pass labeled feedback

The target update is synchronous and ordered as follows:

1. Run `r` inherited field sweeps independently on each labeled history and
   the retirement history. Junction messages are computed from the same
   pre-sweep lane fields, preserving global synchronous propagation.
2. First pass: store one preferred direction for every active labeled defect
   from the frozen histories.
3. Second pass: seed a scratch three-stream field bank from the persistent
   pass-one messages, run `r` synchronous sweeps on the frozen current labeled
   histories, route only the axis selected in pass one, and record the link
   without changing a history. Seeding preserves Lake-like message reach beyond
   one round's `r` sweeps. Junction branches are selected before ordinary
   proposals, and a directly selected pre-gate endpoint is skipped as a source.
4. Select primitive-retirement proposals. From the same frozen histories,
   select a labeled back-wall retirement only when no same-stream or junction
   proposal touches the defect. Incidence includes incoming edges.
5. Apply every labeled, junction, primitive, and retirement proposal in one
   XOR commit. Spatial proposal parity is XORed into the target frame;
   temporal, junction, and retirement operations change only histories.
6. Apply the pre-sampled target physical and measurement masks once, cycle
   every target history once, insert the new event only into `POST_TARGET`, and
   advance the junction depth.

Zero message means no candidate: the defect makes no corrective move and ages
normally. For positive equal minima, the immediate priority is

~~~text
temporal, -x, -y, +y, +x
~~~

There is no reciprocal-match requirement, confidence delay, or retirement for
an ordinary tie. A defect proposes at most one adjacent edge per round. Labeled
legal back-wall motion is deterministic; a wall defect with no legal incident
proposal retires. The primitive retirement history retains the inherited
raw-distance feedback and `0.8` stochastic back-wall rule.

The stored nominal weights are

~~~text
w_p = log((1-p)/p)
w_q = log((1-q)/q)
~~~

with infinite weight at probability zero. They remain fixed during noiseless
cleanup. The implementation multiplies an inherited integer directional
message by the corresponding axis weight at selection time. It does not
replace the inherited message kernel with exact edge-by-edge anisotropic
propagation.

Spatial and temporal movement stays within one stream except at the moving
CNOT junction, where a newer `POST_TARGET` defect may enter either
`PRE_CONTROL` or `PRE_TARGET`. A direct `PRE_CONTROL <-> PRE_TARGET` link is
forbidden. Equal branch costs select `PRE_CONTROL` before `PRE_TARGET`. Once a
post-gate defect crosses, it belongs to only the selected pre-gate stream.

#### 4.4.4 Retirement, cleanup, readout, and interface

The primitive retirement history is not an ordinary ambiguity fallback. For a
frozen labeled back-wall defect `H[i,j,Z,s]`, retirement is selected iff no
selected same-stream or junction edge is incident on that site. The XOR commit
clears the labeled bit and toggles the same coordinate in the retirement
history; it is never copied. Consequently, an occupied endpoint touched by an
incoming lane or capped-junction proposal resolves before retirement, a newly
arriving back-wall defect remains labeled until the next round, and two labels
retiring at one coordinate cancel in the primitive history. The retirement
history receives no direct syndrome stream.

Readout is local:

~~~text
decoded_control = errors[control] xor frame[control]
decoded_target  = errors[target]  xor frame[target]
~~~

Cleanup uses physical `p=q=0` and succeeds only when the control history, all
three labeled target histories, and the retirement history are empty. Cleanup
failure is recorded separately from logical failure. The logical trial fails
if either decoded output has nontrivial winding.

The public estimator is `estimate_twopass_cnot_Ft`, with the same timing and
fixed-sample/accumulate-failures arguments as the primitive estimator. The
guarded driver accepts `MODE=CNOT_Ft` and `MODE=CNOT_DEBUG`; it rejects
`SYNCH=false`, pretty updates, and a second CNOT. `OUTPUT_FILE` is optional; if
absent, `CNOT_Ft` prints results without writing a file.

#### 4.4.5 Overhead and implemented limits

The arrays are allocated at initialization and do not grow with elapsed time.
The control, three persistent target histories, and retirement history use five
field pairs, or `60NZ` machine integers. The reusable three-stream second-pass
field pair adds `36NZ`; persistent and second-pass junction buffers add `8NZ`.
Leading integer storage is therefore `104NZ` per trial, plus Boolean histories,
proposals, the `3N`-bit retirement mask, physical arrays, and container
overhead. Post-gate round work remains
`Theta(rNZ)` with a larger constant from the persistent and fresh routing
sweeps.

The driver implements only two blocks and one gate, so constant overhead under
repeated CNOTs is not established. There is no threshold scan, visualization,
asynchronous path, Z sector, gate noise, or general circuit interface.

### 4.5 Moving Y-junction CNOT

#### 4.5.1 State and gate

`2d_windowed_cnot_yjunction.jl` is a standalone synchronous derivative of the
primitive kernel. It uses one vocabulary throughout: physical information is
stored in block states, while decoding information is stored in lanes.

~~~text
PhysicalBlockState:
    block_id, errors, correction_frame,
    previous_syndrome, current_syndrome,
    data_noise_rounds, measurement_noise_rounds

DecoderLane:
    defects, messages, next_messages, correction_links

YJunctionState:
    physical_blocks, control_decoder, target_decoder

TargetJunctionDecoder:
    pre_cnot_control_lane, pre_cnot_target_lane, post_cnot_target_lane,
    interface_depth, branch_crossing_costs, branch_choices
~~~

Function names follow one verb contract:

- `initialize_*` and `copy_*` construct state;
- `sample_*`, `validate_*`, and `apply_*` manage noise and transformations;
- `compute_*`, `get_*`, and `reduce_*` are non-mutating;
- `update_*`, `select_*`, and `commit_*` are mutating pipeline stages;
- `age_*`, `clear_*`, and `collapse_*` manage the junction lifecycle;
- `is_*`, `has_*`, and `count_*` are state queries.

The ordinary and active-target pipelines use parallel names:

~~~text
ordinary DecoderLane                active TargetJunctionDecoder
compute_decoder_lane_site_messages  compute_target_junction_site_messages
update_decoder_lane_messages!       update_target_junction_messages!
select_decoder_lane_correction_links!  select_target_junction_correction_links!
commit_decoder_lane_correction_links!  commit_target_junction_correction_links!
update_decoder_lane!                update_target_junction!
~~~

`update_yjunction_state!` is the one-round dispatcher. It always calls
`update_decoder_lane!` for the control, then calls either
`update_decoder_lane!` or `update_target_junction!` for the target according to
the runtime type of `target_decoder`.

Before the CNOT, control and target each own one ordinary `DecoderLane`. At the
gate, the target physical arrays transform as

~~~text
errors[target]             xor= errors[control]
correction_frame[target]   xor= correction_frame[control]
previous_syndrome[target]  xor= previous_syndrome[control]
current_syndrome[target]   xor= current_syndrome[control]
~~~

The target lane becomes `pre_cnot_target_lane`; a non-aliased snapshot of the
control decoder's defects and current messages becomes
`pre_cnot_control_lane`; and a fresh empty `post_cnot_target_lane` is
allocated. Next-message buffers and correction links start empty. The
continuous `control_decoder` is unchanged, and the gate creates no noise,
measurement, correction, or artificial defect event.

All target lanes update one shared observable target correction frame. The
copied control lane contains no separate physical state or correction chain.
Exactly one data mask and one measurement mask are sampled per physical block
per round through the `RoundNoiseMasks` interface.

#### 4.5.2 Y-graph message and correction-link rules

At `interface_depth = g`, `post_cnot_target_lane` owns `k <= g`, while both
pre-CNOT lanes independently own `k > g`. The junction starts at `g=0` and
advances once per physical or cleanup round. Unowned lane slices are zero.

Every message sweep is globally Jacobi over this branched topology. The
inherited `3 x 3` candidate plane and 1-norm distance are unchanged. A
post-CNOT cone crossing from `g` to `g+1` evaluates both pre-CNOT lanes and
retains their smallest positive candidate. A pre-CNOT cone crossing toward
`g` evaluates the single post-CNOT lane, so post-CNOT messages advertise into
both branches. The rule applies to all six message components. Only the merged
distance is stored below the junction; zero still means no message.

The two temporal branch costs at the interface are retained from the same
frozen message state as the merged post-CNOT message. If a post-CNOT defect at
`k=g` selects buffer motion, it crosses to exactly one pre-CNOT endpoint. The
smaller positive cost wins, with control first on an equal positive tie. A
defect is never copied. Post-CNOT defects below the interface move within their
lane; pre-CNOT defects retain ordinary one-way aging toward larger `k`.

All ordinary correction links and branch choices are selected from frozen
defects and committed atomically. The XOR parity of spatial correction links
from every target lane updates the one target correction frame. The primitive
priorities and spatial-only `0.8` stochastic back-wall rule are retained.
After feedback, the one observed target syndrome change is inserted only into
`post_cnot_target_lane`.

#### 4.5.3 Collapse, readout, and interface

After each round, all three lanes cycle toward the back wall and `g` advances.
When `g=Z`, the unresolved pre-CNOT evidence is destructively collapsed:

~~~text
post_cnot_target_lane.defects[:,:,Z] xor=
    pre_cnot_control_lane.defects[:,:,Z] xor
    pre_cnot_target_lane.defects[:,:,Z]

post_cnot_target_lane.messages[:,:,Z,spatial,:] = nonzero_minimum(
    post_cnot_target_lane,
    pre_cnot_control_lane,
    pre_cnot_target_lane,
)
~~~

Post-CNOT temporal back-wall messages and scratch buffers are cleared. The
state replaces the transition object with `post_cnot_target_lane`, releasing
both pre-CNOT lanes. Subsequent target rounds use the ordinary lane update.
This is the only provenance-destroying merge and is a heuristic for residual
clusters that survive the complete buffer.

Readout is local:

~~~text
decoded_control = errors[control] xor correction_frame[control]
decoded_target  = errors[target]  xor correction_frame[target]
~~~

Cleanup continues with `p=q=0` until all decoder defects are empty and the
junction has collapsed, subject to the configured cap. Nonempty-decoder
cleanup failures and collapse failures are reported separately. The guarded driver accepts
`MODE=CNOT_Ft` and `MODE=CNOT_DEBUG`, exposes
`estimate_yjunction_cnot_fidelity`, and rejects asynchronous, pretty, or second-gate
use. The scan scripts export an absolute `OUTPUT_FILE` for every array task;
the driver creates its parent directory and writes the standard `### data ###`
and `### params ###` result sections. Fixed-sample runs use `SAMPS` (with
`CNOT_SAMPS` retained as a legacy fallback); without `OUTPUT_FILE`, a direct
driver invocation prints the result without creating a file.

#### 4.5.4 Overhead and implemented limits

Before the gate and after collapse, the control and target use two field pairs,
or `24NZ` machine integers. During the transition, continuous control,
pre-control, pre-target, and post-target use four pairs, or `48NZ` integers.
At depth `g`, field work visits `3Z-g` slice-equivalents per spatial site and
falls back to two ordinary block updates after collapse. The gate costs
`Theta(NZ)`; collapse touches `Theta(N)` wall entries. The transition lasts
exactly `Z` post-gate or cleanup rounds.

The driver implements two blocks and one ideal synchronous X-sector gate. It
has no repeated-gate schedule, asynchronous update, visualization, Z sector,
gate noise, or matched finite-size scan.

### 4.6 Two-sector depolarizing primitive driver

Design and staging: `plans/xz_noise_hub_cnot.md`. Stage 1 (sectors, noise,
CNOT round, memory and consecutive schedules) and the Stage-2 hub schedule,
frame snapshots, and scan scripts are implemented.

#### 4.6.1 Sectors and state

`cnot_primitive_xz.jl` gives every logical block two sectors.

- The X sector stores X errors in the primal edge indexing of Section 2.1.
  Its syndrome is the vertex parity `get_synds`, and its logical test is
  `detect_logical_error`.
- The Z sector stores Z errors on the dual lattice (dual vertex `(i,j)` is the
  plaquette with lower-left corner `(i,j)`) through the edge bijection

  ~~~text
  sigma(i,j,1) = (i, j-1, 2)        sigma(i,j,2) = (i-1, j, 1)        (mod L)
  ~~~

  so the same `get_synds`, `detect_logical_error`, and decoder kernel serve
  both sectors.

| Type | Contents |
| --- | --- |
| `SectorState` | `errors`, `frame` (`L x L x 2 BitArray`), `old_synds`, `new_synds` (`L x L BitArray`) |
| `DecoderLane` | `hist` (`L x L x Z Bool`), `hist_correction` (`L x L x Z x 3 Bool`), `fields`, `new_fields` (`L x L x Z x 3 x 2 Int`), with the meanings of Section 3.1 |
| `LogicalBlock` | X sector and Z sector, each a `SectorState` plus a `DecoderLane` |
| `KernelContext` | Per-worker `L`, `Z`, `r`, wrap tables, and uniform-draw buffers |

#### 4.6.2 Noise model and round order

The scan parameter `PVAL = p` equals the two-qubit gate error rate when
`P2_RATIO = 1`. The hybrid driver uses the following rates.

| Channel | Total probability | Per Pauli |
| --- | --- | --- |
| two-qubit depolarizing after each CNOT | `p2 = P2_RATIO * p` (default `P2_RATIO = 1`: `p`) | `p2/15` |
| single-qubit depolarizing, every round | `p1 = P1_RATIO * p` (default `P1_RATIO = 0.1`) | `p1/3` |
| measurement flip, every syndrome bit | `q = QRAT * p` (default `QRAT = 1`: `p`, the two-qubit gate error rate) | - |

One ordinary round of a live block:

1. decode each sector: legacy steps 1-6 of Section 3.2.2 (`decode_step!`);
2. single-qubit depolarizing: one uniform draw per edge `e`; X, Y, Z each
   with probability `p1/3`; `x[e] ^= (X or Y)` and `zdual[sigma(e)] ^= (Z or Y)`;
3. measure each sector: legacy steps 8-10 (`measure_and_insert!`), with
   Bernoulli(`q`) flips on every syndrome bit.

The ordinary data flip rate in each sector is `η = 2p1/3` per round. X and Z
flips are correlated with `P(both) = p1/3`. At the default ratio, `p1_of`
still divides by ten to preserve the previous floating-point result and
`η = p/15`. At `P1_RATIO = 1.5` and `QRAT = 1`, each sector has the X-only
baseline's marginal rates `η = q = p`. The two-sector block failure rate
includes failures in either sector. Use only `hub_x_failures` for the
baseline check. All ratios must be nonnegative and all probabilities in
`[0,1]`. Failure-based stopping rejects zero effective noise, including
memory with `P1_RATIO = QRAT = 0` even if `p2 > 0`.

Previous convention, used by every result in Sections 5.2.8-5.2.10
(`results/cnot_primitive_xz/{stage1,hub,memory}/`): `p` was the single-qubit
total (X, Y, Z each `p/3`), `q = QRAT * p = p`, and `p2 = P2_RATIO * p` with
default `P2_RATIO = 10`. Such a point at `p_old` is the current convention at
`p = 10 p_old`, `QRAT = 0.1`, and `P2_RATIO` divided by 10 (10 becomes 1).
Current-convention scans write to `results/cnot_primitive_xz/p_2q/`.

A CNOT round (control C, target T) runs steps 1 and 2 on both blocks, then:

1. unless `GATE_MODE=idle`, the ideal transversal CNOT on the physical errors
   (`x_T ^= x_C`, `zdual_C ^= zdual_T`) and the decoder rule of Section 4.6.3;
2. the two-qubit depolarizing channel: for each pair (`e` in C, `e` in T),
   with probability `p2`, one of the 15 non-identity two-qubit Paulis, drawn
   uniformly;
3. step 3 on both blocks.

The round's data noise comes before the gate and is copied by it. Gate-noise
marginals per sector: C only, T only, and both each occur with probability
`4 p2 / 15`. `GATE_MODE=idle` skips the gate and the decoder rule, and
`P2_RATIO` controls the two-qubit channel independently (`P2_RATIO = 0`: no
gate noise).

#### 4.6.3 Mirrored primitive rule

`merge_primitive!(dst, src)` is the primitive map of Section 4.2.2 without
the physical error array:

- `frame`, both syndrome registers, and `hist` are XORed into `dst`;
- `fields` are merged by `nonzeromin`;
- both `new_fields` are zeroed and both `hist_correction` arrays cleared.

A CNOT `C -> T` applies `merge_primitive!(T.x, C.x)` and
`merge_primitive!(C.z, T.z)`. The first post-gate event in the absorbing
decoder is therefore `S_dst(t) xor S_src(t) xor S_dst(t+1)`, and the
provenance loss of Section 4.2.2 now occurs in both directions.

Buffer invariant: (column parity of `hist`) xor `synd(frame)` = last measured
syndrome. It is linear, so the merge preserves it, and the cleanup assertion
(empty buffers imply a syndrome-free decoded state) holds in both sectors.

#### 4.6.4 Schedules and engine

A `Schedule` lists blocks, each with a role (`:hub` or `:partner`), a partner
index, and a lifetime `[first_round, last_round]`, plus
`CnotEvent(round, control, target)` entries. `compile_schedule`:

- checks every event (both blocks live; no block in two events in one round);
- precomputes per-round spawn, live, retire, and event lists;
- assigns static pool slots.

`run_trial!` executes each round as follows:

1. reset spawned blocks;
2. decode all live blocks;
3. apply data noise to all live blocks;
4. run the CNOT events in order;
5. measure all live blocks;
6. clean up and read out every block whose last round it is.

Implemented schedules:

| Builder | Structure |
| --- | --- |
| `memory_schedule(T)` | One block, `T` rounds. |
| `consecutive_schedule(intervals; hub_role=:target)` | Hub and `N` partners live on rounds `1 : sum(intervals) + N`; CNOT `j` happens at round `I1 + ... + Ij + j`. This is the `cnot_primitive_consecutive.jl` structure plus one CNOT round per gate. `hub_role=:control` reverses the gate direction. |
| `hub_schedule(d, N, k; hub_role=:target)` | CNOT `j` happens at round `tau_j = d + 1 + (j-1)(k+1)`. The hub lives on `[1, tau_N + d]` and partner `j` on `[tau_j - d, tau_j + d]`: `d` ordinary rounds, its CNOT round, `d` ordinary rounds, then readout. `N = 1` is identical to `consecutive_schedule([d, d])`, trial for trial. Scans use the same `k` at every `L` and `N = c d`, so the gate density `1/(k+1)` and the aspect ratio are fixed. At most `floor(2d/(k+1)) + 1` partners are live at once, so the pool holds `d + 2` blocks at `k = 1`. |

#### 4.6.5 Logical-frame snapshots (own faults)

Logical errors propagate through the CNOTs. In the hub circuit with the hub as
target, a partner's pre-gate X logical errors reach the hub, and the hub's Z
logical errors reach every later partner. A block's final readout therefore
also contains other blocks' faults. Example (`L = 13`, `p = 0.5%`, `k = 1`,
`N = 13`, 5332 trials): partner Z failures grow with partner index, 29 to 339,
while their own Z faults rise from 29 to 70-98 over the first five partners and
stay there.

With `track_frames` (`TRACK_FRAMES`, default on for `SCHEDULE=hub`), every
propagating CNOT first takes snapshots of the two source sectors (control X,
target Z):

1. copy the sector into a scratch sector;
2. complete its round with a perfect measurement;
3. run ideal cleanup rounds until its buffer is empty (at most
   `CLEANUP_TIME`);
4. add the winding parities of `errors xor frame` to the receiving block's
   inherited bits.

At readout, `own = final xor inherited` per sector. Own faults include the
effect of decoding an absorbed history. Snapshots draw from a separate
`Xoshiro(hash((SEED, worker, :frames)))` stream, so the simulated trajectory
is bit-identical with and without them. Cost: about 2% of runtime.

In the example above:

- the partners' own Z failures are flat across index, between 120 and 155;
- trials with any own fault (1602) match failed trials (1601).

#### 4.6.6 Cleanup, readout, failure, and output

`cleanup_and_readout!` runs up to `CLEANUP_TIME` rounds (default `2 TVAL`)
with `p = q = 0`. It runs at least one round and stops once both buffers are
empty. It then takes the winding parities of `errors xor frame` in each
sector. A block fails if either sector winds; a trial fails if any block
fails. Cleanup failure is recorded separately and not ORed in.

Counts:

- trials, failures, and cleanup failures;
- hub failures: any sector, X, Z, per winding bit, and cleanup;
- partner failures: summed over partners, X, Z, cleanup, and by partner
  index;
- trials with any partner failing, and joint hub-and-partner failure trials;
- `partner_trials = N * trials`;
- with frame snapshots: own failures per block and sector (partners also by
  index), trials with any own fault, and snapshot cleanup failures.

Stopping is set by `STOP_MODE`: `trials` (`MAX_TRIALS`), `failures`
(`ACC_ERRORS`), or `capped` (whichever comes first). `STOP_COUNT` sets which
failures `ACC_ERRORS` counts: `any` (failed trials, the default) or `hub` (the
hub block's final failures, for target-only statistics). Quotas are split
across workers. Worker `w` uses `Xoshiro(hash((SEED, w)))`; `SEED` is drawn and
recorded when not given, and a given seed with the same worker count
reproduces the run.

Each result file has a `### data ###` section (`Ft = 1 - fail_rate`,
`fail_rate`, the counts above) and a `### params ###` section (all parameters,
the resolved schedule, the seed). Files are named
`2d_XZ_<schedule>_<rule>_<gate>_p<p>_qrat<r>_P2r<r>_L<L>_Z<Z><schedule tag><stop tag>.txt`.
A nondefault `P1_RATIO` inserts `_P1r<ratio>` immediately before `_L`.
The record always contains the ratio and resolved `p1`. The stop tag
starts with `_hubfail` instead of `_fail` when `STOP_COUNT=hub`.

Environment variables: `SCHEDULE` (`memory`, `consecutive`, or `hub`), `LVAL`,
`LOGZ`, `ZVAL`, `PVAL`, `P1_RATIO`, `QRAT`, `P2_RATIO`, `RVAL`, `GATE_MODE`, `CNOT_RULE`
(`primitive`), `TVAL` (default `L`), `MEMORY_ROUNDS`, `CNOT_INTERVALS`
(default `TVAL,TVAL`), `HUB_ROLE`, `CLEANUP_TIME`, `STOP_MODE`, `STOP_COUNT`, `ACC_ERRORS`,
`MAX_TRIALS`, `TRIAL_PARALLEL`, `SEED`, `OUTPUT_FILE` or `OUTPUT_DIR`,
`VERBOSE`. Also `CNOT_COUNT` (hub, default `TVAL`), `GAP_ROUNDS` (hub, a
nonnegative integer, default 1), `TRACK_FRAMES` (`auto`: on for `hub`), and
`OUT_ADJ` (filename suffix, e.g. `_rep3`). `SYNCH=false` is rejected.

Scan scripts (`jobs/` holds shell scripts only). Local runs call the driver directly with these variables, e.g.
`SCHEDULE=hub GAP_ROUNDS=1 LVAL=9 PVAL=0.005 STOP_MODE=capped STOP_COUNT=hub ACC_ERRORS=1500 MAX_TRIALS=10000 OUTPUT_DIR=results/cnot_primitive_xz/p_2q/hub/k_1/NL julia --threads=8 cnot_primitive_xz.jl`.

| Script | Purpose |
| --- | --- |
| `jobs/cnot_primitive_xz_hub_full_scan.sh` | Slurm array over `(repeat, L, p, N)` for the cluster, same design and output layout (`OUTPUT_DIR`, default `results/cnot_primitive_xz/p_2q/hub`; `P2_RATIO = 1`): `GAP_ROUNDS` and `L_LIST` (lists, default `0 1 2 5 10` and `5 7 9 13 19`; each gap, and within it the sizes `L <= 13` and `L > 13`, is submitted as its own array with its own default grid, chunking, and time limit; `MAX_CONCURRENT` applies per array), `CNOT_COUNTS` as multiples of `d = L` (default `L 2L`), `d = L` always, `OUT_ADJ=_rep<r>` when repeating, and a fixed 10^5 trials per point (`STOP_MODE=trials`; `capped` with `ACC_ERRORS` and `STOP_COUNT` remains available). Each point's 10^5 trials are split into `NREPEATS` tasks (default 2 when every `L <= 13`, 4 otherwise; files `_rep<r>`, summed by the loader), each on 16 CPUs: 24 tasks per `p` value (16 for `L <= 13`, 8 for `L = 19`), so a gap's default grid is 888-1224 tasks (over 1000 for every gap but `k = 10`) and all five 5376; under a per-user job limit, submit gaps separately and pass only new values in `P_LIST`. (The previous-convention scan used 4 and 8 tasks of 8 CPUs.) Time limit per task: 3 h (`L <= 13`) or 8 h, scaled with the trials and threads per task if those are changed, at most 36 h; `SBATCH_TIMELIMIT` overrides. On RCC the slowest task (`k = 10`, `N = 2L`) took 59 min at `L = 13` and 2.3 h at `L = 19`, against estimates of 75 min and 3.1 h from local timings. Default `p` grids have two parts. First, 25 values around each gap's initial-scan estimate `c` (the degree-2 fit over `L = 5, 7, 9`, Section 5.2.11, rounded to 0.02%: 1.48, 1.84, 2.08, 2.26, 2.36% for `k = 0, 1, 2, 5, 10`): 0.02% steps over `c ± 0.2%` plus `c ± 0.3%` and `± 0.5%`. Second, two fine bands at 0.02% steps set from the 13/19 crossings of those 25 values (Section 5.2.12; interpolated in `log P`, `N = L` and `2L`): one from 0.14% below the lowest target or X crossing to 0.14% above the highest, and one likewise around the Z crossings. The target, X and Z then each have 5 points on each side within ±0.1% of their crossings (at least 4 if a crossing moves by up to 0.06%), and the fine steps run continuously from the X band to the Z band: 1.04-1.98%, 1.36-2.34%, 1.56-2.40%, 1.80-2.60%, 2.00-2.68% for `k = 0, 1, 2, 5, 10`. That makes 37-51 values per gap (224 in all); grids of different gaps overlap only partly. Other `k` (including 3) need `P_LIST`. To extend an existing scan, pass only the new points in `P_LIST`, because resubmitting a default grid reruns every point; e.g. `L_LIST=19 GAP_ROUNDS="0 1 2 5 10"` adds `L = 19` on the full grids. |
| `jobs/cnot_primitive_xz_hub_initial_scan.sh` | Coarse initial scan that locates a new gap's threshold: for each gap in `GAPS` (default `0 1 2 5 10`) it submits `jobs/cnot_primitive_xz_hub_full_scan.sh` with `L = 5, 7, 9`, `N = L`, 12 values of `p` from 0.6% to 3.5% (around a coarse local probe of the current convention: `k = 1` crosses at 1.6-1.8% for `L = 5, 7, 9`, memory at 2-3%), and 1000 hub failures or 10^4 trials per point. Its jobs and logs are named `cnot_primitive_xz_hub_initial_scan`, with one point per task on 4 CPUs and a 30 min limit (set through `SBATCH_JOB_NAME`, `SBATCH_OUTPUT`, `SBATCH_ERROR`, `SBATCH_TIMELIMIT`); the slowest default point was estimated at about 8 min and took under 5 min on RCC. Results go to `results/cnot_primitive_xz/p_2q/hub/k_<k>/NL/`; `hub_initial_scan_summary(root, k)` in `notebooks/analysis_utils.py` then gives A's failure probability per `(L, p)` and sector, the pairwise crossings of consecutive sizes (last + to - sign change), `p_c` from the largest pair, and a suggested `P_LIST` (0.5, 0.65, and 1.5 `p_c`, plus steps of about 7.5% of `p_c` over 0.8-1.25 `p_c`) as a ready scan command. On the existing (previous-convention) data it gives 0.349% (`k = 0`), 0.521% (`k = 1`, `L = 11/13`), and 0.540% (`k = 3`). Current-convention results: Section 5.2.11. |
| `jobs/cnot_primitive_xz_hub_large_L_test.sh` | Larger-`L` test of the drift of the hub crossings (Section 5.2.12; results in Section 5.2.13) at one gap: for each size in `L_LIST` (default `27 39`) it submits `jobs/cnot_primitive_xz_hub_full_scan.sh` with `GAP_ROUNDS=5`, `N = L`, a fixed 10^5 trials per point, and 0.02% steps over 1.76-2.14% (20 values at both sizes), one array per size. A power law through the 5/7, 7/13 and 13/19 crossings puts the target's 19/27 and 27/39 crossings at 1.97% and 1.93% (13/19: 2.04%), or at 1.92% and 1.81% if the drift does not slow. The target and X have at least 4 values on each side within ±0.1% of their 19/27 crossings in either case or if the drift stops, and so does the target's 27/39 crossing unless the drift does not slow. Results go to `results/cnot_primitive_xz/p_2q/hub_large_L/k_5/NL/`; the `L = 19` data are the full scan's, whose grid has every value but 1.78%. Jobs and logs are named `cnot_primitive_xz_hub_large_L_test` (`SBATCH_JOB_NAME`, `SBATCH_OUTPUT`, `SBATCH_ERROR`, `SBATCH_TIMELIMIT`). Tasks run on 16 CPUs: 10 of 10^4 trials per point at `L = 27` and 20 of 5000 at `L = 39` (200 and 400 tasks), with limits of 5 h and 10 h scaled with the trials and threads per task (at most 36 h). A trial took 1.3, 5.5 and 27 CPU-s at `L = 19, 27, 39` on 8 local threads (`p = 1.94%`); scaled by RCC's 2.5 CPU-s at `L = 19`, that is about 11 and 53 CPU-s on RCC, 1.9 h and 4.6 h per task, and 5,900 and 29,000 CPU-h in all. On RCC it took 10.2 and 46 CPU-s per trial (medians), 1.8 h and 4.0 h per task (longest 2.4 h and 5.0 h), and 5,650 and 25,900 CPU-h. Other sizes need `NREPEATS` and `SBATCH_TIMELIMIT`, other gaps `P_LIST`. |
| `jobs/cnot_primitive_xz_hub_buffer_depth_test.sh` | Coarse test of whether a deeper buffer stops the drift of the hub crossings (Section 5.2.13; results in Section 5.2.14: 2,580 CPU-h on RCC for the default grid, and 3,370 CPU-h for the `P_LIST` runs that extend every size and depth to 2.86%; `L = 39` in Section 5.2.17: 22,300 CPU-h for the 12 values at `c = 1.5, 2, 3` and 2.26-2.86% at the default depth): for each depth factor `c` in `DEPTH_FACTORS` (default `1.5 2 3`) and each size in `L_LIST` (default `5 7 9 13 19 27`; `L = 39` runs if listed) it submits `jobs/cnot_primitive_xz_hub_full_scan.sh` with `ZVAL = ceil(c log_1.5 L)` (`c = 1.5`: Z = 6, 8, 9, 10, 11, 13, 14; `c = 2`: 8, 10, 11, 13, 15, 17, 19; `c = 3`: 12, 15, 17, 19, 22, 25, 28), `GAP_ROUNDS=5`, `N = L` and a fixed `TOTAL_TRIALS` per point (default 2 * 10^4), one array per `(L, c)`; everything else is the full scan's. Grid: 1.76, 1.86, 1.96, 2.06, 2.14% at every size, plus 2.26, 2.36, 2.46, 2.56% for `L <= 19`. Every value has default-depth data (full scan, large-L test), which is not rerun. Results go to `results/cnot_primitive_xz/p_2q/hub_buffer_depth/k_5/NL/` (file names carry `_Z<depth>`); jobs and logs are named `cnot_primitive_xz_hub_buffer_depth_test`. A trial costs about `Z / Z_default` times the default depth's (8 local threads, `c = 2`: 2.6, 10.7 and 53 CPU-s at `L = 19, 27, 39`, against 1.3, 5.5 and 27). Tasks run on 16 CPUs, one per point for `L <= 19`, 2 of 10^4 trials at `L = 27` and 4 of 5000 at `L = 39`, with limits of twice the RCC default-depth median scaled by `Z / Z_default` and the trials and threads per task (at least 1 h, at most 36 h; 16 h at `L = 39`, `c = 2`). By default 165 tasks and about 2,700 CPU-h, two thirds at `L = 27` (about 4.9 h per task at `c = 3`); `L = 39` adds 60 tasks and about 7,800 CPU-h. Other sizes need `NREPEATS` and `SBATCH_TIMELIMIT`, other gaps `P_LIST`. |
| `jobs/cnot_primitive_xz_hub_cleanup_time_test.sh` | Coarse test of whether a longer ideal cleanup changes the hub crossings (Sections 5.2.12-5.2.14; results in Section 5.2.15: 890 CPU-h on RCC for the default grid, and 480 CPU-h for the `P_LIST` runs that add 2.26-2.56% at `L = 27`): for each cleanup factor `f` in `CLEANUP_FACTORS` (default `4 8`), depth factor `c` in `DEPTH_FACTORS` (default `1`, the default depth) and size in `L_LIST` (default `5 7 9 13 19 27`; `L = 39` runs if listed) it submits `jobs/cnot_primitive_xz_hub_full_scan.sh` with `CLEANUP_TIME = ceil(f L)` (default `2L`, not rerun), `ZVAL = ceil(c log_1.5 L)`, `GAP_ROUNDS=5`, `N = L` and a fixed `TOTAL_TRIALS` per point (default 2 * 10^4), one array per `(L, c, f)`, on the buffer-depth test's grid, task sizes and limits. Results go to `results/cnot_primitive_xz/p_2q/hub_cleanup_time/cleanup_<f>L/k_5/NL/` (one directory per `f`, since file names do not carry the cleanup time); jobs and logs are named `cnot_primitive_xz_hub_cleanup_time_test`. Cleanup stops once both buffers are empty, so only trials whose hub cleanup is unfinished after `2L` rounds can change, and run time stays about the default's: at the default depth over 1.76-2.14% these are at most 8.5e-4 of trials for `L <= 19`, 4e-4 to 2.9e-3 at `L = 27` and 2.3e-3 to 1.4e-2 at `L = 39`, below the 1.7e-3 standard error of a 6% rate over 2 * 10^4 trials for `L <= 27`; with deeper buffers up to 3.1e-2 (`L = 5`, `c = 3`, where `Z = 12 > 2L`). At `c = 1` each `f` is 55 tasks and about 440 CPU-h; `L = 39` adds 20 tasks and about 1,300 CPU-h per `f`. |
| `jobs/cnot_primitive_xz_hub_linear_depth_test.sh` | Coarse test of a buffer depth that grows linearly with `L` (Section 5.2.14; results in Section 5.2.16, 2,950 CPU-h on RCC; `L = 39` in Section 5.2.17, 16,700 CPU-h): for each slope `a` in `DEPTH_SLOPES` (default `0.5 0.75`) and each size in `L_LIST` (default `5 7 9 13 19 27`; `L = 39` runs if listed) it submits `jobs/cnot_primitive_xz_hub_full_scan.sh` with `ZVAL = max(ceil(log_1.5 L), ceil(a L))`, never shallower than the default (`a = 0.5`: Z = 4, 5, 6, 7, 10, 14, 20 at `L = 5-39`; `a = 0.75`: 4, 6, 7, 10, 15, 21, 30), `GAP_ROUNDS=5`, `N = L` and a fixed `TOTAL_TRIALS` per point (default 2 * 10^4), one array per `(L, a)`, on the buffer-depth test's 12-value grid (1.76-2.86%) with its task sizes and limits. A depth the buffer-depth test already ran on that grid (`L <= 27`) is skipped unless `P_LIST` is set, so by default `a = 0.5` runs `L = 19, 27` and `a = 0.75` runs `L = 7, 9, 27`; a depth two slopes share is submitted once. Results go to `results/cnot_primitive_xz/p_2q/hub_linear_depth/k_5/NL/` (file names carry `_Z<depth>`); jobs and logs are named `cnot_primitive_xz_hub_linear_depth_test`. By default 84 tasks and about 2,900 CPU-h, over 90% at `L = 27`; `L = 39` adds 48 tasks per slope, about 6,200 CPU-h at `a = 0.5` and 9,300 CPU-h at `a = 0.75` (8 and 12 h per task). |
| `jobs/cnot_primitive_xz_memory_full_scan.sh` | Memory reference under the same noise model: Slurm array over `(repeat, L, p, T)` with `SCHEDULE=memory`, `T = c d` (`T_MULTIPLES`, default `1 2`), `L = 5-13`, 13 values of `p` (0.9%, 1.2%, 1.4-2.3% in 0.1% steps, 2.7%, around the Stage-1 estimate of 1.77% under the previous convention, not yet re-centered), and a fixed 10^5 trials per point, one task per point on 4 CPUs; time limit 1 h (`L <= 13`) or 3 h, scaled like the hub full scan (the slowest point was estimated at about 22 min at `L = 13`, 80 min at `L = 19`; on RCC the `L <= 13` tasks took at most 15 min). Writes `results/cnot_primitive_xz/p_2q/memory/T<c>d/`. |
| `jobs/cnot_primitive_xz_memory_depth_test.sh` | Memory depth test under the current convention (results in Section 5.2.18, 817 CPU-h on RCC): whether the memory, with no CNOT, shows the hub's fall of the crossings with size and its need for a depth that grows with `L` (Sections 5.2.13-5.2.17). For each size in `L_LIST` (default `5 7 9 13 19 27 39`) it submits `jobs/cnot_primitive_xz_memory_full_scan.sh` once per depth, with `ZVAL` at the hub tests' depths: the default `ceil(log_1.5 L)` and `max(ceil(log_1.5 L), ceil(a L))` for each slope `a` in `DEPTH_SLOPES` (default `0.5 0.75`), a depth two rules share submitted once (16 depths over `L = 5-39`). One block, `T = 2d` noisy rounds (`T_MULTIPLES`, default `2`), the default `2d` ideal cleanup, single-qubit noise `0.1p` and `q = p`; 17 values of `p`, 1.8-3.4% in 0.1% steps, at every size and depth (a local probe put the crossings near 3.0-3.1% at 5/9 and 9/13 and below 3% at 19/27 and 27/39); a fixed `TOTAL_TRIALS` per point (default 2 * 10^4), one task per point (`NREPEATS`), 4 CPUs for `L <= 27` and 16 above. Limits: three times an RCC cost estimate (the probe's local time per trial at `p = 3%` times the hub's RCC/local ratio, 1.75: 0.03, 0.10, 0.33 and 1.2 CPU-s per trial at `L = 13, 19, 27, 39` at the default depth, scaled by `Z / Z_default`), at least 1 h, at most 36 h. Results go to `results/cnot_primitive_xz/p_2q/memory_depth/T<c>d/` (file names carry `_Z<depth>` and `_T<rounds>`); jobs and logs are named `cnot_primitive_xz_memory_depth_test`. By default 272 tasks and about 900 CPU-h, three quarters at `L = 39`. |

#### 4.6.7 Kernel and overhead

The kernel reproduces the synchronous branch of legacy `update!` bit for bit:
same arithmetic, tie order, and back-wall draw order. It allocates nothing
per round:

- explicit cone loops replace `onesite_field_update`;
- explicit shifts replace the overlapping `copyto!` calls;
- preallocated uniform buffers replace `rand(L,L,...)`.

Measured single-thread time per sector-round on the development machine:

| L | 5 | 9 | 13 | 19 |
| --- | ---: | ---: | ---: | ---: |
| New kernel (ms) | 0.025 | 0.107 | 0.26 | 0.63 |
| Literal port of the legacy kernel (ms) | 0.10 | 0.42 | 1.06 | 2.62 |

That is about 4x faster at every size.

One block holds two lanes; histories are `Bool` arrays rather than packed
bits, so the leading cost is `24NZ` machine integers per block. The pool holds
the largest live set (`N+1` blocks for `consecutive`). Each round costs
(live blocks) x 2 lanes x `U_block`.



#### 4.6.8 Hybrid noise diagnostics

[`jobs/cnot_primitive_xz_noise_ratio_scan.sh`](../jobs/cnot_primitive_xz_noise_ratio_scan.sh)
defines the six fixed-trial grids for [the December 11 diagnostics](../plans/meeting_12_11_plan.md#3-hybrid-diagnostics).
The run name selects the noise ratios and schedule. Each point calls
[`cnot_primitive_xz.jl`](../cnot_primitive_xz.jl) with synchronous updates,
`r = 3`, the primitive rule and up to `2L` ideal cleanup rounds.

| Run | Schedule | `P1_RATIO` | `QRAT` | `q/η` |
| --- | --- | ---: | ---: | ---: |
| M1check | Memory, `T = L` | 1.5 | 1 | 1 |
| M1 | Memory, `T = 2L` | 1.5 | 1 | 1 |
| M1.5 | Memory, `T = 2L` | 1 | 1 | 1.5 |
| M15 | Memory, `T = 2L` | 0.1 | 1 | 15 |
| Hprev | Target hub | 0.1 | 0.1 | 1.5 |
| Hhom | Target hub | 1 | 1 | 1.5 |

Both hub runs use `d = N = L`, gap 5, frame tracking and `p2 = p`.
Matching `p_prev = 10 p_hom` holds ordinary data and measurement noise
fixed. The measurement-ratio study compares the three memory runs at
`T = 2L`. The hub lasts `8L - 5` rounds, so M1.5 provides a reference
for the trend at fixed aspect ratio, without matching duration.

From the repository root, preview the Hprev grid or run a small M1 grid locally.

```bash
job=jobs/cnot_primitive_xz_noise_ratio_scan.sh
L_LIST="19 29" NREPEATS=10 bash "$job" Hprev --dry-run
BATCH=example L_LIST="5 7" P_LIST="0.013 0.015 0.017" TOTAL_TRIALS=200 THREADS_PER_TASK=4 bash "$job" M1 --local
```

- On RCC, `bash "$job" Hprev` submits one array for the selected grid.
  For direct `sbatch`, create `logs/` first and use **one-based** indices,
  from 1 through the number printed by `bash "$job" Hprev --count` with
  the same environment. The order is size, depth, rate, then repeat.
  Each task uses 8 CPUs and an 8-hour limit by default. The shell submission
  wrapper limits concurrency to 20 tasks by default. Split large grids
  by size or rate to stay below 1,000 tasks per array.
- `L_LIST` defaults to 5, 7, 11 or to 5, 7, 13, 19 for M1check.
  `P_LIST` overrides each run's grid in its own `p` units. `DEPTH` accepts
  `default`, `linear` (the larger of default and `ceil(L/2)`) or `both`.
  Shared depths run once. `NREPEATS` splits `TOTAL_TRIALS` (default 20,000)
  exactly. The seed depends on `SEED_BASE` (default 12112026), run, size,
  depth, rate and repeat. Change `SEED_BASE` for independent additional
  trials at an existing point. Keep Julia version and worker count fixed
  to reproduce counts.
- Files go under `results/cnot_primitive_xz/p_2q/noise_ratio/<run>/<BATCH>/`
  with `BATCH=scan` by default. `OUTPUT_DIR` overrides the root before
  `<run>/<BATCH>/`. Existing output paths are rejected. Use `--dry-run`
  to list the paths even when the results already exist.
- [The analysis notebook](../notebooks/cnot_primitive_xz_noise_ratio_analysis.ipynb)
  opens on the RCC scan with the X-only pilot check shown separately.
  Run `python notebooks/noise_ratio.py --batch rcc1` in the notebook
  environment for the command-line report. Use `--batch pilot` for the pilot.
  [The shared analysis code](../notebooks/noise_ratio.py) selects one batch
  and one depth rule (`--linear` for the linear rule). It sums counts from
  independent repeats at the 12 odd primes from 3 to 41 or the sizes given
  by `--sizes`. The raw `L = 2` files remain outside the default analysis.
  It checks schedule, noise, depth, cleanup and fixed-trial metadata. It rejects
  duplicate seeds at the same point. By default it also reads compatible
  M1.5, M15 and Hprev results from Sections 5.2.10, 5.2.18 and 5.2.9,
  converting only old Hprev scan rates by a factor of ten. `--no-archive`
  excludes these. The X-only reference comes from the fixed-trial
  `results/baseline/ft/buffer_scan/update_1L_cleanup_2L_buffer_1xlog1.5L` grid.
- `--output <new-directory>` saves counts and rates, matched comparisons,
  crossings and figures. CSV probabilities are fractions. For adjacent
  available sizes, use common grid points below 7/8 of saturation in
  both sizes (15/16 for blocks, 3/4 for sectors, 1 for any control
  failing in a trial). Interpolate the last
  positive-to-nonpositive change of smaller minus larger failure rate.
  As in the hub drift notebook, resample binomial counts 400 times and
  report the 16th and 84th percentiles. Bounds outside the grid appear
  as signed infinities in CSV, unresolved estimates as NaN. Neighboring
  crossings share a size and their errors are correlated.
- Crossing tables retain the last crossing and record its sampled bracket,
  the number of downward changes, a subsequent reversal and whether the
  bracket exceeds twice the median spacing of the retained grid. Plots
  use dashed brackets for wide gaps and crosses for reversals.
  `wide_crossings.csv` compares 7/13, 13/19, 19/29 and 29/41. Relative
  plots divide each block crossing and its bounds by the measured 7/13
  value. `fixed_rates.csv` follows the sampled rate nearest each run's
  13/19 block crossing.

## 5. Comparison and Evidence

### 5.1 Overhead and information flow

The following table compares one trial worker. Multiply trial-local state by
the active worker count for threaded scans.

| Model | Full decoder states | Post-gate target information | Persistent state | Round work | Repeated-gate growth |
| --- | ---: | --- | --- | --- | --- |
| Baseline | 1 | Not applicable | `M_block` | `U_block` | None |
| Primitive | 2 | One merged history; fields compressed with `nonzeromin` | `2 M_block` | `2 U_block` | No gate-count growth |
| Sheet-copy | `S` | Separate hidden target and copied-control decoder sheets | `S M_block + O(S)` | `S U_block` | Full-state lineage recurrence; alternating gates can grow as Fibonacci |
| Snapshot | 2 physical blocks, up to 4 histories | Separate pre-/post-gate histories; only observable blocks are measured | Up to about `4 M_block` before old-history deletion | Up to `4 U_block`, falling as old histories empty | Repeated driver not implemented; `applies_to` avoids deep-copy routing |
| Two-pass | 2 physical blocks, 1 control history, 3 target streams, 1 retirement history | Separate causal streams joined by label-aware temporal edges | `104NZ` leading integer words plus Boolean state | `Theta(rNZ)` with persistent and fresh route sweeps | Repeated driver not implemented; fixed one-gate allocation |
| Y-junction | 2 physical blocks; 1 control lane and transient 3-lane target | Two pre-gate branches meet one unlabeled post-gate field on a full local Y graph | Peak `48NZ` integer words, returning to `24NZ` after `Z` rounds | At most `3U_block`, falling to `2U_block` | Repeated driver not implemented; one-gate branches are released at collapse |
| Block | 2 | One observable XOR-combined history; target fields rebuilt | `2 M_block + O(A)` metadata | `2 U_block`, independent of `A` | Decoder state fixed; stored metadata can follow the same Fibonacci recurrence |
| Two-sector primitive (`cnot_primitive_xz.jl`) | 2 lanes per block (X and Z) | Primitive merge per sector: target X absorbs control X, control Z absorbs target Z | `2 M_block` per live block | `2 U_block` per live block, about 4x faster kernel | No gate-count growth; live blocks set by the schedule |

The central tradeoff is therefore:

- primitive has fixed low overhead but irreversibly compresses pre-gate
  histories and messages;
- sheet-copy preserves component histories but pays one decoder and one later
  stochastic channel per sheet;
- snapshot preserves separate pre-/post-gate histories while using only two
  physical channels, but can temporarily require four decoder histories and
  forbids matching between histories;
- two-pass uses the same two physical channels, retains separate target causal
  streams, and permits only the two target-output CNOT-junction paths; its
  performance and larger constant field cost are not yet characterized;
- Y-junction uses the same two physical channels, permits full bidirectional
  message cones across a moving interface, and deliberately loses the oldest
  branch labels at the back wall; its performance is not yet characterized;
- block restores one physical/measurement channel per output and fixed decoder
  state, but uses a field reset whose decoding performance is not yet
  established.

### 5.2 Empirical status

These are summaries of saved finite-size scans, not theoretical threshold
claims. Comparisons require matched `L`, `p`, `q`, `Z`, `r`, noisy
time, CNOT timing, and cleanup.

#### 5.2.1 Baseline memory

`results/baseline/ft/thread_test/summary.csv` uses
`q=p`, `r=3`, synchronous updates, logarithmic `Z`, `T=L`, and
`2T` cleanup. Representative fidelities are:

~~~text
p=0.015: L=5 0.9577, L=9 0.9556, L=13 0.9575, L=19 0.9539
p=0.016: L=5 0.9524, L=9 0.9435, L=13 0.9373, L=19 0.9313
p=0.017: L=5 0.9390, L=9 0.9217, L=13 0.9133, L=19 0.8837
~~~

The finite-size crossing trend is near `p=0.015-0.016` for this protocol.

#### 5.2.2 Primitive CNOT

`results/cnot_primitive/full_scan/T∕2_CNOT_T∕2_2T` uses matched split
timing and otherwise comparable decoder parameters. Representative
`CNOT_Ft` values are:

~~~text
p=0.012: L=5 0.9294, L=9 0.9338, L=13 0.9446, L=19 0.9559
p=0.014: L=5 0.8894, L=9 0.8718, L=13 0.8717, L=19 0.8605
p=0.015: L=5 0.8683, L=9 0.8291, L=13 0.8149, L=19 0.7804
~~~

The crossing-like trend is lower than the baseline. Target failures dominate
the saved split-timing data, which is consistent with—but does not prove—the
history-compression hypothesis.

#### 5.2.3 Legacy sheet-copy CNOT

`results/cnot_sheetcopy/full_scan/T∕2_CNOT_T∕2_2T` contains:

~~~text
p=0.014: L=5 0.9147, L=9 0.9143, L=13 0.9236, L=19 0.9333
p=0.015: L=5 0.8944, L=9 0.8814, L=13 0.8890, L=19 0.8850
p=0.016: L=5 0.8721, L=9 0.8459, L=13 0.8340, L=19 0.8127
~~~

The trend is closer to the baseline than primitive CNOT. These results were
generated by the independently noisy, independently measured sheet model.
They are valid only as results for
`2d_windowed_cnot_sheetcopy.jl`; they are not physical-performance evidence
for the block implementation.

Representative saved sheet counts are:

~~~text
p=0.009, L=5:  final mean 2.744, active mean 2.677
p=0.011, L=9:  final mean 3.000, active mean 3.000
p=0.015, L=13: final mean 3.000, active mean 3.000
p=0.020, L=19: final mean 3.000, active mean 3.000
~~~

#### 5.2.4 Block CNOT

No threshold or matched full-scan result is established for the block-level
field-reset rule. New scans are required before claiming baseline-like or
sheet-copy-like performance.

#### 5.2.5 Snapshot CNOT

Only zero-noise and small deterministic/noisy regression runs are established
for `2d_windowed_cnot_snapshot.jl`. No threshold or matched full-scan result is
available. Legacy sheet-copy scan values cannot be transferred because the
snapshot model has one physical and measurement channel per output rather than
one channel per hidden sheet.

#### 5.2.6 Two-pass CNOT

The deterministic suite, bounds-checked suite, zero-noise debug path, and a
small noisy fixed-sample run pass. Explicit paired mask tapes for
measurement-only (`p=0`), storage-only (`q=0`), and balanced (`p=q`) noise give
exact pre-gate parity with the copied primitive kernel and exact physical-error
and syndrome parity after the gate. Decoder frames may differ after the gate by
design. No matched finite-size scan or threshold estimate exists. Existing
saved two-pass scans predate the atomic no-continuation retirement rule and are
not validation of the current implementation. The remaining comparison is
paired logical trials against primitive followed by the matched
`L=5,7,9,13,19` protocol. Improved storage-error attribution without loss of
the primitive crossing remains a working hypothesis, not an established
result.

#### 5.2.7 Moving Y-junction CNOT

The focused deterministic and bounds-checked suites pass. Explicit paired
masks give exact persistent-state parity with the copied primitive kernel
before the gate and exact physical-error and syndrome-register parity after
the gate; decoder frames may differ by design. Reversed lane/site iteration
gives the same globally Jacobi field state and branch costs. The zero-noise
estimator, small noisy fixed-sample path, and two-thread fixed-sample accounting
also pass. No matched finite-size scan or threshold estimate exists. The
primary empirical question is whether retaining two pre-gate fields until the
moving interface reaches the back wall improves target failures over primitive
without introducing excess cleanup failures. Sheet-copy remains an
algorithmic oracle rather than a matched physical model.

#### 5.2.8 Two-sector depolarizing driver (Stage 1)

Sections 5.2.8-5.2.10 use the previous noise convention of Section 4.6.2
(`p` = single-qubit total, `q = p`, `p2 = 10p`).

Data: `results/cnot_primitive_xz/stage1/`. Analysis:
`notebooks/cnot_primitive_xz_stage1_analysis.ipynb`. Settings:

- local runs, each point capped at 1500 failures or 15000 trials;
- `L = 5-13`, `q = p`, `P2_RATIO = 10`, `r = 3`, logarithmic `Z`,
  cleanup `2d`;
- every gadget variant runs `d` rounds, the CNOT round, then `d` rounds, on
  two blocks.

Threshold estimates (degree-2 finite-size fits; `chi2/dof` is 2.6-5, so the
errors are statistical only and finite-size drift dominates):

~~~text
memory, one block, T = d            p_c = 1.77%
two memories, 2d+1 rounds           p_c = 1.80%
ideal CNOT (no two-qubit noise)     p_c = 1.73%
idle round + two-qubit noise        p_c = 1.05%
full noisy CNOT gadget              p_c = 0.97%
~~~

- The two-qubit channel (`p2 = 10p`) is the dominant cost. The primitive
  merge lowers the crossing by only about 0.07-0.08%.
- At fixed `p`, however, the merge roughly doubles the failure probability of
  the two absorbing sectors (hub X and partner Z). The source sectors stay at
  their idle values, so the any-failure probability rises by about 30-40%.
  Example, `L = 13`, `p = 0.016`, no gate noise: hub X 0.084 vs 0.042 idle,
  partner Z 0.090 vs 0.038 idle.
- Suppression factors, regressing `ln eps` on `(L+1)/2`:
  - Memory per round (from `T = d, 2d, 4d`): `Lambda = 2.5` at `p = 0.8%`,
    2.0 at 1.0%, 1.4 at 1.6%. It reaches 1 only near 2.4-2.5%, above the
    fixed-aspect crossing, because per-round rates fall like `1/L` at the
    crossing.
  - Per gadget: `Lambda = 2.15` at 0.3%, 1.5 at 0.5%, 1.0 at 1.0%, consistent
    with its crossing.
- Consistency checks:
  - the two-memory variant matches `1 - (1 - P1)^2` from single-block runs
    (rms `z = 0.93` over 45 points);
  - reversing the gate direction swaps the X and Z statistics (`|z| < 1.8`
    at `10^5` trials per configuration, `L = 5, 9`, `p = 0.008`).
- Cleanup failures: 3e-4 to 1e-3 of trials per variant, at most 1.4% at the
  highest `p`. They are concentrated at `L = 9`, as in the legacy X-only
  driver (2.5e-3 at `L = 9`).

These are coarse local scans. They do not establish a threshold, and they are
not directly comparable with the X-only results because of the `p`
normalization.

#### 5.2.9 Hub circuit at fixed gate density (Stage 2)

Full scans (RCC): `k = 0, 1, 2, 5, 10`, `L = 5, 7, 9, 13, 19`, `N = L` and
`2L`, a fixed 10^5 trials per point in
`results/cnot_primitive_xz/hub/k_<k>/{NL,N2L}/`. Each point is 4 files
(`_trials25000_rep<r>`) at `L <= 13` and 8 files (`_trials12500_rep<r>`) at
`L = 19`. The slowest task (`k = 10`, `N = 2L`, 8 CPUs) took 59 min at `L = 13`
and 2.3 h at `L = 19`. An earlier `L = 11` run, made before the grids were
extended upward, is not used. Analysis: the Full scan section of
`notebooks/cnot_primitive_xz_hub_analysis.ipynb`.

Fits are degree 2 over all five sizes and the five grid values of `p` nearest
the 13/19 crossing. Fit errors are at most 0.001%, so the drift of the
crossings with size dominates the uncertainty.

~~~text
k    target, N = L / 2L   target X / Z     control, 13/19   target / memory   target crossings 5/7, 7/9, 9/13, 13/19
0    0.366 / 0.361%       0.352 / 0.406%   0.403%           0.21              0.357, 0.348, 0.383, 0.360%
1    0.528 / 0.529%       0.508 / 0.574%   0.581%           0.30              0.526, 0.519, 0.549, 0.513%
2    0.610 / 0.609%       0.588 / 0.661%   0.665%           0.34              0.579, 0.605, 0.634, 0.601%
5    0.679 / 0.679%       0.658 / 0.731%   0.735%           0.38              0.604, 0.620, 0.723, 0.707%
10   0.704 / 0.716%       0.681 / 0.758%   0.773%           0.40              0.603, 0.623, 0.737, 0.768%
~~~

- The fitted threshold rises with the gap and flattens for `k >= 5`: `k = 10`
  is 0.025% above `k = 5`. The largest pair does not flatten: at 13/19,
  `k = 10` crosses 0.06% above `k = 5`.
- The crossings move with size.
  - For `k <= 2` the drift is small. `L = 9` is out of line: its excess
    failures lower its crossing with 7 and raise its crossing with 13.
  - For `k >= 5` they rise from about 0.60% (5/7) to 0.71% (`k = 5`) and
    0.77% (`k = 10`) at 13/19, so the fit lands between the small and the
    large sizes. The large-`L` thresholds of sparse gates are not settled.
  - `chi2/dof` (20 degrees of freedom) is 9-270 for the target at `N = L`,
    13-180 at `N = 2L`, and 17-740 for the control. It reflects this drift,
    not statistics, so the control is quoted by its crossing.
  - The control's crossing is at or above the target's.
- Error per CNOT at `p = 0.4%`, `L = 19`: 0.0128, 0.00126, 0.00059, 0.00038,
  0.00033 for `k = 0, 1, 2, 5, 10`.
  - `Lambda` at 0.4% falls from 1.19, 1.61, 1.79, 1.85, 1.86 (fit over
    `L = 5, 7, 9, 13`) to 1.05, 1.39, 1.55, 1.70, 1.78 (13 to 19), most for
    dense gates.
  - Memory's pairwise `Lambda` drops from `L = 5-7` to 7-9 and then levels off
    up to 13 (Section 5.2.10). Without memory at `L = 19`, the decoder's own
    share of the slowdown from 13 to 19 cannot be separated.
- The hub's settling time grows with `L`. The partners' own Z failures rise
  from the first partner to a plateau as earlier gates disturb A. The table
  below is at `N = 2L`, with profiles summed over `p`; each `p` alone gives the
  same trend, below threshold as well.

  ~~~text
  first partner / plateau, rounds from the first gate to the first partner at 90% of it
  k     L = 9       L = 13      L = 19
  0     0.14, 6     0.05, 9     0.01, 16
  1     0.49, 4     0.32, 8     0.14, 16
  2     0.70, 3     0.53, 6     0.31, 15
  5     0.93, 0     0.84, 6     0.61, 12
  10    0.98, 0     0.97, 0     0.81, 11
  ~~~

  - Rounds come in steps of `k + 1`, and 0 means that the first partner is
    already within 90% of the plateau.
  - Where the gap resolves it (`k <= 2`), the time is similar across gaps and
    grows at least in proportion to `L` (`k = 0`: 6, 9, 16 rounds). Over the
    same sizes the buffer depth grows only from 6 to 8. This replaces the
    earlier inference, made from `L <= 13`, that the settling time is the
    buffer depth.
  - At `L = 19` even `k = 10` gates overlap partly.
  - Inference: at any fixed `k`, gates overlap once `L` is large enough. That
    fits the falling crossings of dense gates, and suggests that the rise at
    `k >= 5` may not last.
- Steady state: below threshold at `L = 19`, the error per CNOT at `N = 2L`
  exceeds `N = L` by 13-22% at `k = 0` and by 4-9% at `k = 1`.
  - There, the warm-up (about 16 rounds) is most of the `N = L` gate sequence
    at `k = 0` (18 rounds) and almost half of it at `k = 1` (36 rounds).
  - For `k >= 2` the two agree within the statistical errors (about 4%).
- The target's X sector, which receives the partners' X errors, has a
  threshold 0.05-0.08% below Z at every gap. Memory's X and Z agree.
- The average partner fails 1.6-2.9x more often than its own faults alone
  (`p = 0.4%`, `L = 13`), because it carries the hub's earlier Z errors.
- `L = 9` exceeds the log-linear interpolation between `L = 7` and 13 by 2-5%
  near threshold, and by up to 14% at `p = 0.3%` and large `k`.

The first `k = 1` scan below (local, `L = 5-13`) is superseded by the RCC run.

First local `k = 1` scan. Data: `results/cnot_primitive_xz/hub/k_1/{NL,N2L}/` (`_fail1500cap10000` files). Analysis (at the time):
`notebooks/cnot_primitive_xz_hub_analysis.ipynb` (Full scan section), with the helpers
`hub_block_rates`, `hub_target_rates`, `target_decay_grids`, and
`target_point_grids` in `notebooks/analysis_utils.py`. Settings:

- local run (8 threads, 1.8 h; made with a since-removed Julia runner, see
  commit `86d161d`): 100 points and
  3.9e5 trials, each point capped at 1500 failed trials or 10^4 trials (it
  predates `STOP_COUNT=hub`; A has 0.68 of those failures);
- `k = 1` at every `L` (one CNOT every two hub rounds), `N = L` and `2L`,
  `L = 5-13`, `p = 0.3-0.9%`, `q = p`, `P2_RATIO = 10`, `r = 3`,
  logarithmic `Z`, cleanup `2d`, hub as target, frame tracking on.

Rates (`plans/xz_noise_hub_cnot.md` Section 8):

- `P_A(N)`: A's final readout winds in either sector (`hub_failures`,
  `P_max = 15/16`), or per sector (`P_max = 3/4`). It includes the partners'
  X errors copied onto A.
- Threshold: finite-size crossing of `P_A(N = c d)`.
- Per-gate rate `eps_A`: single point at `N = L` with `B = 1`; the decay fit
  over `N = L, 2L` checks `B`.
- Partner `j`: final failure `P_j` (one gate), and own X and Z faults.

Main fits are degree 2 with `L >= 7`, window [0.45, 0.65]% ([0.6, 0.9]% for
`eps_A`). The range covers 5-7 windows, degree 2-3, and minimum `L` 5 or 7; a
fit is dropped if `p_c` sits on a window edge or its p-value is below 0.05.

~~~text
quantity                    N = L          N = 2L         range over fit choices
A, either sector            0.533(5)%      0.532(5)%      0.529-0.542%
A, X sector (absorbing)     0.522(6)%      0.517(6)%      0.510-0.523%
A, Z sector (source)        0.566(9)%      0.571(8)%      0.566-0.578%
eps_A per gate              0.775(22)%                    0.762-0.775%
~~~

- The threshold is 0.30 of the memory threshold (1.78%, Section 5.2.10).
- With `B ≈ 1`, `P_A(2L)` follows from `P_A(L)`, so `N = 2L` is an
  independent replica, not a test of the aspect ratio.
- Pairwise crossings are 0.50-0.58%. `L = 9` does relatively worse at both
  aspect ratios; cleanup failures also concentrate there.
- A's X sector crosses lowest. Inference at the time: the either-sector
  crossing should move toward it as `L` grows, so the asymptotic threshold may
  be nearer 0.52%. The `L = 19` full scan does not support the mechanism: at
  13/19 the target crosses at 0.513% and its X sector at 0.497%, so the two
  still differ by about 0.02%.

Per-gate rate:

~~~text
eps_A (N = L)        p = 0.4%    p = 0.5%    p = 0.6%
L = 5                0.0218      0.0445      0.0800
L = 9                0.0080      0.0230      0.0503
L = 13               0.0034      0.0136      0.0394
Lambda_A             1.59(2)     1.34(1)     1.19(1)
~~~

- `Lambda_A` is 2.09(5) at 0.3% and reaches 1 near 0.83%. This point and the
  `eps_A` crossing lie above the threshold: since `P_A ≈ cL eps_A`, `P_A` is
  flat where `Lambda_A ≈ (L+2)/L`.
- `B` is 0.98-1.04 for `p <= 0.55%`. Above 0.65%, `N = 2L` saturates.
- A's data noise per sector and round is 3.33p, 80% of it from gates. This
  scan does not separate that noise from the merges.

Each block:

- A's final failures equal its own faults: final/own is 1.003 in X and
  1.000 in Z.
- Partners:
  - final failure rises with the index, from 0.19-0.58 to about 1.5 of the
    mean, because partner `j` carries A's Z errors from before gate `j`;
  - own X is flat;
  - own Z rises over the first 4-5 partners (the first is at 0.35-0.9 of the
    mean, lower at larger `L`) and is flat afterwards, at `N = L` and `2L`.
    A is therefore stationary after a short warm-up. Inference: the first
    partners absorb A's Z history before it contains residual noise from
    earlier gates, which are two rounds apart, inside A's `Z`-round buffer;
  - the own rate (X + Z) of a partner at `p = 0.4%` falls from 0.026
    (`L = 5`) to 0.0038 (`L = 13`), close to A's per-gate rate.
- Trials with any own fault outnumber failing trials by 0.3%: the receiving
  block can decode an absorbed history to a different class than the snapshot
  recorded (Section 4.6.5).
- Readout cleanup failed in 552 trials, at most 3.4% (`L = 9`, `p = 0.9%`,
  `N = 2L`). Snapshot cleanup failed 2011 times, at most 5.5e-3 per CNOT.
  Both concentrate at `L = 9`.

Other gaps: initial scans (`results/cnot_primitive_xz/hub/k_<k>/NL/`;
analysis: the Initial scan section of `notebooks/cnot_primitive_xz_hub_analysis.ipynb`).

- All use `L = 5, 7, 9` and `N = L`, and only locate each gap's threshold for its full-scan `p` grid.
- `k = 0, 3`: local, seven values of `p`, 1500 hub failures or 10^4 trials per point.
- `k = 2, 5, 10`: `jobs/cnot_primitive_xz_hub_initial_scan.sh` on RCC, 12 values of `p` (0.15-1.2%), 1000 hub failures or 10^4 trials per point; at most 5 min per task on 4 CPUs.
- The `k = 1` column is the main scan restricted to the same sizes.

~~~text
L = 5, 7, 9; N = L        k = 0       k = 1       k = 2       k = 3       k = 5       k = 10
crossing 5/7, 7/9 (%):
  A, either sector        0.35, 0.35  0.52, 0.50  0.62, 0.57  0.61, 0.54  0.61, 0.63  0.66, 0.58
  A, X sector             0.35, 0.35  0.52, 0.47  0.62, 0.56  0.60, 0.50  0.57, 0.64  0.63, 0.53
  A, Z sector             0.36, 0.42  0.58, 0.61  0.63, 0.66  0.62, 0.70  0.73, 0.60  0.72, 0.63
eps_A, L = 9, p = 0.4%    0.0196      0.0080      0.0068      -           0.0066      0.0065
eps_A, L = 9, p = 0.5%    0.0505      0.0230      0.0182      0.0195      0.0177      0.0185
Lambda_A, p = 0.4%        1.24        1.65        1.80        -           1.81        1.91
~~~

- The threshold rises from about 0.35% at `k = 0` to 0.50-0.52% at `k = 1`,
  then levels off at 0.54-0.66% for `k = 2-10`, about a third of the memory
  threshold (Section 5.2.10).
- The error per CNOT also levels off from `k = 2` on: up to ten idle rounds per
  gate add nothing measurable.
  - Inference at the time: A's error is set by the gate itself (the `10p`
    two-qubit channel and the primitive merge), not by the spacing of gates,
    so sparser gates do not lift the fixed-aspect threshold above about 0.6%.
    The full scans refute this. At 13/19 the target crosses at 0.77% for
    `k = 10`, and at `L = 19` the error per CNOT at 0.4% falls by 44% from
    `k = 2` to 10, because the settling time grows with `L` (above). The idle control
    (`GATE_MODE=idle`) would separate the merge from the gate noise.
- `L = 9` runs worse than its neighbours (Section 5.2.10), so these 7/9
  crossings are probably biased low.

#### 5.2.10 Memory full scan (two-sector reference)

Data: `results/cnot_primitive_xz/memory/T1d/`, `T2d/`
(`jobs/cnot_primitive_xz_memory_full_scan.sh`, RCC). Analysis:
`notebooks/cnot_primitive_xz_memory_analysis.ipynb` (Full scan section).

Settings:

- one block, `T = d` and `2d`, `L = 5-13`, 13 values of `p` (0.9-2.7%), a
  fixed 10^5 trials per point. The analysis uses `L = 5, 7, 9, 13`, the
  project's standard sizes;
- otherwise as the hub: `q = p`, `r = 3`, logarithmic `Z`, cleanup `2d`;
- at most 9 min (`T = d`) and 15 min (`T = 2d`) per task on 4 CPUs.

Results:

- Threshold about 1.78%. The degree-2 fits over 1.6-2.0% and all four sizes
  give 1.776(5)% at `T = d` and 1.776(4)% at `T = 2d`. They fail the
  goodness-of-fit test (`chi2/dof` 160/15 and 239/15) because of `L = 9`.
  - Without `L = 9` they give 1.784(5)% and 1.785(4)% (`chi2/dof` 13/10 and
    11/10).
  - Crossings between sizes other than 9 span 1.75-1.81%.
  - The Stage-1 estimate (1.77%) agrees, and so do the shared points (rms
    `z` = 1.2 over 24 points).
- `L = 9` fails 5-8% more often than the log-linear interpolation between
  `L = 7` and 13 for `p >= 1.4%` (14-17% at 0.9-1.2%). This shifts every
  crossing that involves it.
  - It also has the most cleanup failures, but at about `10^-3` of trials they
    cannot explain the excess.
  - The legacy X-only driver shows the same `L = 9` cleanup excess. The cause
    is not identified.
- Per round (decay over `T = d, 2d`): `Lambda` = 2.32 at 0.9%, 1.77 at 1.2%,
  and 1.52 at 1.4%, reaching 1 near 2.6%. `B` = 1.00-1.14.
  - Between neighbouring sizes it drops from `L = 5-7` to 7-9 and then levels
    off: at 1.2% it is 2.02, 1.67, and 1.68 for `L = 5-7, 7-9, 9-13`. The
    `L = 9` excess lowers the 7-9 value and raises the 9-13 one.
- X and Z sector failures agree (rms `z` = 1.0 over 104 points).

#### 5.2.11 Hub initial scan, current convention

Current noise convention (Section 4.6.2): `p` is the two-qubit gate error
rate, single-qubit noise `0.1p`, `q = p`. Data:
`results/cnot_primitive_xz/p_2q/hub/k_<k>/NL/`
(`jobs/cnot_primitive_xz_hub_initial_scan.sh`, RCC). Analysis: the "Initial
scan, current convention" section of
`notebooks/cnot_primitive_xz_hub_analysis.ipynb`.

Settings: `k = 0, 1, 2, 5, 10`, `L = 5, 7, 9`, `N = L`, 12 values of `p`
(0.6-3.5%), each point capped at 1000 hub failures or 10^4 trials (1162-10^4
trials per point); otherwise as Section 5.2.9.

Target pairwise crossings (%), with 68% intervals from resampling the binomial
counts, and the control's crossings:

~~~text
k    target 5/7          target 7/9          target X 5/7, 7/9   target Z 5/7, 7/9   control 5/7, 7/9
0    1.65 (1.62-1.68)    1.26 (1.22-1.30)    1.62, 1.24          2.12, 1.75          2.06, 1.39
1    2.17 (2.06-2.31)    1.46 (1.37-1.82)    1.91, 1.29          2.39, 1.97          2.20, 1.58
2    2.28 (2.20-2.39)    1.67 (1.63-1.71)    2.17, 1.56          2.76, 2.11          2.35, 1.70
5    2.27 (2.22-2.40)    1.78 (1.73-2.00)    2.20, 1.74          2.91, 2.38          2.26, 1.73
10   2.50 (2.42-2.61)    2.17 (2.07-2.34)    2.34, 2.07          2.58, 2.33          2.45, 1.84
~~~

- The threshold rises with the gap at both pairs and does not flatten by
  `k = 10`.
- The crossings fall by 0.3-0.7% from 5/7 to 7/9, beyond the statistical
  spread at every gap; the previous convention's initial scans moved by at
  most 0.08%. `L = 9`'s known excess (Section 5.2.10) biases 7/9 low; how much
  of the drift it explains needs `L = 13, 19`.
- The target's X sector crosses 0.5-0.7% below Z for `k <= 5` and about
  0.25% below at `k = 10` (previous convention, full scan: 0.05-0.08%).
- The control crosses above the target for `k <= 2`, with it at `k = 5`, and
  below it at `k = 10`.
- The memory reference under this convention is in Section 5.2.18.
- The full-scan default grids (Section 4.6.6) are centered on degree-2 fits
  over `L = 5, 7, 9` (window: grid values from 0.4% below the 7/9 crossing to
  0.4% above the 5/7 crossing): 1.471(21), 1.846(28), 2.077(31), 2.253(40),
  2.365(51)% for `k = 0, 1, 2, 5, 10`, with `chi2/dof` 31/7 to 85/13 from the
  drift. They lie 0.2-0.4% above the 7/9 crossings. The full scan put the
  thresholds near the 7/9 crossings instead (Section 5.2.12).

#### 5.2.12 Hub full scan, current convention

Data: `results/cnot_primitive_xz/p_2q/hub/k_<k>/{NL,N2L}/`
(`jobs/cnot_primitive_xz_hub_full_scan.sh` on RCC, default grids of Section
4.6.6). Analysis: the "Full scan, current convention" section of
`notebooks/cnot_primitive_xz_hub_analysis.ipynb`.

Settings: `k = 0, 1, 2, 5, 10`, `L = 5, 7, 9, 13, 19`, `N = L` and `2L`,
37-51 values of `p` per gap (25 around the initial-scan estimate, then the
fine bands of Section 4.6.6), a fixed 10^5 trials per point (two tasks of
5 * 10^4 for `L <= 13`, four of 2.5 * 10^4 for `L = 19`, 16 CPUs each).
`k = 0` also holds 17 `L = 5` files of 2.5 * 10^4 trials from a cancelled
first submission (the older 4-way split); the analysis leaves them out.

Every 13/19 crossing (target, X, Z and control, `N = L` and `2L`) has 5 grid
values on each side within ±0.1%. In that window, degree-2 fits over
`L = 13, 19` give `chi2/dof` 0.2-1.7 (all 40 fits) and agree with the 13/19
crossings within 0.02%; the crossings' 68% intervals are 0.005-0.03% wide.
Thresholds (%) from those fits at `N = L`, and the target's crossings:

~~~text
k    target      target X / Z     control   target 13/19, N = L / 2L   target 5/7, 7/13
0    1.235(5)    1.204 / 1.870    1.818     1.223 / 1.210              1.725, 1.389
1    1.567(4)    1.505 / 2.177    2.038     1.571 / 1.534              2.105, 1.748
2    1.752(4)    1.689 / 2.299    2.115     1.747 / 1.722              2.293, 1.939
5    2.026(3)    1.939 / 2.463    2.185     2.040 / 2.014              2.477, 2.200
10   2.214(3)    2.128 / 2.540    2.236     2.217 / 2.223              2.617, 2.357
~~~

- The threshold rises with the gap without flattening (+0.19% from `k = 5`
  to 10). At `N = 2L` the target's fit is 0.01-0.04% lower for `k <= 5` and
  the same at `k = 10`.
- The crossings fall with size: leaving out `L = 9`, the target's falls by
  0.26-0.36% from 5/7 to 7/13 and by 0.14-0.19% from 7/13 to 13/19
  (previous convention: level or rising, -0.01 to +0.17% in its `p` from 5/7
  to 13/19). The drift slows up to 13/19 but has not stopped, so the
  large-`L` threshold lies below these fits; at `k = 5` it speeds up again
  at `L = 27, 39` (Section 5.2.13).
- Fits over `L = 5-19` in the same window fail: for the target and both
  sectors `p_c` sits at the upper window edge (29 of 30 fits), with
  `chi2/dof` 17-200; the control's is interior but as poor (66-182).
- The X sector limits the target: X's threshold is 0.41-0.67% below Z's. The
  control's is above the target's, by 0.58% at `k = 0` and 0.02% at
  `k = 10`.
- Per logical (the target's two windings per sector, `hub_x_bit_failures`,
  `hub_z_bit_failures`): near each sector's 13/19 crossing the horizontal
  winding fails 1.33-1.64 times as often as the vertical at `L = 5`,
  1.09-1.19 at 7 and 9, and within 6% at 13 and 19 (previous convention:
  within 4% at every `L`). The cause is in the decoder, not identified; its
  fixed tie-break order (-x first) is a candidate. Most of the 5/7 to 7/13
  drop is in the horizontal logicals (X: -0.38 to -0.48%, against -0.13 to
  +0.03% for vertical); at 13/19 the two logicals of a sector cross within
  0.05%. 7-19% of a sector's failing trials flip both windings.
- The first 25 values per gap, centred on the initial scans' `L = 5-9` fits,
  sat 0.15-0.33% above the target's threshold. The fine bands (Section
  4.6.6), set from those values' 13/19 crossings interpolated in `log P`,
  filled the fit regions.
- `L = 9` fails 7-14% more often than the log-linear interpolation between
  `L = 7` and 13.
- Error per CNOT at each gap's lowest `p` (80-89% of its 13/19 crossing):
  `Lambda` is 1.56-1.86 over `L = 5-13` and 1.25-1.34 from 13 to 19. At
  `L = 19`, `N = 2L` exceeds `N = L` by 18% at `k = 0` and agrees within
  about 4% for `k >= 1`.
- Settling time (own Z, `N = 2L`, `L = 19`): 18, 18, 15, 12, 11 rounds for
  `k = 0, 1, 2, 5, 10` (previous convention: 16, 16, 15, 12, 11).
- The memory reference under this convention is in Section 5.2.18.

#### 5.2.13 Hub at larger sizes, current convention

Data: `results/cnot_primitive_xz/p_2q/hub_large_L/k_5/NL/`
(`jobs/cnot_primitive_xz_hub_large_L_test.sh` on RCC; its cost is in the
script table of Section 4.6.6). Analysis: the "Larger sizes" section of
`notebooks/cnot_primitive_xz_hub_drift_analysis.ipynb`.

Settings: `k = 5`, `N = L`, `L = 27, 39`, 20 values of `p` at 0.02% steps
over 1.76-2.14%, a fixed 10^5 trials per point (ten tasks of 10^4 at
`L = 27`, twenty of 5000 at `L = 39`, 16 CPUs each). `L = 5-19` are the full
scan's (Section 5.2.12), whose grid lacks 1.78%.

Crossings (%) with 68% intervals from resampling the binomial counts; `< 1.76`
means the larger size fails more often at every test value, `> 2.14` less
often:

~~~text
            13/19    19/27                   27/39
target      2.040    1.802 (1.795-1.806)     < 1.76
target X    1.938    1.761 (< 1.76-1.771)    < 1.76
target Z    2.465    > 2.14                  1.847 (1.837-1.910)
control     2.185    2.044 (2.037-2.051)     1.791 (1.788-1.825)
~~~

- The crossings fall faster instead of settling. The target's fell 0.16%
  from 7/13 to 13/19 and 0.24% from 13/19 to 19/27 (0.32% and 0.65% per unit
  of `ln L_eff`, `L_eff = sqrt(L_1 L_2)`). A power law through its 5/7, 7/13
  and 13/19 crossings had predicted 1.973% and 1.930% for 19/27 and 27/39
  (`p_inf = 1.854%`), and a drift linear in `ln L_eff` 1.924% and 1.810%.
  The control's crossing, level from 7/13 to 13/19, falls by 0.14% and then
  0.25%. Z's 19/27 crossing, above the test grid, is 2.200% on the wider grid
  of Section 5.2.14.
- At 1.76% (86% of the target's 13/19 crossing) the target's error rate falls
  by 27% from `L = 13` to 19 and by 5% from 19 to 27, and rises by 35% from
  27 to 39. Per CNOT, `Lambda` is 1.26, 1.11 and 1.01 over 13-19, 19-27 and
  27-39; over 27-39 it is below 1 from 1.90% up.
- The two windings of each sector fail equally often at `L = 27, 39`
  (horizontal/vertical 0.99-1.04 at 1.94%), so the small sizes' asymmetry
  (Section 5.2.12) does not drive the drop.
- The `L = 13, 19` fits of Section 5.2.12 therefore overestimate the
  large-`L` threshold, at `k = 5` by more than 0.26%. Up to `L = 39` there is
  no crossing above 1.76%, and the data do not show whether this decoder has
  a threshold under this noise. Other gaps are untested above `L = 19`.
- Explanations: the buffer depth (`Z = ceil(log_1.5 L)` is Lake's numerical
  choice; his threshold theorem needs a depth polylogarithmic in `L` that
  grows near threshold, `docs/lake_2025_simulated_confinement.md`), tested in
  Sections 5.2.14, 5.2.16 and 5.2.17 (a depth near `L / 2` removes most of the
  drop up to `L = 39`, but not all); the cleanup, tested in Section 5.2.15 (no
  effect); or the decoder itself under measurement-dominated noise (`q = p`,
  single-qubit data noise `0.1p`) rather than the gates. The memory, with no
  CNOT, falls the same way at the default depth and is level at a depth that
  grows with `L` (Section 5.2.18), so the drop is the decoder's window under
  this noise, not the gates'. Under the previous convention (`q` a tenth of the
  gate rate) the crossings stayed level or rose up to `L = 19`.

#### 5.2.14 Hub buffer depth, current convention

Data: `results/cnot_primitive_xz/p_2q/hub_buffer_depth/k_5/NL/`
(`jobs/cnot_primitive_xz_hub_buffer_depth_test.sh` on RCC, 5,950 CPU-h).
Analysis: the "Buffer depth" section of
`notebooks/cnot_primitive_xz_hub_drift_analysis.ipynb`.

Settings: `k = 5`, `N = L`, `L = 5-27`, buffer depth
`Z = ceil(c log_1.5 L)` with `c = 1.5, 2, 3`, a fixed 2 * 10^4 trials per
point on the same 12 values at every size and depth: 1.76, 1.86, 1.96,
2.06, 2.14%, and 2.26-2.86% in 0.1% steps. The script's default grid stops
at 2.14% for `L = 27` and 2.56% for `L <= 19`; `P_LIST` runs added the rest,
with `DEPTH_FACTORS=1` where the default depth (`c = 1`) lacked a value.
Otherwise the default depth is the data of Sections 5.2.12-5.2.13 (10^5
trials). Crossings (%):

~~~text
                              target
c      Z at L = 5-27          5/7     7/13    13/19   19/27
1      4, 5, 6, 7, 8, 9       2.481   2.204   2.020   1.789
1.5    6, 8, 9, 10, 11, 13    2.278   2.249   2.263   1.983
2      8, 10, 11, 13, 15, 17  2.148   2.178   2.276   2.103
3      12, 15, 17, 19, 22, 25 2.044   2.142   2.196   2.060

       target X        target Z        control
c      13/19   19/27   13/19   19/27   13/19   19/27
1      1.937   1.761   2.465   2.200   2.177   2.044
1.5    2.156   1.946   2.757   2.556   2.470   2.320
2      2.157   2.054   2.848   2.675   2.444   2.441
3      2.104   2.014   2.730   2.672   2.351   2.417
~~~

- Deeper buffers raise every 19/27 crossing, and at 1.76% the target's error
  rate at `L = 27` falls from 0.060 to 0.034 (`c = 1.5, 2`). Per gate, X's
  suppression from `L = 19` to 27 rises from `Lambda = 1.08` to 1.19-1.24 at
  1.76%.
- The drop from 13/19 to 19/27 shrinks at `c = 2, 3`, but the target's
  stays: 0.23, 0.28, 0.17, 0.14% at `c = 1, 1.5, 2, 3` (X: 0.18, 0.21, 0.10,
  0.09%; Z: 0.26, 0.20, 0.17, 0.06%). The control's crossing is level at
  `c = 2` and rises by 0.07% at `c = 3`.
- Deeper is worse at small sizes: the lowest target error rate is at the
  default depth for `L <= 13`, at `c = 1.5` (`Z = 11`) for `L = 19`, and at
  `c = 1.5-2` (`Z = 13-17`) for `L = 27`; `c = 3` is never best. The best
  depth grows faster than `log_1.5 L`, roughly as `L / 2`.
- No single `c` makes the crossings level: the 5/7 crossings fall with depth
  (`c = 3`: target 2.48% to 2.04%, Z from above 2.86% to 2.40%, control
  2.31% to 2.00%), so at `c >= 1.5` the crossings rise up to 13/19 and fall
  after it.
- Unfinished hub cleanups grow with depth and `p`, peaking at 2.76-2.86%: at
  most 1.5% of trials for `c <= 2` and 1.0-4.4% at `c = 3` (most at
  `L <= 9`, where the `2L` cleanup is shorter than or close to `Z`). At the
  default depth a longer cleanup changes nothing (Section 5.2.15).
- Not yet tested: a longer cleanup with the deeper buffers
  (`jobs/cnot_primitive_xz_hub_cleanup_time_test.sh` with `DEPTH_FACTORS`).
  A depth that grows with `L` is in Section 5.2.16, and `L = 39` in Section
  5.2.17.

#### 5.2.15 Hub cleanup time, current convention

Data: `results/cnot_primitive_xz/p_2q/hub_cleanup_time/cleanup_<f>L/k_5/NL/`
(`jobs/cnot_primitive_xz_hub_cleanup_time_test.sh` on RCC, 890 CPU-h, and
480 CPU-h for the `P_LIST` runs at `L = 27`).
Analysis: the "Cleanup time" section of
`notebooks/cnot_primitive_xz_hub_drift_analysis.ipynb`.

Settings: `k = 5`, `N = L`, `L = 5-27` at the default depth, with ideal
cleanups of `CLEANUP_TIME = 4L` and `8L` rounds against the default `2L`, a
fixed 2 * 10^4 trials per point at 1.76, 1.86, 1.96, 2.06, 2.14% and
2.26-2.56% at every size (`P_LIST` runs added 2.26-2.56% at `L = 27`); `2L` is
the data of Sections 5.2.12-5.2.14 at the default depth.
Crossings (%) and unfinished cleanups (largest share of trials over `p` and
`L`, %):

~~~text
          target          control         unfinished cleanups
cleanup   13/19   19/27   13/19   19/27   hub     any block
2L        2.020   1.789   2.177   2.044   0.90    11.22
4L        2.013   1.770   2.168   2.014   0.19    2.12
8L        2.018   1.780   2.188   2.051   0.01    0.07
~~~

- A longer cleanup finishes almost every cleanup but changes neither the
  error rates nor the crossings. Each rate's mean ratio to `2L` is 0.99-1.02
  at every size but one (0.96, from few failures), the largest differences
  are 0.9-3.1 standard errors with mixed signs, and the crossings of the
  target, X and the control move by at most 0.03% from 7/13 up (0.04% at
  5/7), in no common direction, against the target's drop of 0.23% from
  13/19 to 19/27. Z's 19/27 crossing scatters more (2.20, 2.28, 2.12%),
  because the two sizes' Z rates agree within 3% over 2.14-2.26%.
- So the `2L` cleanup does not cause the drift at the default depth, and the
  partners' unfinished cleanups, most of the any-block share, do not bias
  the control. The deeper buffers of Section 5.2.14 are untested with a
  longer cleanup.

#### 5.2.16 Hub depth growing with L, current convention

Data: `results/cnot_primitive_xz/p_2q/hub_linear_depth/k_5/NL/`
(`jobs/cnot_primitive_xz_hub_linear_depth_test.sh` on RCC, 2,950 CPU-h).
Analysis: the "Linear depth" section of
`notebooks/cnot_primitive_xz_hub_drift_analysis.ipynb`.

Settings: `k = 5`, `N = L`, `L = 5-27`, buffer depth
`Z = max(ceil(log_1.5 L), ceil(a L))` with `a = 0.5` (Z = 4, 5, 6, 7, 10, 14)
and `a = 0.75` (4, 6, 7, 10, 15, 21), a fixed 2 * 10^4 trials per point on the
12 values of Section 5.2.14; the depths that test already ran come from it.
Crossings (%), with the default depth and `c = 2` of Section 5.2.14:

~~~text
                 target                          target X        target Z        control
depth            5/7    7/13   13/19   19/27     13/19   19/27   13/19   19/27   13/19   19/27
default          2.481  2.204  2.020   1.789     1.937   1.761   2.465   2.200   2.177   2.044
c = 2            2.148  2.178  2.276   2.103     2.157   2.054   2.848   2.675   2.444   2.441
a = 0.5          2.481  2.204  2.133   2.027     2.047   1.989   2.650   2.585   2.319   2.329
a = 0.75         2.259  2.166  2.163   2.053     2.041   2.009   2.703   2.612   2.342   2.340
~~~

- Over every depth run, the lowest target error rate is at the default depth
  for `L <= 13` (each deeper one is worse), at `Z = 10-11` (0.53-0.58 `L`) for
  `L = 19`, and at `Z = 13-17` (0.48-0.63 `L`) for `L = 27`, where 13, 14 and
  17 agree within 3-6% and 21 is 6-10% worse. Above `L = 13` the best depth
  is about `L / 2`, which `a = 0.5` follows.
- A linear depth halves the target's drop from 13/19 to 19/27 (0.11% at both
  slopes, against 0.23% at the default depth and 0.17% at `c = 2`) but does
  not stop it. At `L = 27` and 1.76% the target's error rate falls from 0.060
  to 0.035-0.036, and X's per-gate `Lambda` from `L = 19` to 27 rises from
  1.08 to 1.21-1.22.
- Most of the target's remaining drop is its approach to X, the sector with
  the lower threshold: the target crosses above X at finite size because the
  Z failures still fall with `L` there, and that lift shrinks from
  0.09-0.12% at 13/19 to 0.04% at 19/27. X itself falls by 0.06% at
  `a = 0.5` and by 0.03% at `a = 0.75` (crossings 2.03, 2.04, 2.01% from 7/13
  to 19/27, level within about their uncertainty). Z falls by 0.06-0.09%; the
  control is level.
- Unfinished hub cleanups: at most 0.55% (`a = 0.5`) and 0.72% (`a = 0.75`),
  at `L = 27` and 2.76-2.86%.
- `L = 39` is in Section 5.2.17. Not yet tested: depths below the default at
  `L <= 9`.

#### 5.2.17 Hub depth at L = 39, current convention

Data: `results/cnot_primitive_xz/p_2q/hub_buffer_depth/k_5/NL/` (`c = 1.5, 2,
3`, and the default depth at 2.26-2.86%) and
`results/cnot_primitive_xz/p_2q/hub_linear_depth/k_5/NL/` (`a = 0.5, 0.75`),
from `jobs/cnot_primitive_xz_hub_buffer_depth_test.sh` and
`jobs/cnot_primitive_xz_hub_linear_depth_test.sh` with `L_LIST=39` on RCC,
39,100 CPU-h (268 tasks of 4.6-13.2 h). Analysis: the "Buffer depth" and
"Linear depth" sections of
`notebooks/cnot_primitive_xz_hub_drift_analysis.ipynb`.

Settings: `k = 5`, `N = L`, `L = 39` on the 12 values of Section 5.2.14,
2 * 10^4 trials per point (four tasks of 5000), at `Z = 14, 19, 28`
(`c = 1.5, 2, 3`) and `Z = 20, 30` (`a = 0.5, 0.75`); the default depth
(`Z = 10`) adds 2.26-2.86% to the large-L test's 1.76-2.14% (Section 5.2.13).
Crossings leave out values where either size's rate is above 7/8 of its
maximum (15/16 for the target, 3/4 for a sector, 1 for the control, which
fails when any partner does). Above it the rates saturate, X at `L = 39` from
about 2.3%, and cross by noise: without the cut, X's default-depth 27/39
crossing lands at 2.80% and other 27/39 intervals reach 2.7-2.8%. The cut
changes no other crossing. Crossings (%):

~~~text
                 target          target X        target Z        control
depth     Z(39)  19/27   27/39   19/27   27/39   19/27   27/39   19/27   27/39
default   10     1.789   < 1.76  1.761   < 1.76  2.200   1.836   2.044   1.785
c = 1.5   14     1.983   < 1.76  1.946   < 1.76  2.556   2.285   2.320   2.145
c = 2     19     2.103   1.977   2.054   1.963   2.675   2.494   2.441   2.380
c = 3     28     2.060   2.064   2.014   2.035   2.672   2.701   2.417   2.453
a = 0.5   20     2.027   1.971   1.989   1.942   2.585   2.553   2.329   2.390
a = 0.75  30     2.053   2.017   2.009   1.988   2.612   2.607   2.340   2.406
~~~

- At `L = 39` the best depth is flat over `Z = 19-30` (0.49-0.77 `L`): those
  depths' target error rates agree within 4% at 1.86-2.14% (15% at 1.76%,
  about 2 standard errors), while `Z = 14` is 16-79% worse and the default
  1.5-4.2 times. At 1.76% the target's error rate is 0.019-0.022 at
  `Z >= 19` against 0.081 at the default depth, and X's per-gate `Lambda`
  from `L = 27` to 39 is 1.14-1.18 against 1.00.
- At a depth that tracks the best one the drop slows but does not stop. The
  target's crossings from 13/19 to 27/39 are 2.13, 2.03, 1.97% at `a = 0.5`
  (steps of 0.11 and 0.06%) and 2.16, 2.05, 2.02% at `a = 0.75` (0.11 and
  0.04%), against 0.17 and 0.13% at `c = 2`; `c = 1.5`, whose `Z = 14` is
  0.36 `L` at `L = 39`, falls below 1.76%.
- X falls slowly and the target closes on it: X's crossings are 2.05, 1.99,
  1.94% at `a = 0.5` and 2.04, 2.01, 1.99% at `a = 0.75`, and the target's
  lift above X shrinks from 0.09-0.12% at 13/19 to 0.04% and 0.03%. From
  19/27 to 27/39 Z falls by 0.01-0.03% and the control rises by 0.06-0.07%.
- `c = 3`'s level target (2.060, 2.064%) and rising X (2.01, 2.04%) come from
  `L = 27`'s buffer, not from a better decoder at `L = 39`: there `Z = 28`
  and 30 give target rates within 1-3%, but at `L = 27` `c = 3`'s `Z = 25`
  is 7-17% worse than `a = 0.75`'s `Z = 21` (16-28% worse than the best),
  which lifts the 27/39 crossing. A crossing compares two depths; the
  decoder's own crossings are those at each size's best depth, which
  `a = 0.5` tracks.
- Unfinished hub cleanups at `L = 39` reach 4.4% at the default depth and
  1.2-2.7% deeper, at 2.86% (at 2.14%: 1.4% and 0.1-0.4%); a longer cleanup
  is untested here (Section 5.2.15: no effect up to `L = 27` at the default
  depth).
- Not yet tested: sizes above 39, which would show whether X's crossing
  levels off (it falls by 0.02-0.05% per step at 27/39), and a longer cleanup
  at these depths.

#### 5.2.18 Memory depth, current convention

Data: `results/cnot_primitive_xz/p_2q/memory_depth/T2d/`
(`jobs/cnot_primitive_xz_memory_depth_test.sh` on RCC, 817 CPU-h, 272 tasks).
Analysis: the "Memory" section of
`notebooks/cnot_primitive_xz_hub_drift_analysis.ipynb`.

Settings: one block, `T = 2d` noisy rounds and the default `2d` ideal
cleanup, single-qubit noise `0.1p` and `q = p` (the hub's rounds without a
CNOT); `L = 5, 7, 9, 13, 19, 27, 39` on 17 values of `p` (1.8-3.4% in 0.1%
steps), 2 * 10^4 trials per point, at the hub tests' depths: the default
(`Z = 4, 5, 6, 7, 8, 9, 10`), `a = 0.5` (`Z = 4, 5, 6, 7, 10, 14, 20`) and
`a = 0.75` (`Z = 4, 6, 7, 10, 15, 21, 30`). The block fails when either
sector does; crossings use Section 5.2.17's cut (7/8 of 15/16 for the block,
of 3/4 for a sector). Crossings (%); their 68% intervals are ±0.02-0.05%
for the block at the linear depths and up to 0.18% elsewhere:

~~~text
                  7/13    13/19   19/27   27/39
block  default    2.977   2.755   2.533   2.278
       a = 0.5    2.977   2.860   2.777   2.854
       a = 0.75   2.880   2.904   2.900   2.865
X      default    2.954   2.731   2.508   2.402
       a = 0.5    2.954   2.889   2.772   2.791
       a = 0.75   2.832   2.964   2.850   2.869
Z      default    3.026   2.802   2.602   2.329
       a = 0.5    3.026   2.847   2.786   2.885
       a = 0.75   2.975   2.859   2.916   2.869
~~~

- At the default depth the memory's crossings fall as the hub's do: the
  block's by 0.22-0.26% per step, to 0.93, 0.85 and 0.77 of its 7/13
  crossing, against the hub target's 0.92 and 0.81 (then below 1.76%) and
  X's 0.93 and 0.85 (Section 5.2.14). With no CNOT, the drift at the default
  depth is the decoder's window under this noise, not the gates'.
- At a depth that grows with `L` the memory's crossings are level: at
  `a = 0.75` the block's are 2.88, 2.90, 2.90, 2.87% from 7/13 to 27/39,
  within their intervals (at 2.9% the block fails in 0.093-0.097 of trials
  at every `L` from 13 to 39); at `a = 0.5` they dip to 2.78% at 19/27 and
  return to 2.85%. At 27/39 the two slopes give 2.85-2.87% for the block,
  2.79-2.87% for X and 2.87-2.89% for Z.
- The memory's best depth is also near `L / 2`: of the three depths, the
  lowest block error rate at every value from 2.0% to 2.8% is at `a = 0.5`'s
  `Z = 7, 10, 14, 20` for `L = 13, 19, 27, 39` (0.51-0.54 `L`). From 2.2% to
  2.8% the default depth is 1.3-1.8 times worse at `L = 27` and 2.0-3.3
  times at 39, and `a = 0.75` 2-31% worse at `L = 19-39` (3-23% at 39, where
  the hub's depths from 19 to 30 agree within 4%, Section 5.2.17).
- What the CNOT adds: at `a = 0.75` and 27/39 the hub's target (2.02%) and
  X (1.99%) cross at 70% of the memory's 2.87%, and its Z (2.61%) at 91%.
  From 13/19 to 27/39 the hub's X falls by 2.6% of its value and its target
  by 7%; the memory's block falls by 1.3% and its X by 3.2%, but its
  crossings move by up to 5% between neighbouring pairs, with 68% intervals
  1.5-4% of the value wide. Whether the hub's residual drift is the
  decoder's or the CNOT's is not resolved.
- Unfinished cleanups: at 2.9%, at most 0.5% at the linear depths and 1.1%
  at the default depth (`L = 39`); at 3.4%, up to 2.5-3.7% at `L = 39`.
- Not yet tested: 10^5 trials per point on 2.6-3.1% at `a = 0.75` for
  `L = 19-39` (about 700 CPU-h), which would test for a residual drift of the
  hub's size; `L = 55` (about 850 CPU-h at `a = 0.5`); `T = d`.

#### 5.2.19 Hybrid noise pilot, December 21

The [pilot report](../results/cnot_primitive_xz/p_2q/noise_ratio/analysis/pilot/README.md)
compares 696,400 new local trials with archived counts. At `T = L`, the
M1 X-sector crossings were 1.49% and 1.47%. The high-measurement-noise
memory crossings fell over successive prime size pairs. Neither hub
series showed a downward trend over the two pairs available for both.
The pilot used hybrid noise. Section 5.2.20 extends it to larger sizes.

#### 5.2.20 Hybrid noise ratio scan through L = 41

The [RCC report](../results/cnot_primitive_xz/p_2q/noise_ratio/analysis/rcc1/README.md)
covers the 12 odd prime sizes from 3 through 41 at default depth. The 1,373
selected RCC files and compatible archived data give 26,800,000 trials across 864
points. The block crossings fall from 7/13 to 29/41 by 20.1% for M1,
21.0% for M1.5 and 19.1% for M15. The adjacent prime pairs fluctuate
as depth changes. Hprev's target crossing falls by 25.5% over the same
wide pairs. Hprev fails more often at all 36 matched points. Hhom's last
two wide pairs cross in the unsampled interval from p = 0.75% to 1.10%,
so the relative drift of the two hubs remains uncertain.

## 6. Validation and Operational Caveats

### 6.1 Validation and diagnostics

The CNOT drivers other than the primitive driver expose `MODE=CNOT_DEBUG`:

~~~bash
MODE=CNOT_DEBUG LVAL=3 LOGZ=false TVAL=2 julia --threads=1 2d_windowed_cnot_sheetcopy.jl
MODE=CNOT_DEBUG LVAL=3 LOGZ=false TVAL=2 julia --threads=1 2d_windowed_cnot_block.jl
MODE=CNOT_DEBUG LVAL=3 LOGZ=false TVAL=2 CLEANUP_TIME=4 SYNCH=true \
    TRIAL_PARALLEL=false julia --threads=1 2d_windowed_cnot_snapshot.jl
MODE=CNOT_DEBUG LVAL=3 LOGZ=false TVAL=2 CLEANUP_TIME=4 SYNCH=true \
    TRIAL_PARALLEL=false julia --threads=1 2d_windowed_cnot_twopass.jl
MODE=CNOT_DEBUG LVAL=3 LOGZ=false ZVAL=2 TVAL=2 CLEANUP_TIME=4 SYNCH=true \
    TRIAL_PARALLEL=false julia --threads=1 2d_windowed_cnot_yjunction.jl
~~~

The sheet-copy and block commands complete successfully. Sheet-copy debug mode
checks baseline single-sheet equivalence, deep-copy ownership, lineage IDs,
merged readout, and zero-noise behavior.

Snapshot debug mode checks physical CNOT algebra, the XOR target syndrome
baseline, live/old history ownership, `applies_to`, one physical update per
block, deletion/readout invariance, and zero-noise cleanup. Its separate test
suite also runs a small noisy sample:

~~~bash
julia --startup-file=no test/snapshot_runtests.jl
~~~

Two-pass debug mode checks the ideal physical-error map, non-aliasing of copied
pre-control evidence, and zero-noise cleanup. Its focused suite covers field
priority, standalone loading without snapshot symbols, stored weights,
no-candidate aging, second-pass recomputation, globally synchronous junction
messages, forced single data and measurement faults on all observable streams,
labeled routing, junction branch priority, physical-channel ownership,
one-edge locality, frozen proposal generation, XOR frame parity, reversed
stream/site/edge-order equivalence, atomic back-wall retirement and parity collisions,
paired primitive mask traces in all three noise regimes, and exact threaded
fixed-sample accounting:

~~~bash
julia --startup-file=no test/twopass_runtests.jl
julia --startup-file=no --check-bounds=yes test/twopass_runtests.jl
~~~

The Y-junction suite checks persistent pre-gate parity with the primitive
kernel, paired physical/syndrome parity through the gate, gate algebra and
non-aliasing, all-component bidirectional field cones, global Jacobi
propagation, reversed lane/site-order equivalence, zero-aware branch minima,
single-owned crossings, control-first ties, atomic shared-frame feedback, one
physical channel per block, back-wall parity/field collapse, lane release,
post-collapse ordinary updates, metric accounting, and small zero/noisy
estimators:

~~~bash
julia --startup-file=no test/yjunction_runtests.jl
julia --startup-file=no --check-bounds=yes test/yjunction_runtests.jl
~~~

The two-sector suite checks:

- bit-exact equivalence of the kernel with legacy `update!`, over 240-round
  trajectories and from random states;
- the dual map: bijection, plaquette syndromes, stabilizers, and logical
  cycles;
- the single- and two-qubit sampler marginals;
- the transversal-CNOT algebra, and the mirrored merge against legacy
  `primitive_cnot_x_sector!`;
- cleanup after single injected faults: pre-gate data errors on either block
  in either sector, a pre-gate measurement error, data noise inside the CNOT
  round, and a post-gate two-qubit fault;
- zero noise, schedule construction, stopping modes (including stopping on
  the hub's failures), and reproducibility;
- the hub schedule: timeline, lifetimes, pool size, and trial-for-trial
  identity of `N = 1` with `consecutive [d, d]`;
- frame snapshots: winding readout, an untouched source, trajectory
  invariance, own equals final for idle gates, and zero noise.

~~~bash
julia --startup-file=no --threads=2 test/cnot_primitive_xz_runtests.jl
julia --startup-file=no --threads=2 --check-bounds=yes test/cnot_primitive_xz_runtests.jl
~~~

The block regression suite checks:

- ideal error/frame propagation and control preservation;
- XOR of aligned binary decoder state and target field reset;
- no continuous post-gate propagation;
- exactly one physical and measurement mask per block round;
- cancellation of hidden contributions in the observable target;
- a case where combined decoding differs from separate component decoding;
- ancestry-count invariance in synchronous and asynchronous updates;
- noise-free two-block cleanup and readout.

Run:

~~~bash
julia --startup-file=no test/runtests.jl
julia --startup-file=no --check-bounds=yes test/runtests.jl
~~~

The block CNOT output reports ancestry counts, constant physical-block counts,
and separate decoder/physical byte measurements. The sheet-copy output reports
total and active sheet counts. Those diagnostics measure different ownership
models and should not be compared as if both were physical-block counts.

### 6.2 Implemented limitations and pitfalls

- `detect_logical_error` returns logical success.
- `hist` stores syndrome changes, not current syndrome values.
- Zero-valued fields mean “absent.” Primitive uses `nonzeromin`; block resets
  target fields instead.
- Primitive clears both `new_fields` arrays at the gate and both
  `hist_correction` arrays in the driver.
- The serial and threaded legacy drivers call `Alert.alert` unconditionally at
  normal exit. The notification backend can make an otherwise completed
  headless run exit with an external-command error. The primitive, sheet-copy,
  block, and configurable baseline drivers use opt-in, exception-catching
  alerts instead.
- Sheet-copy deep-copies only active control sheets, never prunes allocated
  sheets, and applies later noise once per sheet.
- Snapshot CNOT supports one ideal X-sector gate, two blocks, and synchronous
  updates only. It has no `CNOT_DEMO` mode or threshold scan evidence yet.
- Snapshot old histories receive an empty front slice and cannot match defects
  with other old or live histories; the performance cost is unknown.
- Snapshot `applies_to` implements future correction routing, but the current
  driver rejects a second CNOT.
- Two-pass supports one ideal synchronous X-sector CNOT and two blocks. It has
  no asynchronous, repeated-gate, visualization, or threshold-scan result.
- Two-pass ordinary bulk ties move immediately by fixed priority; labeled
  defects enter the primitive retirement history only at the finite back wall
  and only when no legal same-stream or junction proposal touches them.
- Two-pass physical masks are sampled before decoder work and applied later at
  the inherited noise stage. This changes RNG consumption relative to old
  saved scans while preserving the Bernoulli channel.
- Two-pass applies `w_p` or `w_q` to inherited integer directional distances;
  this is not exact edge-weighted anisotropic message propagation.
- Two-pass embeds a synchronous-only copy of the primitive/baseline memory
  kernel. Later kernel fixes must therefore be reviewed explicitly here too.
- Y-junction supports one ideal synchronous X-sector CNOT and two blocks. It
  has no asynchronous, repeated-gate, visualization, or threshold-scan result.
- Y-junction message values may fan out into both pre branches, but defects,
  physical errors, correction links, and noise masks remain single-owned.
- Y-junction back-wall XOR-collapse deliberately discards pre-control versus
  pre-target provenance for residual defects after one buffer depth. Its
  logical-performance cost is unknown.
- Block ancestry is dynamically irrelevant but not memory-free. Its byte
  diagnostics exclude ancestry.
- Block asynchronous dynamics are not the legacy baseline asynchronous
  dynamics.
- Block `CNOT_STYLE=sheetcopy` is accepted only as a legacy alias and still
  selects the block algorithm. The actual sheet model lives in
  `2d_windowed_cnot_sheetcopy.jl`.
- CNOT cleanup failure is recorded separately from logical failure.
- The block prototype requires exactly two physical blocks and aligned
  pre-gate buffer coordinates.
- Saved sheet-copy scans do not validate the block field-reset policy.
- Saved two-pass scans from before the atomic retirement change do not validate
  the current two-pass rule.
- Result directories with different `T_PRE`, `T_POST`, or cleanup schedules
  are not directly comparable.
- Some result paths use the Unicode division slash in `T∕2`; quote those
  paths in shell commands.
- Core decoder code is duplicated. Any behavioral fix must be reviewed
  deliberately across the serial baseline, threaded baseline, primitive,
  sheet-copy, snapshot, two-pass, Y-junction, two-sector, and block files.
- The two-sector driver's `p` is the two-qubit gate error rate: its
  per-sector data rate is `p/15` per round, plus gate noise. Its thresholds on
  the `p` axis are not directly comparable with the X-only drivers, nor with
  its own results under the previous convention (Section 4.6.2).
- The two-sector decoders are independent. They do not use Y correlations or
  the cross-block correlations of two-qubit faults. Gate noise never touches
  measurements, and syndrome extraction is not simulated at circuit level.
- The two-sector driver is synchronous only.
- In circuits, final per-block failures include faults propagated from other
  blocks. Use the total failure or the own-fault counts (Section 4.6.5) for
  per-gate rates, not pooled per-partner final failures.
- `2d_windowed_cnot_block.jl` is absent from the working tree, so
  `test/runtests.jl` cannot run.
