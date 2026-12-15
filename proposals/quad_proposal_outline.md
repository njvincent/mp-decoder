# Quad Undergraduate Research Scholars, Winter 2027 Round: Proposal Outline

Last updated: 2026-12-15. Due: 2026-12-18. Template: `proposals/Template.docx`.

This is an outline, not proposal text; Quad expects the proposal in your own
words. `[Brackets]` mark items for you to fill in. Lines beginning with
*Note:* explain a choice or give the source of a number and are not proposal
text.

## Template compliance

| Template requirement | Where this outline meets it |
| --- | --- |
| Header: project title; full name, year of study, major; mentor's name and academic title | Header |
| Headings numbered 1-4, used verbatim; template bullets and tips omitted | Section headings below |
| At most 1,000 words of body text; word count at the end | Budget below (~950) |
| Well-educated non-expert reader; jargon-free; few acronyms | One acronym (CNOT), defined once; every technical term defined once (table below) |
| §1: the question(s) your mentor's work addresses; high-level problem; what is known; gap; broader significance; how your piece contributes | §1, points 1-6; point 5 states the project's broad question (yours and [collaborator]'s, supervised by Prof. Jiang) and this year's research question |
| §2: your specific contributions; tasks; methods and tools; analysis; anticipated outcomes | §2, ¶1-¶5 |
| §2: timeline of the major phases, with milestones for each, covering Autumn, Winter, Spring; Winter applicants summarize Autumn; 10-13 h/week | §2 ¶1 (10 h/week), ¶2 (Autumn), ¶3-¶4 (phases and milestones; week numbers are not required) |
| §2: time away from campus; human subjects (IRB) | Not applicable; see the checklist |
| §2: roughly one page or less | ~390 words (~370 in Aptos) plus Figure 1; see Figure 1, page fit |
| §3: coursework; research training, including health and safety; prior research; skills tied to tasks | §3, points 1-3; training only if true (note) |
| §4: specific personal motivation; academic and post-graduate goals; importance of funding; stipend supports your time, not expenses | §4, points 1-3 |
| Key advice: work with your mentor and leave time to revise | Checklist: draft to Prof. Jiang by Dec 16 |

## Format and word budget

- Single spaced, 12-point font, 1-inch margins.
- Font: the template fixes only the size. The September version used Times
  New Roman; the template's own text is in Aptos, which is wider. Choose
  before the final layout, because it decides whether Figure 1 keeps both
  panels (Figure 1, page fit).
- Body-word budget: §1 ~220, §2 ~390 (~370 in Aptos), §3 ~145, §4 ~195;
  total ~950.
- Not counted: header, section headings, footnotes and references, figure
  caption, the word-count line. Keep them short.

## Lessons from the September 18 version

`proposals/Quad Undergraduate Research Proposal Jinghang Ji 0918.docx` (993
words) was not funded. No reviewer feedback exists, so the weaknesses below
are inferred from its text.

**Keep**, at the place shown:

- §1's chain from faulty checks to combining past rounds ("Because the
  measurements themselves can be faulty, the decoder combines evidence from
  successive rounds"). It now introduces decoder memory (§1 point 2).
- The ownership framing: "This project investigates whether..." (§1) and
  "under Professor Jiang's supervision" (§2). The project is yours and
  [collaborator]'s, and Prof. Jiang supervises it; it is not part of a larger
  group project (§1 point 5).
- The project question's two criteria, "effective error suppression and
  manageable classical resource costs", now in plain words ("reliable and
  cheap", §1 point 5). They match the two parts of this year's question, so
  the Winter version narrows the same project rather than starting a new one.
- The plain account of how a simulation tests the decoder: the decoder sees
  only measured outcomes while the true errors are tracked separately (§2 ¶1).
- "I will specify how buffer depth grows with code size": the memory part of
  the question was already planned in September.
- §4's goal of connecting numerical results with mathematical analysis, which
  Spring's comparison with Lake's analysis now serves.
- The header facts.

**Considered and dropped:**

- Prof. Meng's lab and the systems programming course (§3). This project
  already shows the same skills, analysis tools and parallel computing, more
  convincingly, and two more items would turn §3 into a list.
- The summer story (§4: designs that used information a real decoder lacks,
  protected poorly, or cost too much). It repeats the summer work that §3
  describes, and it would split §4's few words between two stories.

**Change**:

| September 18 version | Likely weakness | Winter version |
| --- | --- | --- |
| A universal gate set in one year: CNOT, Hadamard, injection, distillation, T gate, analytical bounds | Not credible for the grant period; Autumn covered part of its Winter plan and opened a question that fills the rest of the year | The CNOT under realistic noise only, with no stretch goal or outlook sentence: Spring is full, and the rest of the gate set appears only in the project's broad question (§1 point 5) |
| States the project question, but [2] "establishes a different local architecture" with no stated gap | A non-expert cannot tell what is unknown | The project's broad question, then this year's specific question and why it is open |
| "buffered message-passing", "Monte Carlo", "buffer depth", "matched ... final readout conditions", injection, distillation, T gate | The template warns that technical language counts against the applicant | One acronym; every term defined once |
| Methods as a list of what is varied | Says what changes, not what is learned | Each measurement tied to the part of the question it answers |
| Activities per quarter, no milestones | The template asks for milestones for each phase | Phases with milestones |
| No results in §2 | No evidence of progress | Figure 1 and two findings |
| 15-20 h/week | Above the template's 10-13 average while promising a very large scope | 10 h/week |
| Prof. Chin's lab as "connect programs written in different languages" | A weak link to the project | What the lab taught you about real hardware (§3 point 3) |

**Already done** from its Winter plan: repeated CNOTs, varied gate spacing,
phase errors, and faulty gates. The Autumn paragraph reports them without
mentioning the old plan; the proposal never refers to the September version.

## Terms and the research question

Define each term once, where shown, and reuse it unchanged.

| Term | Plain definition | Defined in |
| --- | --- | --- |
| logical qubit | one reliable qubit stored across many physical qubits | §1 |
| decoder | classical algorithm that infers errors from check results | §1 |
| decoder memory | how many past rounds of check results the decoder combines | §1 |
| local decoder | the same simple rules everywhere, each using only neighboring information | §1 |
| transversal CNOT | the standard two-qubit gate (controlled-NOT), applied directly between matching physical qubits of two logical qubits | §1 |
| realistic noise (plain phrase, described inline) | every gate and measurement can fail, including those used for the checks | §1 point 5 |
| idle qubit | a logical qubit that is only stored, with no gates | §2 ¶1 |
| threshold | hardware error rate below which larger codes are more reliable | §2 ¶1 |
| code size | side length of the code's square grid of physical qubits (13 to 41 here) | §2 ¶1 |
| repeated-CNOT circuit | the Autumn test circuit | §2 ¶2 |

*Note:* §1 defines five terms and describes realistic noise inline. §2
defines four: threshold and code size in ¶1, where they are measured. Do not
use "error suppression"; write "how quickly failures fall as codes grow".

Stated once in §1 (point 5) and measured in §2:

- **Research question:** can Lake's decoder keep logical qubits reliable
  through transversal CNOTs under realistic noise, and how much decoder memory
  does it need?
- §2 measures its two parts and refers to them by these names:
  *reliability* (the threshold, and how quickly failures fall as codes grow)
  and *memory* (how the decoder memory it needs grows with code size).

*Note:* one question with two measured parts is easier to follow than two
separate questions. §2 then refers to "the research question" and its parts,
never to a "first" or "second" question.

## Header

- Title: "Local Error Correction for Quantum Logic Gates" (alternatives:
  "Testing Local Error Correction on Quantum Logic Gates under Realistic
  Noise"; "Local Decoding for Fault-Tolerant Quantum Computation" names the
  whole project rather than this year's piece).
- Jinghang Ji, Third Year, Physics and Computer Science.
- Liang Jiang, Professor of Molecular Engineering.

## 1. Research Project Overview

One paragraph, ~220 words.

1. **Promise and fragility** (1 sentence): quantum computers could simulate
   molecules and materials beyond the reach of classical computers, but their
   components fail far too often.
2. **Error correction** (2-3 sentences): a logical qubit is stored across many
   physical qubits that are checked every round, and a decoder infers the
   errors from the check results. Because the checks themselves can fail, the
   decoder combines results from many past rounds; how many it combines is its
   decoder memory. If hardware errors are rare enough, failures fall rapidly
   as codes grow.
3. **Decoder bottleneck** (2 sentences): standard decoders are global. A
   central computer must collect every check result from the whole machine and
   keep pace with it, so data movement and processing grow with the machine. A
   local decoder can instead run on simple classical hardware placed alongside
   the qubits.
4. **What is known** (1-2 sentences): Lake (2025)¹ showed, under simplified
   noise, that his local decoder protects stored information with modest
   classical memory. Selub, Bhardwaj and Lake (2026)² designed new local
   decoders and proved, under simplified noise, that they support a full set
   of operations built mainly by merging and splitting codes.
5. **Gap and research question** (3-4 sentences):
   - Computation also needs fast entangling gates. A transversal CNOT takes one
     step, instead of the many rounds that merging and splitting need, and
     neutral-atom processors already perform it³.
   - But it copies errors between the two logical qubits, mixing the error
     histories that a local decoder must sort out using only local information.
   - Under Prof. Jiang's supervision, [collaborator] and I are asking whether
     error correction can stay local, reliable and cheap while a quantum
     computer computes, not just while it stores information. Our first step
     is the transversal CNOT.
   - State the research question here, as one sentence, and describe
     realistic noise⁴ inline where it first appears. To our knowledge it is
     open.
6. **Significance and your piece** (1-2 sentences): the answer tests whether
   error-corrected computers can run logical gates with simple, distributed
   classical control, and how much classical hardware each logical qubit
   would need. My simulations provide this evidence.

*Note:*

- Who owns the project. The template asks §1 for "the research topic or
  question(s) that your faculty mentor's work addresses (and to which you
  hope to contribute)", and §2 for "your specific contributions to your
  faculty mentor's research". This is generic wording. Research he
  supervises counts as his work, so the template does not require a larger
  group project, and no sentence about his group's wider research is needed.
  - Present the project as yours and [collaborator]'s under his supervision,
    as the September version did ("This project investigates...").
  - Naming [collaborator] here tells the reader who "we" is in §2-§4.
  - It also shows your role. Prof. Jiang called it "the [cellular automaton]
    project that you're working on", with you "doing all the simulations and
    thinking about the designs". He also said a "leading or important role"
    is what strengthens your applications (transcript §7).
- Selub et al., checked in the paper:
  - Their operations use merging and splitting of codes (lattice surgery).
    Transversal CNOT appears only as a future direction (p. 17, Sec. 1.3):
    "Clifford operations could then be implemented using transversal CNOT and
    fold-transversal Hadamard gates on a three-dimensional stack of folded
    surface codes".
  - Their proof uses simplified noise, but footnote 9 (p. 6) says: "Our proof
    readily generalizes to circuit-level noise by applying standard results."
    Point 4 is accurate, but realistic noise alone does not make the question
    new.
  - Their decoders are new constructions, not Lake's, and use "a constant
    density of quantum and classical resources". The memory question
    therefore concerns Lake's decoder, which is why the research question
    names it. Expect to be asked why Lake's decoder matters next to theirs;
    agree the answer with Prof. Jiang (checklist).
  - Claim novelty only for the narrow question: Lake's decoder, through
    transversal CNOTs, under realistic noise, with its performance and memory
    measured in simulation. Keep "to our knowledge"; do not write "first".

## 2. Research Plan and Structure

~390 words plus Figure 1 (~370 in Aptos: take the cut from ¶1 and ¶2).

§2 tells one arc. Autumn built the tools and gave first answers in a
simplified model. Winter repeats the measurements under realistic noise,
first for an idle qubit (the reference), then for the CNOT. Spring extends
them to the largest code sizes and, if needed, improves the decoder. Describe
each phase by the question it answers, not by the procedure.

### ¶1 Role, methods, analysis (~90 words)

- **Role:** I write and run all of the project's simulations and design the
  decoder rules with [collaborator] ([position]), about 10 hours per week,
  meeting regularly with Prof. Jiang. State the split truthfully. Prof.
  Jiang's own description was "doing all the simulations and thinking about
  the designs" (transcript §7).
- **Method:** simulate logical qubits protected by the toric code (a standard
  error-correcting code) and corrected by Lake's local decoder. In each trial
  the computer draws random errors, the decoder sees only the check results,
  and I count how often its correction fails.
  Millions of trials run on the University's Research Computing Center under
  Prof. Jiang's allocation.
- **Analysis:** reliability is measured by the threshold and by how quickly
  failures fall as codes grow; define threshold and code size here. For
  memory, I find the decoder memory beyond which a longer memory no longer
  improves either, and whether it grows like the logarithm of code size
  (cheap) or in proportion to it (costly). Every result is compared with an idle qubit under the same
  noise, so the difference shows what the gates add.

*Note:* the idle comparison need not make the gate decoder look bad.

- The idle qubit is the case Lake's results cover: the same code, noise and
  decoder, without gates. Absolute thresholds depend on the noise model, so
  the comparison is what carries over.
- Some loss is expected for any decoder, because gates add noise. In the
  Autumn model a gate round carries nine times the data errors of an idle
  round, and the gate also copies errors between the logical qubits
  (`plans/meeting_12_11_plan.md` §2.1, `g = 9`). In the realistic model every
  round already contains the gates of the checks, so a transversal CNOT adds
  only about 20-30% to that round's data errors (§5.3, a first-order
  estimate). The gap should then narrow.
- Phrase the result as "threshold estimates at 70-75% of the idle qubit's",
  not as a loss.

### ¶2 Autumn Quarter, completed (~90 words), then Figure 1

- **Built:** extended the simulator to both kinds of quantum error (bit flips
  and phase flips) and to noisy two-qubit gates. Built the repeated-CNOT
  circuit, in which one logical qubit undergoes a long series of CNOTs, each
  with a fresh partner, at a rate I can vary, and tested it in more than
  80,000 processor-hours of simulation (a half-clause, no more).
- **Finding 1 (Fig. 1):** with gates, the threshold estimates stay at 70-75%
  of the idle qubit's, although each gate adds noise and copies errors
  between the two logical qubits.
- **Finding 2 (Fig. 1b):** the decoder needs more memory than prior
  simulations assumed, even without gates. With memory growing like the
  logarithm of code size, the idle qubit's threshold estimate keeps falling as
  codes grow. With memory proportional to code size, it holds steady, while
  for the CNOT circuit a small decline remains (required; do not drop it).

*Note:* sources, all in `docs/implementation.md` unless stated.

- Findings 1-2: §5.2.17-5.2.18. With proportional memory the CNOT circuit's
  estimates fall from 2.17% to 2.02% while the idle qubit's stay at
  2.87-2.90%; the ratio is 0.70-0.75 for every pair of sizes.
- 80,000 processor-hours: the sum of the cluster totals in §4.6.6 for the
  Nov-Dec size, depth and cleanup tests; the full scans add more.

### ¶3 Winter Quarter (~100 words)

Open with why Winter is needed, then three phases in order, each ending in a
milestone; no week numbers.

- **Why** (opening, 1-2 sentences): both Autumn results changed when we
  changed how the simplified model divides errors between gates and
  measurements, so they may not hold on real hardware. With Prof. Jiang I
  therefore designed and prototyped a realistic noise model.
- **Early Winter:** add it to the main simulator and validate it against hand
  calculations and the current simulator. Alongside, test whether faulty
  measurements explain the extra decoder memory, as the Autumn data suggest.
  *Milestone: validated simulator; measurement explanation tested.*
- **Mid-Winter:** the reference case, an idle qubit under realistic noise:
  whether it keeps a threshold, as in Lake's simplified model. *Milestone:
  how the idle qubit's needed memory grows up to size 41.*
- **Late Winter:** the repeated-CNOT circuit, compared with the idle qubit.
  *Milestone: first CNOT results under realistic noise, including whether
  gates need extra memory.*

*Note:*

- Why: at gate gap k = 5 the gate-to-idle threshold ratio was 0.38 under the
  previous convention, in which measurement errors were a tenth of the gate
  error rate (§4.6.2, §5.2.9), against 0.70-0.75 now (§5.2.18). Under the
  previous convention the crossings also stayed level or rose up to L = 19
  (§5.2.13).
- The prototype is saved, uncommitted, in `prototypes/circuit_noise/`; its
  README lists what is validated. Its fault counts match the first-order
  error rates derived by hand (plan §5.3, §5.5), and its pilot crossing is
  about 0.25-0.3%.
- Leave out as too technical, but be ready to explain if asked: the numbers
  in the first bullet; Fowler et al.'s order of the four gates in each check
  circuit (plan §5.2), which stops one fault from spreading into an error that
  counts double; and the prototype's checks.
- The realistic model differs from Lake's, so his threshold value cannot be
  reproduced; Prof. Jiang asked to recover his threshold behavior "at least
  qualitatively" (transcript §5).

### ¶4 Spring Quarter (~70 words)

Two phases.

- **First half:** extend the gate results to the largest code sizes and to
  different gate rates. Also run at error rates well below threshold, to test
  whether the decoder then needs much less memory, as Lake's mathematical
  analysis suggests. If gates turn out to cost much more than idling, improve
  how the decoder handles them: for example, keep more of each partner's
  history (as the summer designs did) or tell it when gates occur.
  *Milestone: complete results up to size 41: threshold estimates, how fast
  failures fall, and the memory trend.*
- **Second half:** draft a manuscript with [collaborator] and Prof. Jiang.
  *Milestone: manuscript draft.*

*Note:*

- The milestone names a measured trend up to size 41, not a "final answer":
  simulations cannot settle what happens at every size.
- Lake's analysis: his threshold proof needs a memory that grows somewhat
  faster than the logarithm of code size, with a factor that grows near the
  threshold, for a modified version of the decoder (plan §4). Well below the
  threshold the needed memory should therefore fall; plan §4's test X2 checks
  this. It is the plan's analytical part and serves §4's goal of connecting
  numerical results with mathematical analysis.
- The design options come from plan §7 (telling the decoder when gates occur)
  and the plan's status line ("rule comparisons resume once the noise model is
  settled"). Both are contingencies, not commitments.

### ¶5 Anticipated outcomes (~40 words)

- Measured answers up to code size 41: the threshold estimates of Lake's
  decoder through transversal CNOTs under realistic noise, how quickly
  failures fall as codes grow, and how the decoder memory it needs grows,
  with its cause.
- Either trend is informative. Logarithmic memory means local decoding stays
  cheap during computation. Proportional memory gives a measured cost and shows
  hardware and decoder designers where to improve. Expectation, stated as one:
  the realistic model has relatively fewer measurement errors, so logarithmic
  memory may suffice.
- Products: a manuscript draft with [collaborator] and Prof. Jiang, and
  documented simulation code.

### Figure 1 (place directly after ¶2)

**Files** in `proposals/figures/`:

- `fig1_autumn.svg`, `.png` (600 dpi), `.pdf`: the version to use. Insert the
  SVG or PNG in Word at 6.5 in wide (full text width), so its text is 8-9 pt.
- `fig1_autumn_slides_style.*`: the same content in the style of `slides/`,
  for comparison only.
- `fig1_autumn_numbers.json`: every plotted number.

**Regenerate** from the project root on Midway:

```bash
module load gcc/13.2.0 python/anaconda-2024.10 texlive/2022
python3 proposals/make_autumn_figure.py           # runs the notebook, ~1 min
python3 proposals/make_autumn_figure.py --cached  # redraws from the JSON
```

The script runs the analysis cells of
`notebooks/cnot_primitive_xz_hub_drift_analysis.ipynb` unchanged, so it uses
the notebook's crossing estimates and 68% intervals. The data come from these
directories under `results/cnot_primitive_xz/p_2q/`:

- `memory_depth/T2d/`;
- `hub_linear_depth/k_5/NL/`;
- `hub_buffer_depth/k_5/NL/`, which holds the L = 13 (Z = 10) and L = 19
  (Z = 15) points of the 0.75 L memory.

**Panels as drawn.**

- **(a)** Repeated-CNOT circuit (gate gap k = 5, N = L gates) with decoder
  memory 0.75 L rounds (Z = 10, 15, 21, 30). It plots failure probability
  against hardware error rate from 1.76 to 2.56%, for L = 13, 19, 27, 39, with
  20,000 trials per point. The shaded band, 2.02-2.16%, spans the three
  crossings of successive sizes.
- **(b)** Threshold estimate for each pair of successive sizes (7 & 13 through
  27 & 39), with 68% error bars:
  - idle qubit, logarithmic memory (dashed, open circles): 2.98, 2.76, 2.53,
    2.28%;
  - idle qubit, proportional memory (solid, filled circles): 2.88, 2.90, 2.90,
    2.87%;
  - repeated-CNOT circuit, proportional memory (solid, squares): 2.17, 2.16,
    2.05, 2.02%, which is 70-75% of the idle qubit.
- **Encoding:** blue is the CNOT circuit (darker means a larger code); orange
  is the idle qubit. The palette passes the color-blindness checks. Every
  series is labeled directly, so there is no legend.

**Caption** (not counted, but it takes page space). Keep "simplified noise
model" in every version, because these 2-3% thresholds will drop under the
realistic model (the pilot crossed at about 0.25-0.3%;
`prototypes/circuit_noise/pilot_out.txt`).

- Default, short (the length used in the page-fit test): *Figure 1. Autumn
  results, simplified noise model. (a) Failure probability versus hardware
  error rate; curves cross at the threshold. (b) Threshold estimates as codes
  grow, with logarithmic (dashed) or proportional (solid) decoder memory.*
  Optionally add: *Error bars: 68% intervals.* The panel titles and direct
  labels carry the rest.
- Long, only if the page allows: *Figure 1. Autumn results in a simplified
  noise model. (a) Probability that a logical qubit fails during the
  repeated-CNOT circuit, versus hardware error rate, for four code sizes. The
  shaded band, where the curves cross, marks the threshold. (b) Threshold
  estimates from pairs of successive code sizes, for an idle qubit and the
  repeated-CNOT circuit, with decoder memory growing logarithmically (dashed)
  or in proportion to code size (solid). Error bars show 68% intervals.*
- Panel (b) only: *Figure 1. Threshold estimates as codes grow, in the
  simplified Autumn noise model, for an idle qubit and the repeated-CNOT
  circuit, with decoder memory growing logarithmically (dashed) or in
  proportion to code size (solid).*

**Page fit.** The figure is 6.5 × 2.45 in. A LaTeX test approximated Word's
single spacing (13.8 pt leading, 4 pt between paragraphs, 9 in of text
height). Lines by which §2 overruns one page:

| §2 body words + caption | Times-like | Helvetica-like (stand-in for Aptos) |
| --- | --- | --- |
| 430 + long | +4.5 | +8.7 |
| 390 + short | +0.9 | +2.9 |
| 370 + long | +1.5 | not run |
| 370 + short | fits (-0.1) | +1.9 |
| 350 + short | fits (-2.1) | +0.7 |

- Times New Roman: ~370-390 words with the short caption keep both panels
  at about one page.
- Aptos: keep only panel (b), or accept 2-3 lines over; the template asks for
  "roughly one page or less". The script needs a small change for a
  one-panel version.
- Word breaks lines differently from LaTeX, so check the real page.

**Sizes 27 and 39 are not prime.**

- Why these sizes: the Autumn scans followed Lake's rule, the smallest odd
  size at each new logarithmic memory depth (5, 7, 9, 13, 19, 27, 39). They
  were finished before the Dec 11 decision to use primes (plan D8, §2.3).
- Why primes: the meeting did not record a reason. A candidate is an
  arithmetic effect of sizes that share a factor with the decoder's own step
  counts, such as its 3 message sweeps per round; L = 9 ran worse than its
  neighbours (`docs/implementation.md` §5.2.9-5.2.10). Like 9, both 27 and 39
  are multiples of 3.
- Effect on Figure 1: no sign of it. The logarithmic-memory decline already
  appears between the all-prime pairs 7 & 13 and 13 & 19. With proportional
  memory the idle qubit's estimates are flat through 27 & 39, with no dip at
  19 & 27. No prime data exist above 19 under the current noise model, so
  keep the figure as the record of Autumn; the proposal need not mention
  primes.
- Winter uses 5, 7, 11, 13, 19, 29, 41 (plan §2.3), which is why ¶3 says "up
  to 41".

## 3. Preparation for Research

One paragraph, ~145 words, in three beats written as connected sentences, not
as a list. The strongest evidence of preparation is the work on this project
itself; coursework and the other lab support it.

1. **This project** (~80 words): in summer I set up and validated the
   simulation of Lake's decoder, reproducing his published memory threshold
   (about 1.5%). I then implemented and compared two ways to carry decoder
   information through a CNOT. One keeps the decoder's cost fixed but was less
   accurate; the other was about as accurate as for an idle qubit, but its
   cost grows with every gate, so it cannot scale to long computations. We
   continued with the first, and this project measures how well it performs.
   The work built the three skills the plan needs: simulation code in Julia,
   thousands of parallel runs on the University's computing cluster, and
   threshold estimates with statistical error bars. Do not repeat the Autumn
   work, which §2 gives.
2. **Coursework** (~40 words): Advanced Quantum Mechanics (autumn) covered
   quantum information, error correction and the toric code, the code I
   simulate. Prof. Jiang's Advanced Quantum Information and Computation, which
   I take this Winter alongside the plan, covers how errors spread through
   gates, which the realistic noise model must capture.
3. **Hardware** (~25 words): [one sentence: your role in Prof. Chin's group
   and what it taught you about real hardware; only what is true]. §4 refers
   back to it.

*Note:*

- The baseline file arrived complete in the first commit, with the header
  "imported from common functions". Write "set up and validated", not
  "wrote". The CNOT extensions and everything after them are your code.
- The current simulator (`cnot_primitive_xz.jl`) uses the first rule (the
  primitive rule of `AGENTS.md`). No new design has replaced it, so do not
  imply one.
- Formal training (e.g. Research Computing Center workshops, lab safety
  training): add only if true and words allow. The template mentions health
  and safety training, but a computational project does not need it.

## 4. Motivation for Research Experience and Benefit of the Grant

One paragraph, ~195 words.

1. **Motivation** (~95 words): [your Autumn story, 3-4 sentences in your
   words, answering these prompts. What surprised you? (Larger codes did
   worse than smaller ones at error rates where they should have done
   better.) What did you do? (You ruled out explanations one at a time; the
   decisive test removed the gates, and the problem stayed.) What made you
   want to understand why it happened, even after a longer memory fixed it?
   (Only if true.) What did it teach you, and why does it make you want to
   continue?]
2. **Goals** (~55 words):
   - A PhD in quantum information (applying in fall 2027).
   - What the project gives you: a manuscript built on your simulations;
     learning to connect numerical results with mathematical analysis, to see
     why a decoder works and where it fails (Spring's comparison with Lake's
     analysis is the concrete case); a profile that joins this theory with
     the hardware of Prof. Chin's group (refer back to §3; do not re-describe
     the lab).
3. **Grant** (~45 words):
   - *Continuity:* each result decides the next run, and a break costs more
     than the hours missed. Example: when we changed our noise assumptions in
     November, the whole simulation campaign had to be rerun.
   - *Time:* the stipend replaces [N] h/week of [grading/TA work] that would
     otherwise compete with the 10 hours per week the plan needs.

*Note:* keep this section personal. Broad significance belongs in §1 only.

- The template asks for motivation that is "detailed and specific to you" and
  warns against generalities; the story in point 1 provides that.
- Facts of that story (`docs/implementation.md`): in November the CNOT
  circuit's threshold estimates kept falling as codes grew, with no crossing
  above 1.76% up to size 39 (§5.2.13). A longer final cleanup changed nothing
  (§5.2.15). A longer decoder memory removed most of the fall (§5.2.14,
  §5.2.16-5.2.17). An idle qubit, with no gates, fell the same way and held
  steady with the longer memory (§5.2.18). The cause was therefore the
  decoder's memory, not the gates.
- Writing it without jargon: tell the reasoning, not the procedure. Use only
  terms that §1-§2 already define, and spend the words on what surprised you,
  how you worked, and what it taught you. Do not restate the finding, which
  §2 already gives.

  | In the results | In §4 |
  | --- | --- |
  | crossings fell with size | larger codes, which should be more reliable, failed more often |
  | cleanup-time test | leave out, or "I ruled out simpler explanations first" |
  | buffer depth, linear depth | the decoder's memory (defined in §1) |
  | memory runs without CNOTs | the same test on a qubit with no gates: same problem, so the gates were not to blame |
  | CPU-hours, sizes, error rates | leave out |
- [N] in point 3: the hours per week of paid work, such as grading or TA
  work, that the stipend would replace.

The template defines the grant as a stipend for your time, so do not mention
computing costs. Prof. Jiang's comments on research output and the
theory-plus-AMO profile are in `docs/meeting_12_11_transcript.md` §6-7.

## References

Footnotes, not counted.

1. E. Lake, "Local active error correction from simulated confinement,"
   arXiv:2510.08056 (2025).
2. N. Selub, A. Bhardwaj, and E. Lake, "Local decoders for fault-tolerant
   quantum computation and translation-invariant stabilizer codes,"
   arXiv:2609.11457 (2026).
3. D. Bluvstein et al., "Logical quantum processor based on reconfigurable
   atom arrays," Nature 626, 58 (2024). [Verify.]
4. A. G. Fowler, M. Mariantoni, J. M. Martinis, and A. N. Cleland, "Surface
   codes: Towards practical large-scale quantum computation," Phys. Rev. A 86,
   032324 (2012).

## Before submitting

- [ ] Send the draft to Prof. Jiang by Dec 16 so there is time to revise
      (template key advice), with the Quad recommendation link (transcript §8).
      Ask how to answer "why Lake's decoder" next to Selub et al.'s
      constant-resource decoders (§1 note).
- [ ] Choose the font (Times New Roman or Aptos) before the final layout.
- [ ] Verify: the Bluvstein citation; exact course titles and numbers.
- [ ] Fill in: [collaborator]'s name, spelled correctly (the meeting
      transcript has "Rossoneri"), and position; stipend-versus-grading
      hours; §3 point 3 (Prof. Chin's group); the §4 story.
- [ ] If you will be away from campus during Winter or Spring, add the
      sentence the template requires. No human subjects, so no IRB statement.
- [ ] Count body words only; end with "Word Count: N".
- [ ] Check that Section 2 is about one page; if not, shrink Figure 1 to
      panel (b).
