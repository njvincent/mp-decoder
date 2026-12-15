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
| At most 1,000 words of body text; word count at the end | Budget below (~980) |
| Well-educated non-expert reader; jargon-free; few acronyms | One acronym (CNOT), defined once; every technical term defined once (table below) |
| §1: mentor's research question; high-level problem; what is known; gap; broader significance; how your piece contributes | §1, points 1-6 |
| §2: your specific contributions; tasks; methods and tools; analysis; anticipated outcomes | §2, ¶1-¶5 |
| §2: timeline with milestones per phase, covering Autumn, Winter, Spring; Winter applicants summarize Autumn; 10-13 h/week | §2 ¶1 (hours), ¶2 (Autumn), ¶3-¶4 (milestones) |
| §2: time away from campus; human subjects (IRB) | Not applicable; see the checklist |
| §2: roughly one page or less | ~440 words plus a small figure; see Figure 1 sizing |
| §3: coursework; research training, including health and safety; prior research; skills tied to tasks | §3, points 1-4 |
| §4: specific personal motivation; academic and post-graduate goals; importance of funding; stipend supports your time, not expenses | §4, points 1-3 |
| Key advice: work with your mentor and leave time to revise | Checklist: draft to Prof. Jiang by Dec 16 |

## Format and word budget

- Single spaced, 12-point font, 1-inch margins.
- Body-word budget: §1 ~210, §2 ~440, §3 ~150, §4 ~180; total ~980.
- Not counted: header, section headings, footnotes and references, figure
  caption, the word-count line. Keep them short.

## Terms and the two research questions

Define each term once, where shown, and reuse it unchanged.

| Term | Plain definition | Defined in |
| --- | --- | --- |
| logical qubit | one reliable qubit stored across many physical qubits | §1 |
| decoder | classical algorithm that infers errors from check results | §1 |
| code size | side length of the code's square grid of physical qubits (13 to 41 here) | §1 |
| threshold | hardware error rate below which larger codes are more reliable | §1 |
| local decoder | the same simple rules everywhere, each using only neighboring information | §1 |
| transversal CNOT | the standard two-qubit gate (controlled-NOT), applied directly between matching physical qubits of two logical qubits | §1 |
| realistic noise model | every gate and measurement can fail, including those used for the checks | §1 |
| decoder memory | how many past rounds of check results the decoder keeps | §1 |
| idle qubit | a logical qubit that is only stored, with no gates | §2 ¶1 |
| error suppression | how much the error per gate falls each time the code grows | §2 ¶1 |
| repeated-CNOT circuit | the Autumn test circuit | §2 ¶2 |

Stated in §1, answered in §2:

- **First question:** can a local decoder keep transversal CNOTs reliable
  under realistic noise?
- **Second question:** how much decoder memory does it need as the machine
  grows?

## Header

- Title: "Local Error Correction for Quantum Logic Gates" (alternative: "Testing
  Local Error Correction on Quantum Logic Gates under Realistic Noise").
- [Full name], [year of study], [major].
- Liang Jiang, [academic title; verify, e.g. Professor, Pritzker School of
  Molecular Engineering].

## 1. Research Project Overview

One paragraph, ~210 words.

1. **Promise and fragility** (1 sentence): quantum computers could simulate
   molecules and materials beyond the reach of classical computers, but their
   components fail far too often.
2. **Error correction** (1-2 sentences): a logical qubit is stored across many
   physical qubits that are checked every round, and a decoder infers the
   errors from the check results. Below the threshold, larger codes suppress
   errors rapidly.
3. **Decoder bottleneck** (2 sentences): standard decoders are global. A
   central computer must collect every check result from the whole machine and
   keep pace with it, so data movement and processing grow with the machine. A
   local decoder can instead run on simple classical hardware placed alongside
   the qubits.
4. **What is known** (1-2 sentences): Lake (2025)¹ showed, under simplified
   noise, that a local decoder protects stored information with modest
   classical memory. Selub, Bhardwaj and Lake (2026)² extended local decoding,
   on paper and under simplified noise, to a full set of operations built
   mainly by merging and splitting codes.
5. **Gap** (3 sentences):
   - Computation also needs fast entangling gates. A transversal CNOT takes one
     step, instead of the many rounds that merging and splitting need, and
     neutral-atom processors already perform it³.
   - But it copies errors between the two logical qubits, mixing the error
     histories that a local decoder must sort out using only local information.
   - Prof. Jiang's group develops local decoders for such gates. Open, to our
     knowledge: the first and second questions. Define realistic noise and
     decoder memory here.
6. **Significance and your piece** (1-2 sentences): the answers decide whether
   error-corrected computers can run logical gates with simple, distributed
   classical control, and what classical hardware each logical qubit needs. My
   simulations provide this evidence.

*Note:* Selub et al. do not claim transversal CNOTs (partly from a summary of
the paper's text; confirm in the paper). Keep "to our knowledge" and avoid
"first" unless confirmed.

## 2. Research Plan and Structure

~440 words plus Figure 1.

### ¶1 Role, methods, analysis (~80 words)

- **Role:** I write and run all of the project's simulations and help design
  the decoder rules, with Prof. Jiang and a collaborator, about [10-13] hours
  per week with regular meetings.
- **Method:** simulate logical qubits protected by the toric code (a standard
  error-correcting code) and corrected by Lake's local decoder. Millions of
  randomized trials run on the University's Research Computing Center under
  Prof. Jiang's allocation.
- **Analysis:** I answer the first question by measuring the threshold and the
  error suppression, and the second by finding the smallest decoder memory that
  keeps both. Each is compared with an idle qubit under the same noise; the
  difference is the cost of the gate.

### ¶2 Autumn Quarter, completed (~110 words), then Figure 1

- **Built:** extended the simulator to both kinds of quantum error (bit flips
  and phase flips) and to noisy two-qubit gates. Built the repeated-CNOT
  circuit, in which one logical qubit undergoes a long series of CNOTs, each
  with a fresh partner, at a fixed rate.
- **Scale:** more than 80,000 processor-hours of simulations.
- **Finding 1 (Fig. 1):** the circuit's threshold is 25-30% below the idle
  qubit's.
- **Finding 2 (Fig. 1b):** the decoder needs more memory than prior
  simulations assumed. With memory growing like the logarithm of code size, the
  idle qubit's threshold estimate keeps falling as codes grow; with memory
  proportional to code size, it holds steady. For the CNOT circuit a small
  decline remains.
- **Finding 3, and the plan:** the gate's cost depended strongly on how noise
  is split between gates and measurements. With Prof. Jiang I designed the
  realistic noise model, using the standard gate order⁴, prototyped it, checked
  it against hand-calculated error rates, and set the plan below.

*Note:* sources, all in `docs/implementation.md` unless stated.

- Findings 1-2: §5.2.17-5.2.18.
- Finding 3: §5.2.9 against §5.2.18; the gate-to-idle threshold ratio at gate
  gap k = 5 is about 0.4 under the previous convention and 0.70-0.75 under the
  current one.
- 80,000 processor-hours: the sum of the cluster totals in §4.6.6 for the
  Nov-Dec size, depth and cleanup tests; the full scans add more.
- Prototype checks: `plans/meeting_12_11_plan.md` §5.3 and §5.5.

### ¶3 Winter Quarter (~110 words)

- **Weeks 1-3:** integrate the realistic noise model into the main simulator,
  first confirming that it reproduces Lake's published threshold. Meanwhile,
  vary individual noise sources in the current model to test whether faulty
  measurements drive the extra memory need, as the Autumn data suggest.
  *Milestone: validated simulator; published result reproduced; measurement
  hypothesis tested.*
- **Weeks 4-7:** the idle qubit under the realistic model: its threshold, and
  whether decoder memory can grow like the logarithm of code size or must grow
  in proportion to it, for code sizes up to 41. *Milestone: second question
  answered for an idle qubit.*
- **Weeks 8-10:** the same for the repeated-CNOT circuit, compared with the
  idle qubit. *Milestone: first answers to both questions for gates, including
  whether gates need extra decoder memory.*

### ¶4 Spring Quarter (~90 words)

- **Weeks 1-5:** complete the gate results at the largest code sizes, for
  different gate rates, and at error rates well below threshold. If the gate
  steps limit performance, test telling the decoder when gates occur so that it
  weights those steps more. *Milestone: final answers to both questions.*
- **Weeks 6-10:** draft a manuscript with the group. Stretch goal, as a first
  step toward a universal gate set: the Hadamard gate, a second basic gate that
  exchanges the two kinds of error and so fits the current simulator, in short
  circuits mixed with CNOTs. *Milestone: manuscript draft; (stretch) first
  mixed-gate results.*

### ¶5 Anticipated outcomes (~50 words)

- Answers to the two questions: the threshold and error suppression of a local
  decoder for transversal CNOTs under realistic noise, and the decoder memory
  it needs, with its cause.
- Either answer is informative. Logarithmic memory means local decoding stays
  cheap during computation. Proportional memory gives a measured cost and shows
  hardware and decoder designers where to improve. Expectation, stated as one:
  the realistic model has relatively fewer measurement errors, so logarithmic
  memory may suffice.
- Products: a manuscript draft with the group, documented simulation code,
  and (stretch) mixed-gate results.
- Optional, if words allow: the remaining ingredients of a universal gate set
  need codes with edges and are a natural next project.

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

**Caption** (not counted): *Figure 1. Autumn results in a simplified noise
model. (a) Probability that a logical qubit fails during the repeated-CNOT
circuit, versus hardware error rate, for four code sizes. The shaded band,
where the curves cross, marks the threshold. (b) Threshold estimates from
pairs of successive code sizes, for an idle qubit and the repeated-CNOT
circuit, with decoder memory growing logarithmically (dashed) or in proportion
to code size (solid). Error bars show 68% intervals.*

**Size.** 6.5 × 2.45 in. If Section 2 then runs over about one page, keep only
panel (b); the script needs a small change to produce a one-panel version.
Keep "simplified noise model" in the caption, because these 2-3% thresholds
will drop under the realistic model (the pilot gave about 0.3%).

## 3. Preparation for Research

One paragraph, ~150 words.

1. **Summer research** (~55 words): I set up and validated the baseline
   simulation of Lake's decoder, reproducing his published memory threshold
   (about 1.5%). I then implemented and compared two ways to carry decoder
   information through a CNOT: one cheap but less accurate, the other accurate
   but with classical cost growing with every gate. That trade-off shaped the
   current design. Autumn work is in §2; do not repeat it here.
2. **Experimental research** (~20 words): [one sentence on your role in Prof.
   Chin's ultracold-atom group and what it taught you about real hardware;
   only what is true]. §4 refers back to this sentence.
3. **Skills tied to tasks** (~40 words):
   - simulation code in Julia, for integrating the realistic noise model;
   - running thousands of parallel jobs on the University's computing cluster,
     for the benchmark campaigns;
   - statistical analysis of results across code sizes, with error bars, for
     the thresholds and the memory rule.

   [Optional, only if true: formal training, e.g. Research Computing Center
   workshops, or lab safety training from Prof. Chin's group. The template
   lists health and safety training.]
4. **Coursework tied to tasks** (~35 words):
   - Advanced Quantum Mechanics (autumn), which covered quantum information,
     error correction and the toric code, the code I simulate;
   - Prof. Jiang's Advanced Quantum Information and Computation (winter),
     which covers how errors propagate through gates, exactly what the
     realistic noise model must capture. It runs alongside the Winter plan.

*Note:* the baseline file arrived complete in the first commit, with the
header "imported from common functions". Write "set up and validated", not
"wrote". The CNOT extensions and everything after them are your code.

## 4. Motivation for Research Experience and Benefit of the Grant

One paragraph, ~180 words.

1. **Motivation** (~80 words):
   - [One concrete Autumn episode, in your words: larger codes performing
     worse than expected; tracing it to the decoder's memory by testing one
     hypothesis at a time; what that showed you about the problem.]
   - Then: the project joins the theory of protecting quantum information with
     the hardware you work on in Prof. Chin's group. Refer back to §3; do not
     re-describe the lab.
2. **Goals** (~50 words):
   - A PhD in quantum information (applying in fall 2027).
   - What the project gives you: a manuscript built on your simulations; the
     experience of carrying a research question from design to results; a
     profile that spans theory and experiment.
3. **Grant** (~50 words):
   - *Continuity:* each result decides the next run, and a break costs more
     than the hours missed. Example: the November 17 noise-convention change
     meant redoing the full simulation campaign.
   - *Time:* the stipend replaces [N] h/week of [grading/TA work] that would
     otherwise compete with the 10-13 h/week the plan needs.

*Note:* keep this section personal. Broad significance belongs in §1 only.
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
- [ ] Verify: the Bluvstein citation; Prof. Jiang's academic title; the
      "to our knowledge" claim in §1; exact course titles and numbers.
- [ ] Fill in: name, year, major; weekly hours; stipend-versus-grading hours;
      §3 point 2; the §4 episode.
- [ ] If you will be away from campus during Winter or Spring, add the
      sentence the template requires. No human subjects, so no IRB statement.
- [ ] Count body words only; end with "Word Count: N".
- [ ] Check that Section 2 is about one page; if not, shrink Figure 1 to
      panel (b).
