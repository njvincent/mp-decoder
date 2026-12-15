# Example proposal text (to paraphrase, not to submit as is)

This text follows the sentence plan in `proposals/quad_proposal_outline.md`.
`[Brackets]` mark facts only you can supply. The check of requirements and
coherence is at the end of this file. The proposal starts below the line.

---

**Local Error Correction for Quantum Logic Gates**

Jinghang Ji, Third Year, Physics and Computer Science

Liang Jiang, Professor of Molecular Engineering

## 1. Research Project Overview

Quantum computers could simulate molecules and materials beyond classical
reach, but their quantum bits, or qubits, fail far too often. An
error-correcting code stores each logical qubit across many physical qubits
that are checked every round, and a classical decoder infers errors from the
check results. Because the check measurements themselves can fail, the decoder
combines many past rounds; how many is its decoder memory. Standard decoders
send every check result to one central computer, a load that grows with the
machine; a local decoder instead applies the same simple rules everywhere,
using only neighboring information. Lake showed that his local decoder
protects stored information with modest memory¹, and Selub et al. designed new
local decoders for every operation a computation needs²; both assume
simplified noise. Their two-qubit gates merge and split codes over many
rounds; a transversal controlled-NOT (CNOT) takes one step, applying the
standard two-qubit gate between matching physical qubits of two logical
qubits, as neutral-atom processors already do³. But it also copies errors
between them, which a local decoder must sort out. Under Prof. Jiang's
supervision, [collaborator] and I are extending Lake's decoder from storage to
computation, starting with this gate. Our question: does Lake's decoder keep
logical qubits reliable through transversal CNOTs under realistic noise, where
every gate and measurement can fail⁴, and how much decoder memory does it
need? To our knowledge this is open; the answer tests whether quantum
computers can compute with simple, distributed classical control, and my
simulations provide the evidence.

## 2. Research Plan and Structure

I write and run all our simulations and design the decoder rules with
[collaborator], working about 10 hours a week and meeting regularly with Prof.
Jiang. In each simulated trial, the computer draws random errors on logical
qubits protected by the toric code, a standard error-correcting code; Lake's
decoder sees only the check results, and I count how often it fails. From many
trials I estimate the threshold, the hardware error rate below which larger
codes fail less often, and how the decoder's memory needs grow with code size,
the side length of the qubit grid. Every result is compared with an idle
qubit, one that is only stored, to show what the gates add.

In Autumn I extended our simulator to both kinds of quantum error and to noisy
gates, and created the repeated-CNOT circuit, in which one logical qubit
undergoes many CNOTs with fresh partners. With gates, threshold estimates stay
at 70-75% of the idle qubit's, despite the noise gates add (Fig. 1). The
decoder needs more memory than earlier simulations assumed, even without
gates: with memory growing logarithmically with code size, threshold estimates
fall as codes grow; with memory proportional to code size, they hold steady
for the idle qubit and decline only slightly with gates (Fig. 1b).

![Figure 1](figures/fig1_autumn.png)

*Figure 1. Autumn results, simplified noise model. (a) Failure probability
versus hardware error rate; curves cross at the threshold. (b) Threshold
estimates as codes grow, with logarithmic (dashed) or proportional (solid)
decoder memory. Error bars: 68% intervals.*

Both findings changed when we changed how our simplified noise model divides
errors between gates and measurements, so they may not hold on real hardware.
With Prof. Jiang I designed and prototyped a realistic noise model. Early
Winter ends with a validated simulator, checked against hand calculations, and
a test of whether faulty measurements explain the extra memory. By mid-Winter
I will have the idle qubit's threshold and memory needs up to code size 41,
and by Winter's end, first repeated-CNOT results, including whether gates need
extra memory.

Early Spring ends with complete results up to size 41, including a test of
whether much less memory suffices well below the threshold, as Lake's
mathematical analysis suggests. If gates prove much costlier than idling, I
will adapt how the decoder handles them. Late Spring ends with a manuscript
draft, written with [collaborator] and Prof. Jiang.

I expect logarithmic memory to suffice under realistic noise, where faulty
measurements make up a smaller share of errors. Either outcome is useful:
logarithmic memory keeps local decoding cheap during computation; proportional
memory gives a measured cost that shows where hardware and decoders must
improve.

## 3. Preparation for Research

Last summer I set up and validated our simulation of Lake's decoder,
reproducing his published threshold, and compared two ways to carry decoder
information through a CNOT: one cheap but less accurate, the other accurate
but costlier with every gate; we chose the first. This built the skills the
plan needs: simulation code in Julia, thousands of parallel jobs on the
University's computing cluster, and threshold estimates with statistical error
bars. Advanced Quantum Mechanics covered error correction and the toric code;
this Winter, Prof. Jiang's Advanced Quantum Information and Computation will
cover how errors spread through gates, which the realistic noise model must
capture. In Prof. Chin's atomic physics group, [your role, in a few words], I
[what it showed you about how real hardware fails], which keeps my noise
models tied to real devices.

## 4. Motivation for Research Experience and Benefit of the Grant

In November my threshold estimates kept falling as codes grew, when they
should have settled at one value. I ruled out simpler explanations one at a
time; the decisive test removed the gates, and an idle qubit failed the same
way, so the gates were not to blame. A longer memory largely fixed the problem, but I
still want to know why it was needed, a question my Winter plan now tests. [It
taught me to treat a surprising result as information, and it is the kind of
problem I want to keep solving.] I plan to pursue a PhD in quantum
information, applying in fall 2027. This project would give me a manuscript,
practice in connecting numerical results with mathematical analysis, as in
Spring's test of Lake's analysis, and, with my work in Prof. Chin's group, a
background in both theory and hardware. Funding matters because the work is
iterative: each result decides the next run, and when we changed our noise
assumptions in November, every simulation had to be rerun. The stipend would
replace [N] hours per week of [grading], protecting the 10 hours the plan
needs.

---

¹ E. Lake, "Local active error correction from simulated confinement,"
arXiv:2510.08056 (2025).

² N. Selub, A. Bhardwaj, and E. Lake, "Local decoders for fault-tolerant
quantum computation and translation-invariant stabilizer codes,"
arXiv:2609.11457 (2026).

³ D. Bluvstein et al., "Logical quantum processor based on reconfigurable atom
arrays," Nature 626, 58-65 (2024).

⁴ A. G. Fowler, M. Mariantoni, J. M. Martinis, and A. N. Cleland, "Surface
codes: Towards practical large-scale quantum computation," Phys. Rev. A 86,
032324 (2012).

Word Count: [N]
