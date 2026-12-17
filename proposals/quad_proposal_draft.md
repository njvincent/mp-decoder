**Local Error Correction for Quantum Logic Gates**\
Jinghang Ji, Third Year, Physics and Computer Science\
Liang Jiang, Professor of Molecular Engineering

## 1. Research Project Overview

A quantum computer can make a mistake while checking for one. A missed error
could change the predicted outcome of a chemical reaction. Researchers
protect a quantum bit, or qubit, by spreading its information across a grid
of physical qubits. A check can give a false warning, so a program called a
decoder compares repeated readings to decide what to correct. As grids grow,
one computer may struggle to keep up. A local decoder shares the work among
neighboring processors. Ethan Lake showed that his decoder can protect
stored information under simplified assumptions about errors.[^1]
Calculations also require operations called gates that let qubits interact.
One way to connect two protected qubits takes several rounds of checks.[^2]
Under Professor Jiang’s supervision, my collaborator and I are adapting
Lake’s decoder for a controlled-NOT gate. It connects two grids in one step
by acting on matching pairs of qubits. One qubit controls whether its
partner flips, so an error in the first can affect both. Correcting the
second grid may require earlier readings from the first. How reliably can
this decoder protect a qubit through repeated gates when both gates and
checks can fail?

## 2. Research Plan and Structure

My collaborator and I design the correction rules. I write and run
simulations on the University’s computing cluster. I work ten hours a week
throughout the academic year and meet regularly with Professor Jiang.

I simulate a protected qubit storing information or interacting with a new
partner at each gate. I introduce random faults. The decoder sees only check
results. I track the faults separately to judge whether the correction
worked.

I estimate the threshold from thousands of trials. Below this hardware error
rate, larger grids fail less often. At each size, I vary memory per
processor and find the lowest setting that matches the best failure rate
within statistical uncertainty.

In Autumn, I modeled faults in repeated gates. With limited memory for past
checks, threshold estimates fell as grids grew, even during storage. More
memory stabilized estimates for storage and reduced the decline with gates.
Doubling memory cut failures from 8.1% to 1.9% in one test. Tripling it gave
no clear further benefit.

![After 39 gates the protected qubit failed in 8.1% of trials with the original memory, 1.9% with twice that memory and 2.1% with three times as much.](figures/fig1_memory.svg)

*Figure 1. Failure rate after 39 gates with the same grid and hardware error rates.*

I suspect extra memory helps most when checks are unreliable. A longer
record helps distinguish false warnings from persistent errors. Earlier
tests assumed fewer faulty readings per qubit error and showed less decline
in the threshold. They also used smaller grids. To separate these effects, I
will compare several grid sizes early in Winter. At each size, I will vary
the relative rates of qubit, measurement, and gate errors.

I will also test a more realistic model. Autumn’s simulations treated qubit
errors and faulty readings separately. In hardware, a single fault can
disturb a qubit and distort the reading. Professor Jiang and I built a
prototype that simulates the operations inside each check. I will add it to
our simulator and finish testing it against hand calculations. By
mid-Winter, I will estimate the threshold and memory needs for storage. By
quarter’s end, I will complete the comparison with repeated gates.

In Spring, I will test whether memory per processor doubles when grid width
doubles. I expect to need less memory when errors are rare. If failures
cluster after gates, I will try increasing memory temporarily after each
gate. Some calculations require specially prepared quantum states. If time
permits, I will measure how often transferring one into a protected qubit
introduces errors. By Spring’s end, I will draft a paper with our team. Our
results will help designers estimate how much extra memory, if any, repeated
gates require.

## 3. Preparation for Research

Last summer, I reproduced Lake’s published threshold for storage. Repeating
that test helps me catch mistakes as I revise our simulator. I also compared
two ways to retain information across gates. Saving a separate copy at every
gate became costly, so we chose a method that reuses memory. I use the
programming language Julia to run trials in parallel, a technique I learned
in systems programming. I estimate how much failure rates could vary by
chance before interpreting small differences. My quantum mechanics courses
taught me how checks reveal errors. This Winter, I plan to study how errors
spread through gates in Professor Jiang’s quantum information course.

## 4. Motivation for Research Experience and Benefit of the Grant

When the decoder struggled on larger grids, I wondered if I was stopping the
simulations too soon. I gave the decoder four times as long to finish its
corrections. It finished in almost every trial, yet the failure rate barely
changed. I enjoyed ruling out explanations one by one. More time could do
little if the decoder had already discarded a crucial reading. Giving it
more memory helped, but I still wanted to know which readings mattered and
why. To prepare for a PhD in quantum information, I want to learn to turn a
mathematical explanation into a prediction I can test. Writing the paper
with Professor Jiang will help me judge which conclusions the evidence
supports. When we revised our assumptions in November, we had to rerun our
comparisons. Each result shaped the next test. The Quad stipend would help
me set aside ten hours a week alongside my coursework. I could investigate
an unexpected result, discuss possible explanations with Professor Jiang,
and test them before our next meeting.

[^1]: E. Lake, “[Local active error correction from simulated confinement](https://arxiv.org/abs/2510.08056)” (2025).
[^2]: N. Selub, A. Bhardwaj, and E. Lake, “[Local decoders for fault-tolerant quantum computation and translation-invariant stabilizer codes](https://arxiv.org/abs/2609.11457)” (2026), pp. 4, 6, 17.

**Word Count: 870**
