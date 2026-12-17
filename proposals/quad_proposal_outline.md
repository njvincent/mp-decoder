# Quad Undergraduate Research Scholars · Winter 2027 proposal outline

**Local Error Correction for Quantum Logic Gates**\
Jinghang Ji, Third Year, Physics and Computer Science\
Liang Jiang, Professor of Molecular Engineering

## 1. Research Project Overview

*One paragraph, about 190 words*

- **Why checking for errors is hard.** A missed error could change the
  predicted outcome of a chemical reaction. To protect a quantum bit, or
  qubit, researchers spread its information across a grid of physical
  qubits. A warning could reflect an error in a qubit or a faulty check.
  A program called a decoder compares repeated readings to decide what
  to correct.
- **What researchers know.** One computer can struggle to process all the
  readings as a grid grows. A local decoder shares the work among small
  processors that communicate with their neighbors. Ethan Lake showed that
  his decoder can protect stored information under simplified assumptions
  about errors.[^1]
- **Why calculations pose a new problem.** Calculations require operations
  called gates that let one qubit influence another. One way to connect
  two protected qubits takes several rounds of checks.[^2] Under Professor
  Jiang’s supervision, my collaborator and I are adapting Lake’s decoder
  for a controlled-NOT gate that acts on matching pairs across two grids
  in one step.
- **Why the decoder needs evidence from both grids.** In each pair, one
  qubit controls whether the other flips. An error in the first can affect
  both. Correcting the second grid may require readings from the first
  grid before the gate.
- **Main research question.** How reliably can this decoder protect a qubit
  through repeated gates when both gates and checks can fail?

## 2. Research Plan and Structure

*Roughly one page, about 400 words plus one small figure*

**My role and the comparison**

- Design the correction rules with my collaborator. Write and run the
  simulations on the University’s computing cluster. Work about ten hours
  each week throughout the academic year and meet regularly with Professor
  Jiang.
- Compare storage alone with a calculation in which each gate connects the
  same protected qubit to a new partner. Introduce random faults in both
  tasks. The decoder sees only check results. I record the actual faults
  separately to judge whether the corrected output is right.

**How I measure reliability and its cost**

- Count failures over thousands of trials. Compare different grid sizes
  at the same hardware error rate. Estimate the *threshold* by finding the
  error rate below which the larger grid fails less often.
- Each processor needs memory for information from earlier checks. For
  each grid size and error rate, test several memory settings. Identify
  the smallest setting that matches the best observed reliability within
  the uncertainty of the estimates. Compare that setting across sizes
  and between the two tasks.

**Autumn findings**

- I extended the simulator to include repeated gates that can fail. With
  limited memory, the estimated threshold fell as grids grew. The trend
  persisted during storage, so the gates could not fully explain it.
- More memory stabilized the estimates for storage and reduced the decline
  with gates. In one 39-gate simulation, doubling memory cut the failure
  rate from **8.1% to 1.9%**. Tripling it gave no clear further benefit.
- Place [Figure 1](figures/fig1_memory.svg) here. It shows how often the
  protected qubit failed at the end of the sequence. The grid and hardware
  error rates stayed the same for all three settings.

**Winter experiments and milestones**

- **Explain the Autumn pattern.** Extra memory may help most when readings
  are unreliable because a longer record helps distinguish false warnings
  from persistent errors. Earlier tests assumed fewer faulty readings
  relative to qubit errors and showed less decline. They also used smaller
  grids. Early in Winter, vary the relative rates of qubit, measurement,
  and gate errors across several grid sizes to separate these effects.
- **Test a more realistic model.** Autumn’s model introduced qubit errors
  and faulty readings separately. In hardware, one fault inside a check
  can disturb a qubit and distort the reading. Professor Jiang and I built
  a prototype that simulates those operations. Integrate it into the main
  simulator and finish validation against hand calculations.
- **By mid-Winter**, estimate the threshold and memory needs for storage
  under the new model. **By the end of Winter**, complete the main
  comparison with repeated controlled-NOT gates.

**Spring tests and outcomes**

- Use larger grids to test whether memory per processor grows as fast as
  grid width or more slowly. Test the prediction that less memory will
  suffice when errors are rare. If failures cluster after gates, try
  temporarily increasing the memory available just after each gate.
- **If time permits**, test one step toward more general calculations.
  Some require specially prepared quantum states. Measure how often
  transferring one into a protected qubit introduces errors. This is a
  preliminary test of *state injection*. Distillation is a possible
  later project.
- **By Spring’s end**, draft a manuscript with the team. Report the
  reliability achieved and how much extra memory, if any, designers
  should allow for gates at each grid size tested.

## 3. Preparation for Research

*One paragraph, about 110 words*

- **Checking the simulator.** Last summer I reproduced Lake’s published
  threshold for storage. Repeating that test under the original assumptions
  helps catch errors when the program changes.
- **A design choice I helped make.** I compared saving a copy of earlier
  readings at every gate with reusing memory. We pursued the second
  approach to make long calculations practical.
- **Skills tied to the project.** Use Julia and techniques from systems
  programming to run many trials at once. Estimate uncertainty before
  interpreting small differences. Explain how my quantum mechanics courses
  prepared me to understand the checks and how Professor Jiang’s Winter
  course will help me trace errors through gates.

## 4. Motivation for Research Experience and Benefit of the Grant

*One paragraph, about 170 words*

- **A test that ruled out an explanation.** I wondered whether I was ending
  simulations before the decoder finished its corrections. Giving it four
  times as long for that final step let it finish almost every time, yet
  failures barely changed.
- **Why I kept investigating.** I enjoyed ruling out explanations one by
  one. Extra time could do little if the decoder had already discarded a
  crucial reading. Even after more memory reduced failures, I wanted to
  understand which readings mattered and why.
- **My academic goals.** Connect this curiosity to my goal of a PhD in
  quantum information. I want to turn a mathematical explanation into
  a prediction I can test. Writing a paper with Professor Jiang will help
  me judge which claims the evidence supports.
- **What the stipend makes possible.** Changing assumptions in November
  meant rerunning comparisons. Each result informed the next test. Regular
  time alongside coursework lets me investigate an unexpected result,
  discuss it with my mentor, and test an explanation before we meet again.

---

### Notes for paraphrasing

- Follow the four numbered headings in the [Quad template](Template.docx).
  Use 12-point type, single spacing, and one-inch margins. Omit the outline
  bullets and planning notes. The targets above total about 870 words.
- Recount after paraphrasing. The 1,000-word limit covers body text only.
  Exclude the header, section headings, notes, references, figure caption,
  and count itself. End with `Word Count: [N]`.
- Confirm the personal reflection, coursework, and stipend impact. Include
  a collaborator’s name or hours of paid work displaced only if confirmed.
  If away from campus, explain how you will sustain the work. Leave time
  for Professor Jiang’s feedback before December 18.

### Evidence for the draft

[Autumn gate simulations](../docs/implementation.md#5217-hub-depth-at-l--39-current-convention)
used the simplified model, a grid width of 39, and a 1.76% error rate per
physical gate in this test. The figure reports the protected qubit’s
failure probability after the full sequence of 39 gates.

| Memory for past checks | Failed trials | Failure rate |
| --- | ---: | ---: |
| Original | 8,091 of 100,000 | 8.1% |
| Twice as much | 383 of 20,000 | 1.9% |
| Three times as much | 424 of 20,000 | 2.1% |

The two larger settings gave similar results within sampling uncertainty.
The [storage comparison](../docs/implementation.md#5218-memory-depth-current-convention)
leaves open whether the gates contribute to the smaller remaining decline.
The [final correction test](../docs/implementation.md#5215-hub-cleanup-time-current-convention)
supports the personal example. The [prototype record](../prototypes/circuit_noise/README.md)
distinguishes completed checks from remaining validation. The
[December plan](../plans/meeting_12_11_plan.md) describes the comparisons
across grid sizes, error rates, and memory settings.

[^1]: E. Lake, [Local active error correction from simulated confinement](https://arxiv.org/abs/2510.08056) (2025).
[^2]: N. Selub, A. Bhardwaj, and E. Lake, [Local decoders for fault-tolerant quantum computation and translation-invariant stabilizer codes](https://arxiv.org/abs/2609.11457) (2026), pp. 4, 6, 17.
