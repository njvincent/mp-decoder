# Research meeting — cleaned transcript

**Speakers (inferred from context):** Prof. Liang Jiang (LJ) and Jinghang Ji (JJ).

**Editorial note:** This is a cleaned reconstruction of the supplied automatic transcript, not a new transcription verified against the audio. The supplied text begins mid-conversation. Filler words, repeated acknowledgments and obvious recognition errors have been removed; technical terms have been restored where reasonably clear. Square brackets indicate unclear words, uncertain details, or editorial context. No timestamps were supplied. Speaker attribution is inferred, and exact quotations should be checked against the recording.

## 1. Non-monotonic finite-size behavior and the noise model

**LJ:** It's a bit strange that it goes up and down. The other possibility is to keep the error model simple, perhaps just remove the single-qubit errors and have two-qubit errors. I don't think a single-qubit error will change things too much. [Wording uncertain.]

**JJ:** Yeah.

**LJ:** Or you might just have to have the two-qubit errors. I think that's probably a way to check whether this additional [overhead] is related to the measurement error. That seems to be the case, right? Earlier, measurement error was only 10% of the [two-qubit error rate; ratio uncertain in this passage], and then you didn't run into this situation.

**JJ:** Yeah.

**LJ:** Measurement error indicates that there may be more entropy in those classical measurement outcomes, and we probably need some additional buffer to clean that up. Whether or not there exists a local classical algorithm to clean that up, we actually don't know. It could be that there's some extra overhead, especially with the measurement error, that would modify the scaling.

On the other hand, in the earlier paper, [Lake's paper], they assume that the measurement error is [comparable to] the single-qubit error, which, in fact, may seem a bit strange. Have they looked into a similar situation to the one you're looking at here?

**JJ:** In their recent paper?

**LJ:** Either the recent or the previous one. I wonder whether it's consistent with what they have seen.

**JJ:** In their first paper, they did not do the gates, and in their recent paper about the gates, I think they didn't do much numerically. Most of the numerics are basically the same as in the memory paper. They just [unclear] memory.

**LJ:** What if you check the memory, where you do not see such behavior?

**JJ:** I think we did not check the memory under a model that includes two-qubit errors.

**LJ:** That might be helpful: check the same conditions for memory and see whether such behavior persists. That might give us a clue as to whether it's due to the gate or the code itself.

**JJ:** I see.

**LJ:** Also, maybe just choose prime numbers so that we don't get into [unclear]. It seems nontrivial, especially because even the first three points still go up and down.

**JJ:** Yeah.

**LJ:** But the overall trend is downward. It's possible that it just takes extra overhead compared to how it was scaling before. Remind me, what was the argument that the depth needed would be log L?

**JJ:** I think they're arguing that it's a numerical choice. In their code, they even had the option of linear scaling, but they didn't use that.

**LJ:** Okay, so it's more like a numerical indication that log L is sufficient, and they just go with that. But there was some argument about it — some RG or some kind of phase transition [argument involving log L]. I forget; maybe it was in the first paper. They tried to say there was some effective attraction between [defects]. But they really [unclear] the model, and now we have the gates.

Remind me, in your model, when do you have two-qubit gates? The transversal gates would be two-qubit gates. But for the other syndrome measurements, do you treat those as single-qubit errors, or do you also consider the errors associated with the CNOTs used in syndrome extraction?

**JJ:** I think we only have two-qubit errors for the CNOTs during the CNOT round. That's just the transversal gates between the two blocks.

**LJ:** And then for all the other gates, you treat the errors as single-qubit errors.

**JJ:** Yes.

**LJ:** It's a bit subtle. Syndrome extraction also uses CNOTs. Depending on your physical platform, maybe you can argue that, if there are two types of CNOTs and they need inter-block coupling, those are more vulnerable to error. If you do the experiment with cold atoms, though, the different CNOTs probably have similar fidelity, because you can move things around.

Syndrome extraction may require [three or four] CNOT gates, so that may indicate that you get more errors in that case.

**JJ:** Yes.

**LJ:** The current model should be relatively easy for memory, but given that the measurement error is ten times the single-qubit error, it's memory with pretty noisy measurements, right?

**JJ:** Yeah.

**LJ:** The first thing would be to check whether memory with pretty noisy measurements has such behavior.

**JJ:** Okay.

**LJ:** Then add the two-qubit gate and see whether that causes the behavior. There are many things that could cause such an effect. You may want to separate them and see which is required for it. Or you could even do it without the measurement error, but just have the two-qubit gate, and see whether you get that behavior. I think it would be good to narrow it down a little bit and use the numerics to guide us in identifying the potential mechanism.

**JJ:** For the memory with noisy measurements, should we make the measurement error equal to ten times the single-qubit error?

**LJ:** I would try both. First, I would try the measurement error equal to the single-qubit error, which is essentially [Lake's] model. I would first want to make sure we can reproduce the previous result. If we then add something and the behavior is a bit different, we can think more carefully, look at the code, and so on. I want to have at least something that connects to the previous work before we extend into a more exploratory region.

**JJ:** Okay.

**LJ:** How long does it take for these simulations?

**JJ:** It depends on the size. If the size is smaller than 19, I think everything takes one or two days, but it might take another one or two days if I include 27 or 39.

**LJ:** Is that one or two days, or one or two hours?

**JJ:** One or two days for the full scan.

**LJ:** And you're using the RCC? How many nodes are you requesting at the same time?

**JJ:** Yeah. I'm using about eight CPUs for each task, and I split it into around five to ten tasks, typically, depending on the range of data I want to collect.

**LJ:** I see. So eight CPUs per task, and you run five to ten in parallel, or something like that?

**JJ:** Yes.

**LJ:** If you need to, you can probably do more. I think we have enough CPU hours to use for the simulations so that they can run faster. Let's do that to get more evidence to help us identify the cause of this non-monotonic behavior. In the long run, I think it's actually important to figure this out.

It's also relevant if you want to make a claim about what [the overhead] is, and how deep the buffer needs to be. That's also an important factor.

**JJ:** Yes.

## 2. Buffer-depth scaling and time-dependent error rates

**JJ:** I think that's pretty much it. These are the plots immediately after we changed the noise convention. The drift is very obvious from smaller sizes to larger sizes. There's no very clear crossing.

On the right, if we change the ideal [unclear parameter], the drift persists. If we increase the buffer depth, the crossings get closer to one another.

**LJ:** I wonder whether it's a good time to revisit Lake's earlier paper and see why they give the argument that it's log L.

**JJ:** Okay.

**LJ:** They have numerics, but I think there was also some argument about an effective interaction between defects that tries to bring them together. It might be good to understand that argument and see whether it is really a strong argument that it will be log L. Even if it is, do we need to modify the argument given that there's an abrupt change because of the transversal gate?

Essentially, here we get that big hit because the transversal gate is more noisy at that layer. Just to remind me, when you say measurement error, you mean that each individual stabilizer measurement has an error, right?

**JJ:** Yeah.

**LJ:** So essentially, at that point, suddenly the data gets more errors. I wonder whether the algorithm can do something about that. Previously, it was kind of translation invariant in time: for the time slices, you correct [unclear]. But now there's a time slice where you actually do the CNOT gate, and that time slice is pretty bad. It's like having a tsunami coming in there.

I assume the decoder still decodes in a translation-invariant way, right?

**JJ:** Yes.

**LJ:** In principle, we know that there will be more errors at that particular location. We may want to put more weight on errors associated with that time slice, because they're more likely to have an error, rather than simply treating everything translation-invariantly and equally.

**JJ:** I see.

**LJ:** That might help. If there is prior information about it, then you may want to pay more attention to those time slices. I think it might affect the performance. The translation-invariant decoder might work well if the errors are uniform in time, but that's not the case, at least in the model we have now.

Another thing to check is whether you can put the single-qubit error at [a rate comparable to the] two-qubit error. That would probably make it more homogeneous in time, and it might make things easier. Maybe we don't need to design anything particularly fancy if there's more or less the same amount of error at different times. Here, you're encountering time slices that have ten times [the error rate].

**JJ:** Do you mean to have the errors on the regular rounds, but on the other gates as well?

**LJ:** I would say that, to be realistic, I might put the single-qubit error here equal to the two-qubit error.

The reason is that the single-qubit error is actually an effective error. We have a bunch of CNOTs coupling a qubit and the stabilizers, right?

**JJ:** Yes.

**LJ:** Think about it: it couples to four of its neighboring stabilizers. There are effectively four CNOTs, maybe half of the CNOT errors contribute to that, or three-quarters of the CNOT errors contribute to that. So it's actually something like three times a CNOT gate error. The other CNOT is only one single CNOT. In this situation, I would say the two-qubit error could actually be smaller than the effective single-qubit error, because the latter seems to be an effective error arising from what they're doing with the measurements.

**JJ:** Yeah.

## 3. Moving from hybrid noise to circuit-level noise

**LJ:** Now that you're doing the hybrid model, which I think is temporarily fine, you may want to see how feasible it is to do a circuit-level noise model, because maybe it's not too bad. You're doing trajectories, right?

**JJ:** Sort of. What trajectories?

**LJ:** In this error model, because you know what gates are being applied, right?

**JJ:** Yes.

**LJ:** Since we're having some gate-level noise — for the transversal CNOT gate — why not also use gate-level noise for the CNOT gates between the data and the ancilla?

**JJ:** Yeah, probably.

**LJ:** That would be a more physical model. It would also tell you what the effective single-qubit error is in the current language, but it would put everything on the same footing.

**JJ:** That makes sense.

**LJ:** If it's not too much of a rewrite of the code, I would suggest doing it that way. Then we can actually ignore the literal single-qubit error and only consider two-qubit errors, with some probability associated with the two-qubit gate. That's the more common error model that people use. Usually, the threshold estimates are based on that, combined with measurement error, which I assume would be the same [exact comparison unclear].

I think maybe try that, because it alleviates the issue of inhomogeneity: it's more homogeneous in time. Occasionally there may just be an increase in the error by 30% at the time slice where you do the CNOT — 30 or 25%. If possible, it might be helpful to change to that model. It's closer to reality, because the single-qubit error is being underestimated in the current language.

**JJ:** Okay.

**LJ:** There are several things we could do to upgrade the model [unclear reference to another improvement]. On the other hand, it does make it a little tricky when we compare with Lake's paper, right? Because they assume a different model. I would say we just want to make sure it qualitatively agrees with what they have. If there's a somewhat different threshold and so on, we can move on with our model.

The reason is that I think we do need to have two-qubit errors once we do these logical gates. I don't know, if there is a paper with numerics, how they would do it — whether they have only single-qubit errors [unclear]. It's probably better to do things consistently at the gate level.

**JJ:** Yes.

**LJ:** I think it's worthwhile to upgrade this because it will set the foundation so that everything we do will be consistent. We can make a very simple explanation, saying we just have two-qubit gate errors and measurement errors.

Otherwise, the choice of the single-qubit versus two-qubit error rate might affect the performance. That's a parameter we don't want to be ambiguous about, because it makes it hard to make a clear claim about what we have found. The way to avoid it is to go one step down and say we only have two-qubit gate errors and measurement errors.

## 4. Scheduling stabilizer-extraction gates and avoiding error propagation

**LJ:** One subtlety with the surface code is that there are actually matters concerning how you schedule all the CNOT gates for the stabilizers.

You may want to check some of the early literature. If you do the CNOTs in the wrong order, the CNOT error could propagate from the ancilla to a qubit, then to the next ancilla, then to the next qubit. Because it's not like using a GHZ state to extract the product of Paulis, right? It's just a single physical qubit being used to extract the product.

**JJ:** Yes.

**LJ:** There is a way to do the scheduling properly so that the errors don't propagate [in the damaging way].

**JJ:** I think we're only using one [block] as the target and consecutively doing CNOTs with different control [blocks].

**LJ:** The subtlety is the following. The CNOT can propagate errors. Sometimes you want to measure the product of Z [operator inferred], right? You basically prepare a plus state and do these controlled-phase gates. The gates could propagate errors from the control to the target, so the data could inherit some errors from your ancilla.

**JJ:** Oh, yeah.

**LJ:** A single ancilla error could affect multiple data qubits. Generally, we say that's not recommended because it's not fault-tolerant if a single error becomes multiple data-qubit errors.

However, for the surface code, this is actually fine. People figured out the scheduling. I forget the details — maybe it's left, top, right [exact order unclear], going across a certain direction — so that all the qubits can follow the same scheduling and the errors will not propagate [in the problematic direction].

**JJ:** Okay.

**LJ:** I think this is actually relevant because now we're doing circuit-level [simulation]. One needs to be careful that such errors do not propagate due to the choice of scheduling. The nice thing about the surface code is that there is a way to schedule it properly so that you don't need a GHZ state to extract a stabilizer.

**JJ:** I see.

**LJ:** My suggestion would be to first check that. I think it could be a good thing to learn because it's relevant. Let me quickly share my screen.

[Screen sharing.]

**LJ:** This is a paper, a 2012 PRA [journal uncertain], which is a kind of Google proposal. [Title not clear in the transcript.] Maybe check this page, Appendix B, where they discuss Z and X stabilizers.

They have the stabilizer circuits to extract them for A and B [labels uncertain], and you need to do the scheduling in such a way that the X [stabilizer] does this and measures B, and the Z [stabilizer] measures A [specific sequence unclear]. Because this is like a unit cell, the other unit cells follow by translation, and you can figure out what's going on.

That's actually important. The sequence of CNOT operations is crucial for properly producing the stabilizer measurements. If instead it is done the wrong way, then there could be higher-order errors induced.

Since you're going to do circuit-level simulations, which I think is actually a good thing to incorporate into our simulation package, it would be good to make sure [the scheduling is correct]. As I said, we don't need to reinvent the wheel. People have already figured out how to do it.

**JJ:** Okay.

## 5. Recommended numerical tests and computing allocation

**LJ:** My suggestion would be the following: do the circuit-level simulation and see whether we recover the memory threshold behavior, at least qualitatively. Then, when we extend the model to gates, see whether we still need overhead beyond log L, or whether we still have this non-monotonic behavior when the size of the code changes. Use prime numbers for that.

**JJ:** Yeah.

**LJ:** If you need more CPU hours, I think we still have plenty unless somebody uses them significantly. Usually, if it's no more than about 10% of the allocation [allocation unit unclear], I would say just feel free to use it. If it's more than that, maybe give me a heads-up so I can make sure other people have the resources they need for computation.

**JJ:** I think the usage limit is fine. It's just that sometimes, if I request too many CPUs simultaneously, the queuing time would be long. That's why I only request about eight at a time.

**LJ:** I see. Maybe cut it into smaller tasks. All right, let's give it a try. I think this is maybe another way to understand what's going on with this non-monotonic behavior.

Also, maybe check with Rossoneri to see if he has any concerns with these changes. Just make sure that everyone's on board.

**JJ:** Okay.

## 6. Graduate-school applications: AMO, quantum information, and EECS

**JJ:** I also have some general questions about applications. I'm not sure if you have some suggestions on the general plan before the application — which aspect I should work on more or improve to become a stronger applicant.

**LJ:** Maybe the first question is: you're applying for a PhD, right? Is that next year?

**JJ:** Yeah, next year.

**LJ:** What major are you planning to apply for? What direction?

**JJ:** I'm considering quantum information, but I'm also not quite sure. I'm also thinking about AMO and EECS.

**LJ:** EECS, quantum information, and what's the other one?

**JJ:** AMO.

**LJ:** Are you currently doing AMO-related experiments, working with some group?

**JJ:** Yeah, I'm working with Professor Chin's group in the Physics Department on AMO. I noticed that you've also worked on some experimental AMO stuff, so I'm curious if you have some suggestions or thoughts about these two fields, AMO and quantum information.

**LJ:** I would say it's actually good. It gives you a profile that is not just purely quantum information theory. You also have some experience with physical systems, in some depth, through your research experience.

Also now, given that the neutral-atom platform is taking off, having that AMO experience will be very helpful if you're interested in considering research related to those platforms.

Even people doing AMO experiments, particularly on the quantum-computing side, might notice that nowadays much of what people do is not just aligning lasers and so on. It's also designing quantum protocols, trying to demonstrate that we can do all these controls, and so on. One question is what kind of project you want to work on. It's closely related or connected to theory, to identify good directions to work in.

So if you're interested in working on both, I would encourage you to keep working on both of these directions. It will definitely make your profile stronger.

On the other hand, for admissions, research groups will sometimes be oriented more towards theory and sometimes more towards experiment. I don't know what the trend is now, but at least in my days, [I would say], "Okay, I'm not sure; I'm open," and that's a possibility as well.

What that means is that, if they want to admit you to a theory group, they'll probably compare you with the strongest theory students. If an experimental group wants to recruit you, they might compare you with the strongest experimental students. I think you can do well on both sides.

You want to make sure, first, whether you're more interested in theory or experiment. I know it's probably difficult to answer that question at this stage. As it becomes clearer, it will be good if there is some leaning. But it's also fine if you're not sure whether you want to continue one way or the other.

**JJ:** Yeah.

**LJ:** In the long run, it's beneficial to have a background in both theory and experiment. But in the near term, it may also raise the question of which direction you want to go in and which group you want to join.

There are groups which accommodate both directions, like [a group or school name unclear], which have both theory and experiment. There are groups with extensive efforts in the same group. But I'm not aware of many people who take a leading role in both theory and experiments in those groups, given that there are a lot of people working on each. There are people who switch from doing experiments to doing extensive theory. It does happen.

**JJ:** Okay.

## 7. Research contributions and prospects for the decoder project

**LJ:** I think what's important, which will make your application stronger, is some level of research output based on what you did, and that you play a hopefully leading or important role in those projects.

I think that is actually the case with the [cellular automaton] project that you're working on. I think you play a very, very important role — doing all the simulations and thinking about the designs and so on. It's great that you're working closely with Rossoneri. But I think you're probably the one who does all the simulations, right?

**JJ:** Yeah.

**LJ:** That's great. I think we have a very good chance of getting something out of understanding these thresholds and the claims we can make about the decoders. We would have a good fault-tolerant scheme. I think it will be a very nice result if we're able to do it [remainder unclear]; it will be efficient.

**JJ:** Okay.

**LJ:** On the other hand, I think there are also competing groups working on similar things. We don't want to be in a position where we get scooped by another group.

I would say probably by the end of the summer we might already have most of the results we want, maybe even earlier. I think we do have a storyline, and now we just need some data to support our argument.

There's also a chance that we'll discover something new, which is not in Lake's paper. That's possible. It's not like we're just trying to reproduce something people have already predicted. There are some open questions. Even with respect to the model we need to use, we need to develop our own model because the previous models become limited.

For example, with these transversal gates, I think it would probably be too limited to assume single-qubit errors in that case. [Following sentence unclear: possibly about limitations of the previous model.]

**JJ:** Yes.

**LJ:** I think we should keep doing what you're currently working on. I think a good result will come out of it. First, this is a promising direction; I want to put the effort into it. And there is some reasoning as to why this would work. Hopefully the numerical results or the other analysis will agree with what we predict.

**JJ:** Okay, thank you.

## 8. Quad Undergraduate Research Scholars application

**JJ:** Also, another minor thing. The Quad application for autumn didn't go through, and I probably need to apply for the winter round. I'll need to resubmit the proposal and the reference. I think it will be essentially the same as the previous one. Can I send you an email invitation with the link when the time comes so that you can fill it in?

**LJ:** Yeah, I'll be happy to support that. Just to understand, is the Quad application quarterly based or annually based?

**JJ:** It's annually based, but it has two application rounds: one in autumn and the other in winter.

**LJ:** I see. Let me also check the research [proposal] that you submitted. Do they have a word limit?

**JJ:** Sorry? Oh, yeah, it should be less than 1,000 words.

**LJ:** Do they allow figures?

**JJ:** No. It provides a template of the questions I should be answering. But the proposal should mostly be written by me, and I can give it to you to look at after I finish it.

**LJ:** I think I have your draft, which is dated September 18th this year. It's a two-page document. Is that the proposal you're referring to?

**JJ:** Yeah.

**LJ:** I see. So it's very brief. It's not a full, extended proposal; it's to say what you want to work on, with some overview and [context], right?

**JJ:** Yeah.

**LJ:** The reason I was asking if there are figures is that it would probably be helpful if you could show, "Oh yeah, I've already obtained these results," at least to show the progress you've made from your previous research.

On the other hand, I agree, it's a... [Connection interruption.]

**JJ:** Sorry, I think the connection is not very good.

**LJ:** I'm saying that, if it has a format requirement, and they don't allow more than two pages and no figures, then I think this is probably the best we can do. Don't overwhelm the reader with too many technical details.

**JJ:** I was trying to reduce the technical details, but I think I didn't have a very good sense of how much I should actually include and what to include.

**LJ:** Do you have a template from previous student applications?

**JJ:** Yes. I can send it to you by email or I can also screen-share, whichever is more convenient.

**LJ:** No, it's okay. I don't need to look at their proposals. I just want to know that you know what they're expecting, and also [that you have examples of] previous successful proposals.

**JJ:** Yeah.

**LJ:** I would say it's common, from what I know, that people usually try in the winter rather than the earlier round. Earlier, I think you were asking in September, right? I also thought people did it later. Sure, I'll be happy to provide the recommendation and support on that.

**JJ:** Okay, great. Thank you. I think that's pretty much what I wanted to discuss on my side.

**LJ:** Okay. Remind me when it's due.

**JJ:** It's quite close. It's December 18th. It's essentially the same as the previous one.

**LJ:** Which month?

**JJ:** December. December 18th.

**LJ:** Okay, send me an email, and [unclear].

**JJ:** Okay. Thank you.

**LJ:** Great. Let's keep in touch.

**JJ:** Yeah.

*End of supplied transcript.*
