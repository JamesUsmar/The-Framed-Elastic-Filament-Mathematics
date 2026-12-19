# Drafts for your sign-off: key points, précis and Declarations

Drafted 18–19 December 2026 for *Topological Metastability and Variational Existence for an Abelian–Higgs Framed Filament*. Nothing here is in the paper. Every claim is taken from the paper's own statements, with the statement it rests on in brackets; the brackets are for checking and would not be printed. Numbers would be placed by the build, not typed.

## 1. Key points (page 2, after the title page)

1. The paper studies one mathematical model: a closed elastic loop in ordinary three-dimensional space that cannot pass through itself and carries a single field of arrows standing at right angles to it, all scored by one energy, F_C. It is a mathematics paper. Words from physics, such as Higgs, gauge or charge, name targets only, and nothing in it is derived, recovered or predicted. [Section 1; project scope]
2. In every knot type the energy has a lowest-energy shape, so there are infinitely many distinct minimisers, one for each knot type. [Theorem 3.1, Section 3]
3. A flat round loop whose arrows wind a whole number of times about it is a balanced shape, with an exact formula for its radius and the arrows' size. Whether it is stable splits into two separate tests, one for the size of the arrows and one for bending. [Theorem 4.1]
4. At the paper's settings the round loops whose arrows wind once or not at all pass both tests, and those that wind two or three times fail the bending test. The loop that winds twice is stable only for a middle range of the stiffness λ. With the term that stops self-crossing switched on, the tests still guarantee stability but may miss some stable loops. [Theorem 4.1, Remark 4.2, Figure 10]
5. At the same settings, a computer-assisted proof, in arithmetic that tracks its own rounding, shows that the three loops with linking number −1, 0 and +1 are strict local minimisers, once sliding, tilting and turning the arrows are set aside. It does not say how far away a shape of lower energy might be. [Proposition 4.5]
6. Changing the linking number needs the arrows to vanish somewhere. Every path from a loop with linking number ±1 to the one with 0 must climb at least 0.918 above its start, or 1.406 once a numerical minimisation over the loop's length is added; one computed path through round loops climbs 2.448. So the least barrier lies between 1.406 and 2.448, at one choice of the settings. [Theorem 4.4, Table 2]
7. In the limit where the arrows' size is held fixed, explicit stability radii are given for the loops with linking number −1, 0 and +1, but they rest on a bound that the paper assumes and does not prove. [Proposition 4.3]
8. Twisting a bundle of N strands as a rigid whole gives N-ths of a full turn for every N, so it does not single out three strands; demanding that every strand touch every other allows at most three, but that demand is imposed, not produced by the energy. [Proposition 5.1, Remark 5.2]
9. Four gaps separate the model from physics: a law of motion, quantum probability, a geometry that respects special relativity, and the selection of three strands with a unit of charge. The paper says how far each can be taken, and all four remain. The record behind that section has not been refereed. [Section 6]
10. Every number the paper prints is computed from a declared parameter record by the code that builds it. The computations check the mathematics at those settings; they are not empirical evidence and not a proof for every setting. [Section 7]

## 2. Précis for general readers

**The question.** Imagine a closed loop of string, knotted or not, with a small arrow at every point pointing sideways out of the string. The arrows can turn round the string and grow or shrink. One rule, called the energy, gives every shape of loop and arrows a score. This paper asks three things of that rule: does a shape of lowest energy always exist; which perfectly round loops are stable; and how much energy does it cost to change the number of times the arrows wind round the loop? It is a companion to a wider research programme, *Principles of Archematrix Mechanics*, but it stands on its own and proves results only about this one rule.

**What it shows.** For every kind of knot there is a lowest-energy shape. Round loops whose arrows wind once or not at all are stable at the settings studied, and a computer-assisted proof shows that they are the lowest points near themselves. Changing the winding forces the arrows to shrink to nothing somewhere, and the paper proves that this costs a definite amount of energy, with the cost pinned between two numbers. That barrier is what lets the winding stay the same for a long time without being fixed for ever.

**The limits.** Most stability results hold at one choice of the settings, and one estimate rests on a bound that is assumed, not proved. Borrowed physics words name targets, not achievements: the model has no law of motion of its own, cannot produce quantum probabilities without adding them by hand, has no version that respects Einstein's relativity while keeping its anti-crossing term, does not favour three strands in the one way of combining loops examined, and does not fix any unit of electric charge. The computer checks test the mathematics; they are not measurements of the world.

## 3. Declarations (a new page before the References)

Items marked **[yours]** are decisions the paper's rules leave to you; where useful a proposal sits beside the gap.

**Competing interests.** **[yours]** Proposal: “The author declares no competing interests.”

**Funding.** **[yours]** Proposal: “This work received no specific funding.”

**Data and code availability.** The paper analyses no empirical data. The code that computes every number and draws every figure, the declared parameter record, the computed results and their checksums, and the scripts and Blender files of the figures are kept in the repository *The Framed Elastic Filament Mathematics*. **[yours]** That repository is private today. Say whether the statement should give its address (and whether to make it public or deposit a release, for example on Zenodo, before the paper goes out), or say “available from the author on request”.

**Ethics statement.** This paper reports no research involving human participants, human data or animals. Ethics approval is therefore not applicable.

**Generative Artificial Intelligence statement.** **[yours to sign off]** Draft, from your answers of 19 December 2026: “Generative artificial intelligence tools were used in preparing this paper: Anthropic Claude (Claude Opus 5.5) for reviewing the text, for the code that computes and checks the reported numbers, for the figures and their scripts, for the computer-assisted proof of Proposition 4.5 and its code, for the supporting notes of Section 6, for drafting the paragraphs in plain words and the figure captions, and for LaTeX preparation; OpenAI ChatGPT for drafting and review; and Grammarly (Superhuman) for language editing. The author remains responsible for the scientific content, mathematical claims, interpretation and final text.” The model named is the one the recent sessions ran on and the one the PAM statement names; if you prefer no model name, it reads “Anthropic Claude”. What ChatGPT was used for is my guess (“drafting and review”); correct it if it did more or less.

**Licence.** **[yours]** Proposal: Creative Commons Attribution 4.0 International (CC BY 4.0), as for the PAM manuscript.
