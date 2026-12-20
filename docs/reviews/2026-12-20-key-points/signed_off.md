# Sign-off of the key points, the précis and the Declarations, 20 December 2026

## What James was asked and what he chose

On 20 December 2026 at 13:34 (London time) a card in the project thread "Prepare captions, key points and Declarations" asked him: "Sign off the key points, précis and Declarations as drafted?" It offered four options, with the first recommended:

- "Yes, all three as written": the key points and précis go on page 2 and the Declarations on a new page before the References, with the AI statement as shown; about two pages are added.
- "Only the Declarations for now": the Declarations page goes in; the key points and précis wait for his comments.
- "Not yet": nothing goes into the paper.
- "Other (type your changes)": he says what to change and sees the new wording before anything goes in.

At 13:35 he chose **"Yes, all three as written"**. That answer signs off the key points, the précis and every paragraph of the Declarations, the generative-AI statement included.

The text he read was the pack `/mnt/project-files/2026-12-20-sign-off/key-points-precis-declarations.md`, which is byte for byte `docs/drafts/2026-12-18/key-points-precis-declarations-draft.md` at commit f97d28c. Its three parts are copied below without change, under "The text shown with that option". `tests/test_front_matter.py` holds the paper to them.

## How the paper prints that text

The words are printed as shown, with these differences of form only, each announced in the pack or forced by the build:

- The brackets after each key point name the statement it rests on. The pack said they were for checking and would not be printed, and they are not.
- The numbers are placed by the build from `results/static_barrier.json` and not typed: 3.95 and 7.11 are the window of the twice-wound circle, 529/134 rounded up and 4(11+7√3)/13 rounded down at two decimals (`sb_lk2_low_2`, `sb_lk2_high_2`); 0.0567 is the repulsion threshold at four decimals (`sb_threshold_4`); 1.6419 and 2.447613 are the bounds of Theorem 4.4 (`sb_lower`, `sb_upper`).
- "Proposition 4.5" and "Section 7" in the AI statement are cross-references to the proposition and the section, so that they follow any renumbering.
- λ, N and the linking numbers −1, 0 and +1 are set as mathematics; the key points are a bulleted list, as on PAM's page.
- In the Declarations the quotation marks, the notes outside them ("Your answers of 20 December 2026", "[yours to sign off]", "Draft, from your answers of 19 December 2026:") and the note that the data statement holds only once the repository is public are not printed. The model name and the licence's name are kept as two macros in the preamble, because their version numbers are names and not values of the paper.
- The page of key points and précis is set at a line spacing of 1.0, as PAM sets its précis, so that it fits on page 2.

## The text shown with that option

### Key points

1. The paper studies one mathematical model: a closed elastic loop in ordinary three-dimensional space that cannot pass through itself and carries a single field of arrows standing at right angles to it, all scored by one energy. It is a mathematics paper. Words from physics, such as Higgs, gauge or charge, name targets only, and nothing in it is derived, recovered or predicted. [Section 1; Definition 2.2; project scope]
2. In every knot type the energy has a lowest-energy shape, so there are infinitely many distinct minimisers, one for each knot type. [Theorem 3.1, Section 3]
3. A flat round loop whose arrows wind a whole number of times about it is a balanced shape, with a formula for its radius and the arrows' size. Whether the energy rises under every small change splits into two separate tests, one for the size of the arrows and one for bending. [Theorem 4.1]
4. With the term that stops the loop crossing itself switched off, the tests are exact. At the paper's settings the round loops whose arrows wind once or not at all pass both, and those that wind two or three times fail the bending test. The loop that winds twice passes both only for a middle range of the stiffness λ, roughly from 3.95 to 7.11. Switching the anti-crossing term on raises the upper end of that range, and once its weight reaches about 0.0567 the upper end disappears. The tests say how the energy changes near the loop, not how the loop moves. [Theorem 4.1, Remark 4.2, Figure 10]
5. At the same settings, a computer-assisted proof, in arithmetic that tracks its own rounding, shows that the three loops with linking number −1, 0 and +1 are strict local minimisers, once sliding, tilting and turning the arrows are set aside. It does not say how far away a shape of lower energy might be. [Proposition 4.5]
6. Changing the linking number needs the arrows to vanish somewhere. At the paper's settings, with the anti-crossing term switched on, every path from a loop with linking number +1 or −1 to the one with 0, even one that bends the loop in three dimensions, must rise more than 1.6419 above its start, and one explicit path through round loops rises less than 2.447613. A cheaper path might exist. This is all that “metastability” means here: two lowest points kept apart by a positive energy barrier, with no claim about how long a loop lasts. [Theorem 4.4; Section 1, scope boundary]
7. In the limit where the arrows' size is held fixed, the paper estimates how far the loops with linking number −1, 0 and +1 can be pushed and stay the lowest point near them, but the estimate rests on a bound and an extension that the paper assumes and does not prove. [Proposition 4.3]
8. Twisting a bundle of N strands as a rigid whole gives N-ths of a full turn for every N, so it does not single out three strands; demanding that every strand touch every other allows at most three, but that demand is imposed, not produced by the energy. [Proposition 6.1, Remark 6.2, research annex]
9. Four gaps separate the model from physics: a law of motion, quantum probability, a geometry that respects special relativity, and the selection of three strands with a unit of charge. The paper says how far each can be taken, and all four remain. The record behind that annex has not been refereed. [Section 7, research annex]
10. Every number the paper prints is declared in a parameter record or computed from one by the code that builds the paper. The computations check the mathematics at those settings; they are not empirical evidence and not a proof for every setting. [Section 5]

### Précis for general readers

**The question.** Imagine a closed loop of string, knotted or not, with a small arrow at every point pointing sideways out of the string. The arrows can turn round the string and grow or shrink. One rule, called the energy, gives every shape of loop and arrows a score. This paper asks three things of that rule: does a shape of lowest energy always exist; which perfectly round loops are stable; and how much energy does it cost to change the number of times the arrows wind round the loop? It is a companion to a wider research programme, *Principles of Archematrix Mechanics*, but it stands on its own and proves results only about this one rule.

**What it shows.** For every kind of knot there is a lowest-energy shape. Round loops whose arrows wind once or not at all are stable at the settings studied, and a computer-assisted proof shows that they are the lowest points near themselves. Changing the winding forces the arrows to shrink to nothing somewhere, and the paper proves that this costs energy, pinned between two numbers. That barrier keeps the two kinds of loop apart by a definite energy gap; the paper says nothing about how long a loop would keep its winding.

**The limits.** Most stability results hold at one choice of the settings, and one estimate rests on a bound that is assumed, not proved. Borrowed physics words name targets, not achievements: the model has no law of motion of its own, cannot produce quantum probabilities without adding them by hand, has no version that respects Einstein's relativity while keeping its anti-crossing term, does not favour three strands in the one way of combining loops examined, and does not fix any unit of electric charge. The computer checks test the mathematics; they are not measurements of the world.

### Declarations

**Competing interests.** “The author declares no competing interests.”

**Funding.** “This work received no funding.”

**Data and code availability.** “This paper analyses no empirical data. The code that computes every number and draws every figure, the declared parameters, the computed results and the scripts of the figures are available at https://github.com/JamesUsmar/The-Framed-Elastic-Filament-Mathematics. The works the paper cites are available from the sources given in the References.” This holds only once the repository is public; today it is private.

**Ethics statement.** “This paper reports no research involving human participants, human data or animals. Ethics approval is therefore not applicable.”

**Generative Artificial Intelligence statement.** **[yours to sign off]** Draft, from your answers of 19 December 2026: “Generative artificial intelligence tools were used in preparing this paper: Anthropic Claude (Claude Opus 5.5) for reviewing the text, for the code that computes and checks the reported numbers, for the figures and their scripts, for the computer-assisted proof of Proposition 4.5 and its code, for the supporting notes of Section 7, for drafting the paragraphs in plain words and the figure captions, and for LaTeX preparation; OpenAI ChatGPT for drafting and review; and Grammarly (Superhuman) for language editing. The author remains responsible for the scientific content, mathematical claims, interpretation and final text.”

**Licence.** Your answers of 20 December 2026: “The text and figures of this paper are released under the Creative Commons Attribution 4.0 International licence (CC BY 4.0); the code that builds it is released under the MIT Licence.”
