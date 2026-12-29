# Decisions for James

Figure numbers: on 21 December 2026 a new Figure 12 (the computed figure-of-eight loop beside Remark 4.2) was added, and the figures that were 12 to 22 became 13 to 23. An entry dated before that day gives the numbers the figures had then.

These are the choices about the paper that are yours. Each choice whose options are written into the paper's sources is recorded in `registers/decisions.csv`: while it is open the build uses the option in the column “Build default” and the build manifest lists it as open; once you answer, the row is marked decided with your answer and the day, and the other options are removed from the sources. The six wordings that the final check of the figures set out on 18 December 2026 were set out in this file alone; you answered them on 22 December 2026 (rows W16 to W22, below).

## Answered on 14 December 2026

James answered these on decision cards in the Claude Project on 14 December 2026. The rows of `registers/decisions.csv` record each answer, and the alternatives he did not choose have been removed from the sources.

| Item | His answer | What the paper now says |
| --- | --- | --- |
| F1, the title | The proposed title | Topological Metastability and Variational Existence for an Abelian–Higgs Framed Filament: A Reduced One-Field Model Related to Archematrix Mechanics |
| F10, the size \|v\| | The proposed wording | We take the radial modulus r = \|v\| as the amplitude/inversion degree of freedom; this is a modelling choice, and unlike a two-well inversion depth the modulus cannot change sign. |
| F24, Section 6 | A fuller wording that names the barrier, then tightened to “a lower bound on” it | While Theorems 3.1–4.4 settle existence, the stability of circular states and a lower bound on the energy barrier between them for F_C, four fundamental mathematical obstructions remain … (the words “completely open” were dropped on 15 December 2026, with the rewriting of Section 6 recorded below) |

On F24, his card wrote “Theorems 1–3”. The paper numbers its theorems by section (3.1, 4.1 and 4.4), so the source keeps its cross-references, `Theorems~\ref{thm:existence}--\ref{thm:barrier}`, which print “Theorems 3.1–4.4”.

**A note on the accuracy of F24.** Theorem 4.4 proves a lower bound on the barrier, ΔF ≥ 0.919 (1.407 after a numerical minimisation over the length), for paths from Lk = ±1 to Lk = 0, and only at α = 0.5 and λ = 20. The upper bound, 2.448, comes from a numerical saddle found within the planar circular states and is not a proof. So the paper shows that there is a barrier and brackets its height, [1.407, 2.448]; it does not settle the height, and it covers one pair of linking classes at one choice of parameters. “Settle … the energy barrier between them” reads a little stronger than that. A tighter wording would be “settle existence, the stability of circular states and a lower bound on the energy barrier between them”. On 14 December 2026 he chose that tighter wording on a second card, and the paper now uses it.

## Decided later on 14 December 2026

**F19, the circles at λ = 20.** “Local minimisers” means the lowest point in a neighbourhood. That has been proved only in the fixed-modulus limit (Proposition 4.3), and there only on the bound M(ρ_c). At λ = 20 what is shown is that every Fourier block of the second variation is positive: the circles are balanced, and small nudges do not grow.

| | Wording |
| --- | --- |
| Original | … are linearly stable local minimisers of F_C … |
| Proposed | … are linearly stable critical points of F_C … |

His first answer of 14 December 2026 was to try to prove strict local minimality at λ = 20. A computer-assisted proof was found (`proofs/local-minimality/`), and his second answer that evening chose to put it into the paper: “A, but add a plain English cut-out section and appropriate diagrams to illustrate the mathematics”. Theorem 4.4 now says “strict local minimisers of F_C in D_F, modulo rigid motions, reparametrisations and constant rotations of the normal field, in the W^{2,2} × W^{1,2} topology”, and the new Section 4.4 states and proves Proposition 4.5, with a paragraph in plain words and Figures 3 and 4 (Figures 15 and 16 since the figures were renumbered on 17 December 2026).

## Answered on 21 December 2026: F15 and F16

These two are not claims. The paper left two pieces of mathematics unwritten, and the proposed text fills them in the way the rest of the paper seems to need. On 14 December 2026 James chose to settle both from his audit script, which has not yet been supplied; only the first eight characters of its SHA-256 hash, `f767f6da`, are recorded (`params/quoted.json`). On 21 December 2026, asked on a decision card “Settle the two open readings in Proposition 4.3 without your audit script?”, he chose “Adopt both proposed readings”. Both are decided (rows F15 and F16), the paper prints the proposed wording, as it already did, and the choices are gone from the source. They were settled by his decision, not read from the script, which has still not been supplied; the numbers that the audit section quotes from it stay quoted.

**F15, the norm of Proposition 4.3.** Are A_n and B_n the halved Fourier coefficients, A_n² = ½(a_n² + a_n′²)? With them, equation (24) of the text of 10 December (equation (26) of the PDF today) gives the least ratio exactly. With whole coefficients the least ratio is half: 1.76715 for Lk = 0 and 0.59914 for Lk = ±1 (`results/circle.json`, `real_coefficient_ratio_n2`), against the printed 3.5343 and 1.1983. Adopted: the norm uses the halved coefficients.

**F16, the energy E.** Is E[γ] the ring energy F_ring[γ, θ] with the phase θ minimised out, in the linking class of the circle? This is read from the last line of the proof. The other reading, F_ring varied in shape and phase together, gives a different Hessian, and the constant of the proposition would need checking again. Adopted: E is F_ring with the phase minimised out.

## Corrections made by default

These follow from computation and change no claim; say if you object.

- **Three numbers of Table 2.** Solved exactly instead of on a grid, the lower bound at L_c = 2 is 3.49322 (printed 3.49323) and ΔF ≥ 0.91880 (printed 0.91882), and the optimal length is L = 6.0433 (printed 6.0405). The four-figure values in the proof and the abstract are unchanged.
- **One sentence in Section 7** says which numbers of the tables are quoted from your audit script (the residuals and C_R) and which are recomputed by this repository's code.
- **Paragraphs in plain words** end every section, as the project's instructions ask, and **two figures** are added: Figure 1, the Lk = 2 stability window, and Figure 2, the energy along the phase-slip path with the bounds of Theorem 4.4 (Figures 10 and 13 since 17 December 2026). Both are plots of computed numbers. Their words are Claude's and wait on your reading.
- **Pagination and paragraphs** (17 December 2026, on your request of 16 December). Long paragraphs are split where a sentence ends, with no word changed, in the abstract and Sections 1, 4, 5 and 7, and so are the longer paragraphs in plain words, whose box can now hold several. Section 6's four numbered items are Sections 6.1 to 6.4, every sentence kept; the three cross-references that said “item” name the subsection instead. The page layout keeps a heading, the start of a statement or the first lines of a paragraph from standing alone at the foot of a page, and lets more figures share a page.
- **Eighteen rendered figures** (17 December 2026, on your request of 16 December): Figures 1 to 9, 11, 12, 14 and 17 to 22, photographs of three-dimensional models rendered with Blender, each from its own script, with its Blender file. With the four drawn figures the paper has 22, numbered by their place. Each was written by one Claude sub-session and checked by another, which recomputed what its picture, lettering and caption say; Claude looked at every picture and every page. Their captions, the lettering on them, the sentence that points to each in the text and the pointers added to the paragraphs in plain words are Claude's and wait on your reading. Figures 19, 21 and 22 picture statements of Section 6 that rest on the record in `proofs/obstructions/`, which no person has checked, and Figure 12 plots a path of steepest descent that the build computes and the paper's Section 7 does not describe.
- **A final check of the whole branch** (17 December 2026). Two more Claude sub-sessions read it, one every caption and pointer against the text, the other every page of the PDF. Their findings were applied where the words are Claude's: the caption of Figure 21 keeps the statuses of Section 6.3 (proved for X*(0), computer-assisted for X*(±1)); the captions of Figures 6, 8 and 22 say what their pictures show; sentences of the main text now point to Figures 10 and 13; Figure 15 stands next to its first mention; and the pointer in Section 3's plain words names the four failures that Figure 6 draws. Figure 3 is relettered (∫_γ, as in equation (4)), Figure 13's legend moved under its axes and four labels of Figure 15 moved off their lines; the PDF's bookmarks print the mathematics of four headings, the References have a line in the contents, the PDF names its title and author, and a count in Table 2 keeps its word. Two sentences of Section 6's plain words, written with the rewriting of Section 6 that you agreed to on 15 December, said more than the section, and were narrowed to it:

| | Wording |
| --- | --- |
| Before | With the cost that stops the loop passing through itself switched off, small wobbles of the round loops do not blow up under the rules tried; … |
| Now | With the cost that stops the loop passing through itself switched off, a computer check shows that small wobbles of the round loops whose arrow winds once or not at all do not blow up under the rules tried; … |
| Before | A version that respects Einstein's special relativity can be written down by hand only if the cost that stops the loop passing through itself is left out; under the one such version examined, small wobbles of the round loops grow, and nothing here produces gravity. |
| Now | A version that respects Einstein's special relativity can be written down by hand once the cost that stops the loop passing through itself is left out; no version that keeps that cost has been built. Under the one such version examined, small wobbles grow on the round loop whose arrow does not wind, a computer check finds the same at one setting for the loops whose arrow winds once, and nothing here produces gravity. |

Section 6.1 states the first only for the circles with Lk = 0 and ±1, computer-assisted (those with Lk = 2 and 3 fail the bending test at λ = 20); Section 6.3 says that no invariant replacement for the Möbius term is constructed, not that none exists, and proves the growth for X*(0) only, with X*(±1) computer-assisted at one setting. Say if you want the old words back.
- **House style.** The paper is set in the house style of PAM: Helvetica at 10 pt, A4 with 2.2 cm margins, a title page with the abstract, the contents on their own page, “Page N of M”. `docs/product-description.md` sets it out clause by clause, with where the paper stands.

## Answered on 15 December 2026

**Section 6, the four obstructions.** After the attempt of 14 December (`proofs/obstructions/`), James was asked on a decision card “Rewrite Section 6 to say what is now proved about each obstruction?” and answered “Yes, all four items”. Section 6 now states, for each obstruction, what F_C lacks, what holds once structure is added and what stays open, with Remark 6.1 (the CHSH bound). Before the wordings went in they were checked against the notes by five further AI sessions and narrowed where they claimed more than the notes show; the changes from the wordings he saw are listed in `proofs/obstructions/README.md`. The section says that the supporting record has not been refereed. No person has checked the notes.

On 16 December 2026 he agreed to both of the following (“Yes agreed to 1,2,3 above.. do it!”). The CHSH combination now cites Clauser, Horne, Shimony and Holt (1969), and Section 5 points forward to item 4. A citation for the value 2√2 is held: the source proposed, B. S. Cirel'son, Letters in Mathematical Physics 4 (1980) 93–100, doi 10.1007/BF00417500, resolves at doi.org but could not be opened from a session, and a reference is not cited unread. As they stood on 15 December: Two things in it are still his to settle. The section names the CHSH combination and quotes the quantum value 2√2 as the standard one without a citation; a reference for each would need resolving and reading. And Section 5 still says that a comparison across N = 2, 3, 4 “remains open”, which is true in general but does not point to item 4 of Section 6, where one such comparison is reported; a forward reference there would change Section 5.

Asked on the same day whether Einstein's route to the field equations should enter the paper, he chose “Keep it as a note only” (`proofs/obstructions/3-lorentz/einstein-route.md`).

## Answered on 17 December 2026

On 16 December 2026 James asked for the paper to be easier to read, with better pagination and paragraphs, and for many figures, made as photographs of three-dimensional models rendered with Blender, with the Blender files kept in the repository. Two choices came up on the way, and he answered both on decision cards.

- **The frame of Theorem 4.1.** The code and one sentence of Section 4.4 used the mirror image of the frame whose vectors Theorem 4.1 prints. He chose “Use e1 = e2 × T”: Theorem 4.1 stays as printed, Lk is the usual linking number, and the sentence of Section 4.4, the code's frame and panel (a) of the minimality schematic follow it. With that frame the Hessian of the code matches the printed block to 1e-9; the spectrum and every conclusion on stability are unchanged.
- **Figures for Section 6.** He chose “Make all four”, as schematics, one for each of Sections 6.1 to 6.4.

He also chose to render the final pictures on his own computer. The app there did not yet offer the paper's folder, so the eighteen were rendered in the cloud at the size of the paper, 2000 pixels wide. On 17 December 2026 he made it a rule that every render is made on his PC (`docs/local-pc.md`); they were made again there on the night of 17 to 18 December 2026, and again on 18 December after the final check of the figures.

## Open: the paper's project of its own (17 December 2026)

On 17 December 2026 James renamed this repository JamesUsmar/The-Framed-Elastic-Filament-Mathematics and asked for the paper to have a Claude Project of its own, with its sources and instructions; for his PC to hold the working files, intermediate products and releases; for Blender on his PC to do all rendering; and for PAM's house style to be reviewed and added to the new project's directions. Five things from that are his. The first is settled.

1. **The project's instructions.** He put the proposed text of `docs/project-instructions.md` into the new project's instructions, word for word, on 17 December 2026, with the handover and the README of the project's pack.
2. **The title and the new name.** The repository is now called *The Framed Elastic Filament Mathematics*. The paper's title, which he chose on 14 December 2026 (F1), and the running header, “Abelian–Higgs Framed Filament”, are unchanged. They change only if he says so. On 19 December 2026 he chose a new title, “Topological Metastability and Variational Existence for a Framed Filament” (row T1, below).
3. **What the house style asks for and the paper lacks** (`docs/product-description.md`, section 6): a page of key points and a précis for general readers after the title page, whose words he signs off, and a declarations section (the generative-AI statement, data and code, the licence). Both were drafted from the paper's own statements; he signed them off on 20 December 2026, and the paper prints them (below, “Answered on 20 December 2026”).
4. **Six readings of the house style for figures** (section 7 there): a rendered figure is a JPEG with its Blender file and no SVG (A1); the studio and the geometry are shared modules that hold no figure (A2); the tests of the studio may run where the tests run (A3); under F12, words may stand on a model made to carry them when their label names it (A4); words keep 1.5 points from a model and from a drawn figure's lines, while a line drawn over a rendered picture may come up to words but not cross them (A5); and words may stand across the pale shaded levels of a drawn figure whose contour lines are not drawn, as in panel (b) of Figure 15 (A6).
5. **The layout of his PC's folder** (`docs/local-pc.md`): seven folders, from the clone of the repository to the releases, with Blender's Python environment kept outside OneDrive.

## The review of 16 December 2026: three answered on 17 December, one choice left

On 17 December 2026 James answered questions 2 to 4 below on a decision card, “Apply all three”, and the paper now carries each proposed wording (rows R2 to R4 of `registers/decisions.csv`). Lower bounds are printed rounded down by the format `floorN` of `filament/values.py`, which stops the build if a printed lower bound would stand above its value; upper bounds keep their formats. The tables below keep the wordings as they were put to him.

On 16 December 2026 James supplied a referee-style review of the paper (six pages, “major revision”) with a pasted summary whose links carry a ChatGPT tag. It is not peer review, and no person has checked it. Claude treated each finding as a claim to test against the code and the text. Four of them call for a change of wording, which is yours to make. For each, the current text, the proposal and what the finding rests on:

**1. The caption of Figure 13 (corrected on 17 December 2026; one choice left).** It said each state on the plotted path is “the least energy among planar circular states with the normal field held at ψ(0) = m”. That is not so: the code lowers the energy from the state before, starting at the circle with Lk = +1, so it follows the winding states. At m = 0.6 a state that does not wind has energy 0.882 above E₀, against 3.346 for the state on the path (run on 17 December 2026). The final check of 17 December found two more faults in the same caption: it called the curve “the phase-slip path of Theorem 4.4”, which the proof describes as the minimum-energy path of Section 7, while the curve is the path that the code uses to find the saddle and differs from the path of steepest descent of Figure 12; and it called E±1 “the energy of the start”, though the plotted path starts at m = 0.6, 3.346 above E₀. The caption and the legend are Claude's words, so they were corrected:

| | Wording |
| --- | --- |
| Before | … the circular states on the phase-slip path of Theorem 4.4, each the least energy among planar circular states with the normal field held at ψ(0) = m, as m falls from 0.6 to 0.15, where the energy is highest, …, with the energy E±1 of the start, the saddle, and the two lower bounds of the theorem. |
| Now | … planar circular states on one path towards the circular saddle of Theorem 4.4, not the path of Figure 12: with the normal field held at ψ(0) = m, each state is found by lowering the energy from the state before, starting at the circle with Lk = +1, as m falls from 0.6 to 0.15, where the energy is highest, …; with the energy E±1 of the circles with Lk = ±1, the saddle, and the two lower bounds of the theorem, printed rounded down. |

The choice left is yours if you want it: Figure 13 could plot the energy along the path of steepest descent that Figure 12 draws, from Lk = +1 over the saddle to Lk = 0, so that both figures show one path. Whether that path is the one that your audit script computed for Section 7 is not checked.

**2. Lower bounds printed rounded up.** A number printed after “≥” should be rounded down, or the inequality says slightly more than was proved; an upper bound should be rounded up. Seven printed lower bounds, of four computed quantities, are rounded to the nearest digit, which here is up (`results/barrier.json`, checked on 17 December 2026):

| Where | Computed | Printed | Proposed |
| --- | --- | --- | --- |
| Abstract, ΔF ≥ | 0.918805 | 0.919 | 0.918 |
| Abstract, ΔF ≥ (length optimised) | 1.406659 | 1.407 | 1.406 |
| Theorem 4.4 and its proof, ΔF ≥ (length optimised) | 1.406659 | 1.4067 | 1.4066 |
| Proof of Theorem 4.4, at least E₀ + (length optimised) | 3.981069 | 3.9811 | 3.9810 |
| Table 2, F_C − E₀ ≥ (L_c = 2) | 3.493215 | 3.49322 | 3.49321 |
| Table 2, F_C − E₀ ≥ (length optimised) | 3.981069 | 3.98107 | 3.98106 |
| Table 2, ΔF ≥ (length optimised) | 1.406659 | 1.40666 | 1.40665 |

The proposal prints every lower bound rounded down and every upper bound rounded up, as the build already does for the constants of Proposition 4.3; the paragraph in plain words would follow the abstract. Nothing else changes. Figure 13's legend, whose words are Claude's, already prints the two bounds rounded down, ΔF ≥ 0.918 and ΔF ≥ 1.406.

**3. Remark 5.2 on halves and thirds.** It says that σ₁σ₂σ₁ = Δ is a square root of the full twist in B₃, which is true, and concludes that “rigid twisting of a 3-strand cage therefore supplies halves as readily as thirds”. But Δ exchanges the strands at two corners and leaves the third in place, so it is not a rigid turn of a triangular cage; a rigid turn through 2π/3 gives δ₃, a third of the full twist (checked by working out the permutations). Rigid twisting of an N-strand cage gives N-ths of the full twist for every N, so it still does not single out N = 3, but for that reason and not the one printed. Proposition 5.1 also says that Δ² generates the centre of B_N; that holds for N ≥ 3, while B₂ is abelian and its centre, all of it, is generated by σ₁.

| | Wording |
| --- | --- |
| Current | In B₃, η₃ = σ₁σ₂σ₁ = Δ satisfies δ₃³ = Δ² = η₃²: the full twist admits both a cube root and a square root. Rigid twisting of a 3-strand cage therefore supplies halves as readily as thirds and cannot defeat a dyadic (N = 2) comparator. |
| Proposed | In B₃ the full twist has both a cube root and a square root, δ₃³ = Δ² = (σ₁σ₂σ₁)². Only the cube root comes from a rigid twist: σ₁σ₂σ₁ exchanges two corners of the triangle and fixes the third, so it is not a rigid turn of the cage. A rigid twist of an N-strand cage gives N-ths of the full twist for every N, so rigid twisting alone does not single out N = 3 against a dyadic (N = 2) comparator. |

Proposition 5.1 would say “… a power of Δ², which generates the centre of B_N for N ≥ 3 …”, and the paragraph in plain words would say that twisting N strands as a rigid whole gives N-ths of a full turn for every N. Figure 18 illustrates only the other sentence of the remark, on discs that all touch.

**4. Coercivity in Theorem 3.1.** F_C does not change when a curve is moved bodily, while the size of the curve in W^{2,2} grows without limit as it is moved away, so F_C cannot be coercive on the whole slice. The proof first moves each curve so that γ(0) = 0 (inferred; the proof's first lines do exactly this).

| | Wording |
| --- | --- |
| Current | … F_C is coercive on the constant-speed slice of W^{2,2}(S¹; ℝ³) × W^{1,2}(S¹; ℝ³), weakly lower semicontinuous, and attains a global minimiser … |
| Proposed | … F_C is coercive on the constant-speed slice of W^{2,2}(S¹; ℝ³) × W^{1,2}(S¹; ℝ³) with γ(0) = 0, weakly lower semicontinuous, and attains a global minimiser … |

The recommendation for questions 2 to 4 was the proposed wording, which he chose, and for question 1 to keep the corrected caption. On 18 December 2026 he answered “All” to a set of choices that included replotting Figure 13 on the path of Figure 12, and it was done: Figure 13 now plots the energy along the two curves of steepest descent from the saddle, from Lk = 1 over the saddle to Lk = 0, with the part on which ψ winds once in blue, the part on which it does not in orange, and a dot where v vanishes. Its caption and the sentence of Section 4.3 that points to it are Claude's and wait on his reading:

| | Wording |
| --- | --- |
| Caption, before | … planar circular states on one path towards the circular saddle of Theorem 4.4, not the path of Figure 12: with the normal field held at ψ(0) = m, each state is found by lowering the energy from the state before, … |
| Caption, now | … the planar circular states on the path of Figure 12, the two curves of steepest descent from the circular saddle of Theorem 4.4, from the circle with Lk = 1 over the saddle to the circle with Lk = 0, … The field ψ winds once up to the dot, where v vanishes at one point, and not at all beyond it. Level lines give … |
| Pointer, before | Figure 13 plots the energy of computed circular states that lead up to the circular saddle, … |
| Pointer, now | Figure 13 plots the energy along the same path, … |

The head of the script of Figure 12 still describes the old Figure 13; it is corrected when Figure 12 is next rendered on the PC, since a change to its script marks the picture out of date. Whether the path is the one that the audit script computed for Section 7 is not checked.

Not proposed, and not in the paper: the review's suggestion that the Möbius energy adds (2π²/3) α_ex (n³ − n) to the bending blocks (checked by quadrature for n = 2, 3, 4; the argument in function spaces and the preprint it cites were not checked); its stronger lower bound 1.6413 (not checked); and four works of earlier research it says the paper should cite (not opened; the bibliography is yours).

## The final check of the figures (18 December 2026): six wordings, answered on 22 December, and what is left for later

On the night of 17 to 18 December 2026 the eighteen rendered figures were made at their final size on James's PC. A final check of those pictures and of every page of the PDF, by four AI sub-sessions that looked and four that tried to refute what the first four found, found faults in the lettering and in the drawn figures, which are corrected (`CHANGELOG.md`); a second check, by four more sub-sessions, of the pictures made again and of the PDF built from them confirmed each correction. The two checks also found six places where the words could be clearer or say slightly more than was computed. Each changes what the paper says, so each is his. For each, the words now and the words proposed; the recommendation is the proposal, except where it says otherwise.

**1. The caption of Figure 11.** On the right-hand ring, the one that buckles, a thin frosted circle shows where the ring was; the left-hand ring keeps its place, so no circle shows there. The caption does not mention the circle.

| | Wording |
| --- | --- |
| Now | … right, mode n = 2, as the Michell criterion (19) fails. |
| Proposed | … right, mode n = 2, as the Michell criterion (19) fails, with a thin frosted circle where the ring was. |

**2. The caption of Figure 16.** The plot has two series, one for the circle with Lk = 0 (blue) and one for the circles with Lk = +1 and −1, whose values are the same (orange), each with its own dashed limit; the legend names them, but the caption reads as if there were one.

| | Wording |
| --- | --- |
| Now | … for n = 0 to 60, at α_T = α_K = α_θ = … and λ = …, with its limit as n → ∞ (dashed). |
| Proposed | … for n = 0 to 60, for the circle with Lk = 0 and the circles with Lk = ±1, at α_T = α_K = α_θ = … and λ = …, with the limit of each as n → ∞ (dashed). |

**3. The caption of Figure 19.** A thin orange line on each bowl shows the ball's path, and the caption does not mention it.

| | Wording |
| --- | --- |
| Now | balls mark a nearby shape (steel) and its earlier places (frosted), the dashed ring the starting height. |
| Proposed | balls mark a nearby shape (steel) and its earlier places (frosted), an orange line its path, and the dashed ring the starting height. |

**4. Figure 22: “loop” or “strand”.** The lettering on the figure says “loop” (“one loop”, “extra energy per loop from the other loops”), as the paragraphs in plain words do, while its caption and Section 6.4 say “strand”. Either word is right; the figure would match the caption beside it if its lettering said “strand” (recommended), or it can keep “loop”, which matches the plain words that also point to it.

**5. The title of Section 6.** “Open Obstructions Toward Fundamental Physics”, from the text of 10 December 2026. “Toward” is the more American form; the paper writes “towards” elsewhere, and the house style is British spelling. Proposed: “Open Obstructions Towards Fundamental Physics”. The bookmark and the contents follow the heading.

**6. The window of the circle with Lk = 2, and “stable” in Tables 1 and 2.** Remark 4.2 prints the window as 3.9478 < λ < 7.1152. The computed upper end is 7.115186…, so 7.1152, rounded to the nearest digit, lies just above it, and the printed window says slightly more than was computed; the lower end, 3.9478 against 3.947761…, errs on the safe side. A window says no more than was computed when its lower end is rounded up and its upper end down, as Figure 10's note and Table 2 already print it, 3.948 < λ < 7.115. Proposed: 7.1151, by the format `floor4` of `filament/values.py`, whose guard stops the build if a printed end would stand outside the window; the other printed ends keep their values. Tables 1 and 2 also say “stable” where Remark 4.2 and Figure 10 say “linearly stable”, which is what the two criteria test, and what the build computes for both tables: the last column of Table 1 is headed “Stable at λ = 20, α_ex = 0”, and three rows of Table 2 say “stable”, for Lk = 1, 2 and 3. Proposed: “linearly stable” in each. For Lk = 0 and ±1 at λ = 20 Proposition 4.5 shows more, strict local minimality, which the column does not claim and Theorem 4.4 already states. The paragraph in plain words, which says that such a ring is stable only for a middle range, keeps its plain word.

| | Wording |
| --- | --- |
| Now | Remark 4.2: … a genuine re-entrant stability window 3.9478 < λ < 7.1152 in which X_*^(2) is linearly stable … Table 1, last column: “Stable at λ = 20, α_ex = 0”. Table 2: “stable λ > 1.786”; “stable 3.948 < λ < 7.115”; “no stable circular window on [0.1, 50]” |
| Proposed | Remark 4.2: … a genuine re-entrant stability window 3.9478 < λ < 7.1151 in which X_*^(2) is linearly stable … Table 1, last column: “Linearly stable at λ = 20, α_ex = 0”. Table 2: “linearly stable λ > 1.786”; “linearly stable 3.948 < λ < 7.115”; “no linearly stable circular window on [0.1, 50]” |

Left for the next change to the figures, since none is a question of wording: Figure 14's clear plate shows a dark broken line along its edge, and in Figure 17 the grey arrow of the turn hides the front side of the square of four strands, because the arrow is drawn at the radius of the strands, both there before the final pictures; Figure 3's key, taller in the final pictures, moved what follows it, so that Figure 14 prints two pages after the page that first mentions it and pages 8, 20 and 25 end about a sixth, a sixth and a quarter empty, because the paragraph in plain words that follows does not fit and is not split; in Figure 18 the white end of the leader runs beside the barb of the upper arrowhead; the name of the tangent T in Figure 2 stands about twice as far from its arrow as the other names stand from theirs, which a thin leader would mend; and `figures/studio.py` writes a figure's picture before it saves the Blender file and reads it back for paths of the machine, so a figure that this guard stops keeps its new picture and loses its Blender file, which `test_every_figure_has_its_three_files` then reports, though the studio's account says that a guard that stops writes nothing. The paper's own Claude Project takes these over with the figures.

## Answered on 19 December 2026

**The captions.** James read a pack that set each of the twenty-two figures beside its caption and every sentence that points to it, with the two sentences of Section 6's paragraph in plain words before and after their narrowing of 17 December (`docs/drafts/2026-12-18/figure-captions-for-reading.pdf`). Asked on a decision card “Approve the figure captions and the two Section 6 sentences as they stand?”, he chose “Approve all as they stand”. The card did not put the six wordings of 18 December to him, three of which touch the captions of Figures 11, 16 and 19; they stay open, and the paper keeps its present words.

**Landscape pages.** With the captions settled, every figure and table was looked at in the PDF built that day. Each fits the upright measure with its lettering legible, and the log reports no overfull box, so no page needs to be landscape (clause H23 stays “nothing to judge”).

**The generative-AI statement, three facts.** For the draft of the Declarations he said: name the latest Claude model where model names are commonly cited, otherwise “Anthropic Claude”; Grammarly (Superhuman) and OpenAI's ChatGPT were also used, at no particular date; and the AI-generated review of 16 December 2026 is not to be mentioned, being part of the iterative development, with the use of ChatGPT covered by the statement. The draft in `docs/drafts/2026-12-18/` follows; he signed it off on 20 December 2026 with the rest of the Declarations.

## Raised on 19 December 2026: the pictures supplied that day

[`docs/reviews/2026-12-19-uploaded-pictures.md`](reviews/2026-12-19-uploaded-pictures.md) reviews the sixteen pictures he supplied (AI-made infographics and photographs of a spinning ribbon toy) and his question whether spinning, twisted and caged strings might bear on unusual results at CERN. It finds no new result the paper should prove, several statements in the infographics that are wrong or that the paper shows it cannot claim, and no link to collider data that the paper could claim (Section 6). One photograph shows the twisted cage of Proposition 5.1, and points at a question the paper already names as open: which shape a twisted cage takes is decided by its energy (Remark 5.2). One question is his: whether the paper says anything new because of them. The recommendation is to change nothing, since Section 6.1 already says that $F_C$ scores shapes that stand still; the alternatives are one sentence in Section 6.1 naming steadily spinning shapes as an open problem, or a separate study of them. The paper keeps its present words until he answers.

He answered on a decision card the same day: “Add one sentence to Section 6.1”, and asked for research on spinning filaments and twisted cages. The sentence is C3 below.

## Raised on 19 December 2026: citation gaps, Figure 6, and the sentence for Section 6.1

[`docs/reviews/2026-12-19-citation-gaps.md`](reviews/2026-12-19-citation-gaps.md) records the work. On his message of that day (“identify all citation gaps - and add into our paper”), row C1, five works are cited, each read first: Tuckerman and Barkley 1990 (Eckhaus criterion), Goriely 2006 (the twisted-ring block of Theorem 4.1), O'Hara 1991 (Möbius energy), Johansson 2017 (ball arithmetic) and E, Ren and Vanden-Eijnden 2007 (string method). Three questions were his, and he answered all three that day: he signed off C2 and C3 as written (“Sign off all of them as written”) and chose to cite Michell 1890 beside Goriely 2006 (“Yes, cite it beside Goriely 2006”, row C4). The wordings below are now in the paper.

**C2, what follows an instability.** His question on Figure 6 of Goriely 2006 found a small gap: the paper's tests say when a circle loses linear stability, but not what shape replaces it, and “before hardening into n = 2 buckling at larger λ” says a little more than they show. Proposed for Remark 4.2, in place of that clause: “in which X_*^(2) is linearly stable to both Eckhaus and Michell perturbations, and above which its n = 2 bending mode is unstable. The criteria concern the second variation alone: they say when a circle loses linear stability, not which shape replaces it. For the classical twisted elastic ring the loss of stability can be abrupt rather than gradual, and when several bending modes are unstable at once the shape that appears follows the mode that grows fastest, which need not be the first to lose stability [Goriely 2006]. Which mode grows fastest depends on a law of motion, which F_C does not fix (Section 6.1).” And in the plain words of Section 4, after “fail the bending test and would buckle”: “, though the test does not say what shape they would buckle into.” He signed them off as written.

**C3, the sentence for Section 6.1.** After “… and a principle that would single out one law remain open.”, proposed: “So does the question whether, under some law of motion, the filament has states that keep their shape while turning steadily about an axis: turning can itself reshape an elastic filament, which, driven to turn at one end in a viscous fluid, stays straight below a critical rate and whirls round in a bent shape above it [Wolgemuth 2000].” He signed it off as written.

**Michell 1890.** The original source of the Michell criterion, Messenger of Mathematics 19, 181–184, was read from the page images of a scan at RCIN and states the criterion of Theorem 4.1 at r_0 = 1. It has no DOI. On his decision Theorem 4.1 cites it beside Goriely 2006, and its entry links the scan in place of a DOI. The entry first gave pages 181–183; on 20 December 2026 it was corrected to 181–184, because the article ends in the upper half of page 184, which holds the condition on the total twist that the paper cites, and Cayley's next article begins below it.

## Raised on 19 December 2026: the title page and the abstract

He asked four things that afternoon: why the title is not the repository's name, why the ORCID iD is not a link, why the date is wrong, and whether the abstract should open “This paper formulates and analyses …”. Asked about the title in the project chat, he chose “Topological Metastability and Variational Existence for a Framed Filament” (row T1), with no subtitle, in place of the title of F1. The title page, the running header and the PDF's title print it, and the README, `CITATION.cff` and the wiki name it. The introduction still names *Principles of Archematrix Mechanics*, which the old subtitle named, and the abstract still calls the functional an Abelian–Higgs one. On his answer of the same afternoon the title page prints “ORCID iD”, ORCID's own spelling, linked to his record.

**The ORCID iD** on the title page is now a link to his record, https://orcid.org/0009-0001-2491-1066.

**The date.** The title page prints `date_printed` of `paper/manifest.json`, which still held 10 December 2026, the date of the text he supplied, through every change made since; the dates the PDF records were fixed to the same day. It now prints 19 December 2026, the PDF's dates follow it, and the check “date” stops the build when the printed date is older than the newest change recorded in `CHANGELOG.md` or answer recorded in `registers/decisions.csv`.

**C5, the abstract in the third person.** Both voices are accepted in mathematics papers: “we” is the usual one, and the third person is equally correct. Changing only the first sentence would leave the abstract switching between the two, so the proposal changes all four places: “This paper formulates and analyses a self-contained variational model …”; “The paper establishes three infinite-dimensional results. First (Theorem 3.1), using Fenchel's theorem, …, it proves …”; “Second (Theorem 4.1), it derives … and proves …”; “Third (Theorem 4.4), it proves a finite-barrier lower bound: …”. Nothing else in the abstract changes. The body keeps “we” in the five sentences that use it, which is common. Shown the abstract before and after, he signed it off the same afternoon (“The redrafted abstract looks great - thanks”), and the paper now prints it.

## Answered on 20 December 2026: the key points, the précis and the Declarations

Asked on a decision card “Sign off the key points, précis and Declarations as drafted?”, with the text in front of him (`docs/drafts/2026-12-18/key-points-precis-declarations-draft.md`, brought up to date with the paper that day), he chose “Yes, all three as written”. Page 2 now prints the ten key points and the précis, and a page before the References prints the Declarations: competing interests, funding, data and code, ethics, the generative-AI statement and the licence. The brackets that named the statement behind each key point were for checking and are not printed, and the numbers are placed by the build. [`docs/reviews/2026-12-20-key-points/signed_off.md`](reviews/2026-12-20-key-points/signed_off.md) records his answer, the text shown and how the paper prints it, and `tests/test_front_matter.py` holds both pages to it, word for word. A change to either takes his sign-off of the new words.

## Answered on 22 December 2026: the six wordings, one more, and the Möbius integral

You asked to see the open wordings before and after. Checked against the paper as it built that day, none of the six of 18 December had been settled by a later change. They were set out for you with their present and proposed wordings, numbered as the paper now prints them (the Figures 16, 19 and 22 of 18 December are 17, 20 and 23, and Section 6 is Section 7), with the Möbius integral of Definition 2.2 (row A4), as eight items. Two differed from 18 December: item 6 proposed “positive second variation” in Tables 1 and 2, not “linearly stable”, because row W15 had made that the paper's term where no law of motion is given; and item 7 was new, the lettering “linearly stable” on Figures 10 and 11. Asked on a decision card “Which of the open wordings should go into the paper?”, you chose “All eight as proposed, with strand”.

The paper now prints: the captions of Figures 11, 17 and 20 naming the frosted circle, the two curves and the orange path (W16 to W18); “Towards” in the title of Section 7 (W20); the window of Remark 4.2 as 3.9478 < λ < 7.1151, its ends rounded inwards under guards, and “positive second variation” in Table 1's last heading and three rows of Table 2 (W21); the label of Figure 10 (W22); and the integral of Definition 2.2 written out, with \|γ̇\| in the integrand to match the length in the same sentence (A4). No choice is open. Figures 11 and 23 were rendered again on your PC that evening with their new lettering, “positive second variation” and “strand” (W22, W19). Two section titles that broke a word with a hyphen are now set ragged right, and the build stops on a heading that does so. The record is [`docs/reviews/2026-12-22-open-wordings/`](reviews/2026-12-22-open-wordings/).

## Later, and yours

- **The DOI** was given on 21 December 2026: 10.5281/zenodo.25478423, the Zenodo DOI that always points to the latest version. The title page, `CITATION.cff` and the README carry it. Tested that day through doi.org's handle interface, it did not resolve, while a control DOI (10.1007/BF00417500) fetched by the same route did; Zenodo's own record page and DataCite's record of it could not be fetched either. A DOI Zenodo has reserved resolves once its record is published, and it has resolved since 29 December 2026, when the record was.
- **The licences** were chosen on 20 December 2026. He first answered “MIT”, believing the repository already had it (GitHub showed no licence); asked whether MIT, which is written for software, should cover the paper's text, he answered “Agreed CC BY 4.0 for the paper”. So the paper, as its PDF and LaTeX with the pictures of its figures, is under CC BY 4.0 (`LICENSE-paper`), and the code under MIT (`LICENSE`). PAM's code is under GPL version 3, so the two repositories differ there. The Blender scene files are named by neither answer. His other answers that day, no funding, no competing interests, and code and data available from GitHub (which holds once the repository is public), are written into the Declarations, which he signed off the same day and the paper prints. The repository has been public since 29 December 2026, so the statement on data and code holds.
- **A version and a release.** On 29 December 2026 he chose “Yes, with both corrections” for version 1.0.0 (rows C7 and C8; [`docs/releases/v1.0.0/decision.md`](releases/v1.0.0/decision.md)). On 29 December 2026 he published the release on GitHub and the repository became public, and at his request the Zenodo record was published ([`docs/releases/v1.0.0/published.md`](releases/v1.0.0/published.md)).
- **The bound M(ρ_c).** Proposition 4.3 rests on it and says so. Deriving it needs mathematics that has not been supplied.
- **Sources for named results** still used without citation: Fenchel, Kato, Rellich–Kondrachov and the Sobolev embedding, Bogomol'nyi, Ginzburg–Landau, Richardson extrapolation, spectral differentiation, Each needs a copy read before it is cited; [`docs/reviews/2026-12-19-citation-gaps.md`](reviews/2026-12-19-citation-gaps.md) lists the candidate for each. A copy of Richardson 1911 is in the sources folder on his PC, not yet read. The quantum value 2√2 of the CHSH combination cites Cirel'son 1980 since 19 December 2026. The Eckhaus and Michell criteria, the Möbius energy, the ball arithmetic and the string method are cited since 19 December 2026.
