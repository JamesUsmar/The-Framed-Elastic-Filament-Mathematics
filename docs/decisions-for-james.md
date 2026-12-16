# Decisions for James

These are the choices about the paper that are yours. Each is recorded in `registers/decisions.csv`. While it is open the build uses the option in the column “Build default” and the build manifest lists it as open; once you answer, the row is marked decided with your answer and the day, and the other options are removed from the sources.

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

His first answer of 14 December 2026 was to try to prove strict local minimality at λ = 20. A computer-assisted proof was found (`proofs/local-minimality/`), and his second answer that evening chose to put it into the paper: “A, but add a plain English cut-out section and appropriate diagrams to illustrate the mathematics”. Theorem 4.4 now says “strict local minimisers of F_C in D_F, modulo rigid motions, reparametrisations and constant rotations of the normal field, in the W^{2,2} × W^{1,2} topology”, and the new Section 4.4 states and proves Proposition 4.5, with a paragraph in plain words and Figures 3 and 4.

## Still open

These two are not claims. The paper left two pieces of mathematics unwritten, and the proposed text fills them in the way the rest of the paper seems to need. On 14 December 2026 James chose to settle both from his audit script, which has not yet been supplied; only the first eight characters of its SHA-256 hash, `f767f6da`, are recorded (`params/quoted.json`). Until it is read, both stay open and the build uses the proposed reading.

**F15, the norm of Proposition 4.3.** Are A_n and B_n the halved Fourier coefficients, A_n² = ½(a_n² + a_n′²)? With them, equation (24) gives the least ratio exactly. With whole coefficients the least ratio is half: 1.76715 for Lk = 0 and 0.59914 for Lk = ±1 (`results/circle.json`, `real_coefficient_ratio_n2`), against the printed 3.5343 and 1.1983. To be read from the script.

**F16, the energy E.** Is E[γ] the ring energy F_ring[γ, θ] with the phase θ minimised out, in the linking class of the circle? This is read from the last line of the proof. The other reading, F_ring varied in shape and phase together, gives a different Hessian, and the constant of the proposition would need checking again. To be read from the script.

## Corrections made by default

These follow from computation and change no claim; say if you object.

- **Three numbers of Table 2.** Solved exactly instead of on a grid, the lower bound at L_c = 2 is 3.49322 (printed 3.49323) and ΔF ≥ 0.91880 (printed 0.91882), and the optimal length is L = 6.0433 (printed 6.0405). The four-figure values in the proof and the abstract are unchanged.
- **One sentence in Section 7** says which numbers of the tables are quoted from your audit script (the residuals and C_R) and which are recomputed by this repository's code.
- **Paragraphs in plain words** end every section, as the project's instructions ask, and **two figures** are added: Figure 1, the Lk = 2 stability window, and Figure 2, the energy along the phase-slip path with the bounds of Theorem 4.4. Both are plots of computed numbers. Their words are Claude's and wait on your reading.
- **House style.** The paper is set in the house style of PAM: Helvetica at 10 pt, A4 with 2.2 cm margins, a title page with the abstract, the contents on their own page, “Page N of M”.

## Answered on 15 December 2026

**Section 6, the four obstructions.** After the attempt of 14 December (`proofs/obstructions/`), James was asked on a decision card “Rewrite Section 6 to say what is now proved about each obstruction?” and answered “Yes, all four items”. Section 6 now states, for each obstruction, what F_C lacks, what holds once structure is added and what stays open, with Remark 6.1 (the CHSH bound). Before the wordings went in they were checked against the notes by five further AI sessions and narrowed where they claimed more than the notes show; the changes from the wordings he saw are listed in `proofs/obstructions/README.md`. The section says that the supporting record has not been refereed. No person has checked the notes.

On 16 December 2026 he agreed to both of the following (“Yes agreed to 1,2,3 above.. do it!”). The CHSH combination now cites Clauser, Horne, Shimony and Holt (1969), and Section 5 points forward to item 4. A citation for the value 2√2 is held: the source proposed, B. S. Cirel'son, Letters in Mathematical Physics 4 (1980) 93–100, doi 10.1007/BF00417500, resolves at doi.org but could not be opened from a session, and a reference is not cited unread. As they stood on 15 December: Two things in it are still his to settle. The section names the CHSH combination and quotes the quantum value 2√2 as the standard one without a citation; a reference for each would need resolving and reading. And Section 5 still says that a comparison across N = 2, 3, 4 “remains open”, which is true in general but does not point to item 4 of Section 6, where one such comparison is reported; a forward reference there would change Section 5.

Asked on the same day whether Einstein's route to the field equations should enter the paper, he chose “Keep it as a note only” (`proofs/obstructions/3-lorentz/einstein-route.md`).

## Later, and yours

- **A DOI** for the paper. `paper/manifest.json` has `"doi": null`; the title page prints it once it is set.
- **A licence.** None has been chosen. PAM's manuscript is under CC BY 4.0.
- **A version and a release.** Naming the first version and releasing it are yours.
- **The bound M(ρ_c).** Proposition 4.3 rests on it and says so. Deriving it needs mathematics that has not been supplied.
- **Sources for named results** used without citation: Michell and Zajac, Eckhaus, Kato, Bogomol'nyi, Fenchel, Rellich–Kondrachov, Langer–Ambegaokar, the string method, and the CHSH inequality with its quantum value. Each would need resolving and reading before it is cited.
- **A page of key points** after the title page, as PAM has, would need your words signed off.
