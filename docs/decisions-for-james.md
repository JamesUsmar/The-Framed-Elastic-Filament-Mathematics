# Decisions for James

These are the choices about the paper that are yours. Each is recorded in `registers/decisions.csv`. While it is open the build uses the option in the column “Build default” and the build manifest lists it as open; once you answer, the row is marked decided with your words and the day, and the other option is removed from the sources.

You can answer them all at once, for example “accept all, F15 yes, F16 yes”.

## Four edits that change what the paper claims

In each, the review of 10 December 2026 found that the paper says more than the mathematics shows. The build default is the proposed wording, because it never claims more than the original; nothing is released until you decide.

**F1, the title.** “Variational Closure” and “Mathematical Core” suggest that the whole of Archematrix Mechanics is settled. The paper studies a simpler, cut-down model that leaves out PAM's caging and routing fields, its hard thickness and its burdens.

| | Wording |
| --- | --- |
| Original | Topological Metastability and Variational Closure of an Abelian–Higgs Framed Filament: A Constrained One-Substrate Mathematical Core for Archematrix Mechanics |
| Proposed | Topological Metastability and Variational Existence for an Abelian–Higgs Framed Filament: A Reduced One-Field Model Related to Archematrix Mechanics |

Recommendation: accept. The new title says what the paper proves.

**F10, the size \|v\|.** The original says the formulation “identifies” r = \|v\| with the inversion degree of freedom, as if the mathematics forced it. It is a choice, and a modulus cannot be negative while an inversion depth with two wells can.

| | Wording |
| --- | --- |
| Original | … and identifies the radial modulus r = \|v\| with the amplitude/inversion degree of freedom. |
| Proposed | We take the radial modulus r = \|v\| as the amplitude/inversion degree of freedom; this is a modelling choice, and unlike a two-well inversion depth the modulus cannot change sign. |

Recommendation: accept. It keeps the idea and says honestly what it is.

**F19, the circles at λ = 20.** “Local minimisers” means the lowest point in a neighbourhood. That has been proved only in the fixed-modulus limit (Proposition 4.3), and there only on the bound M(ρ_c). At λ = 20 what is shown is that every Fourier block of the second variation is positive: the circles are balanced, and small nudges do not grow.

| | Wording |
| --- | --- |
| Original | … are linearly stable local minimisers of F_C … |
| Proposed | … are linearly stable critical points of F_C … |

Recommendation: accept.

**F24, Section 6.** Matches F1.

| | Wording |
| --- | --- |
| Original | While Theorems 3.1–4.4 close the static variational core of F_C, … |
| Proposed | While Theorems 3.1–4.4 settle existence and the stability of circular states for F_C, … |

Recommendation: accept.

## Two readings to confirm

These are not claims. The paper left two pieces of mathematics unwritten, and the proposed text fills them in the way the rest of the paper seems to need. Please say whether that is what you meant.

**F15, the norm of Proposition 4.3.** Are A_n and B_n the halved Fourier coefficients, A_n² = ½(a_n² + a_n′²)? With them, equation (24) gives the least ratio exactly. With whole coefficients the least ratio is half: 1.76715 for Lk = 0 and 0.59914 for Lk = ±1 (`results/circle.json`, `real_coefficient_ratio_n2`), against the printed 3.5343 and 1.1983. Recommendation: yes, if that is what your audit script used.

**F16, the energy E.** Is E[γ] the ring energy F_ring[γ, θ] with the phase θ minimised out, in the linking class of the circle? This is read from the last line of the proof. Recommendation: yes.

## Corrections made by default

These follow from computation and change no claim; say if you object.

- **Three numbers of Table 2.** Solved exactly instead of on a grid, the lower bound at L_c = 2 is 3.49322 (printed 3.49323) and ΔF ≥ 0.91880 (printed 0.91882), and the optimal length is L = 6.0433 (printed 6.0405). The four-figure values in the proof and the abstract are unchanged.
- **One sentence in Section 7** says which numbers of the tables are quoted from your audit script (the residuals and C_R) and which are recomputed by this repository's code.
- **Paragraphs in plain words** end every section, as the project's instructions ask, and **two figures** are added: Figure 1, the Lk = 2 stability window, and Figure 2, the energy along the phase-slip path with the bounds of Theorem 4.4. Both are plots of computed numbers. Their words are Claude's and wait on your reading.
- **House style.** The paper is set in the house style of PAM: Helvetica at 10 pt, A4 with 2.2 cm margins, a title page with the abstract, the contents on their own page, “Page N of M”.

## Later, and yours

- **A DOI** for the paper. `paper/manifest.json` has `"doi": null`; the title page prints it once it is set.
- **A licence.** None has been chosen. PAM's manuscript is under CC BY 4.0.
- **A version and a release.** Naming the first version and releasing it are yours.
- **The bound M(ρ_c).** Proposition 4.3 rests on it and says so. Deriving it needs mathematics that has not been supplied.
- **Sources for named results** used without citation: Michell and Zajac, Eckhaus, Kato, Bogomol'nyi, Fenchel, Rellich–Kondrachov, Langer–Ambegaokar, the string method, Bell and Kochen–Specker. Each would need resolving and reading before it is cited.
- **A page of key points** after the title page, as PAM has, would need your words signed off.
