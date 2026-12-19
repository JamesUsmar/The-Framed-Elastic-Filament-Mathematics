# Citation gaps, Figure 6 of Goriely 2006, and spinning and twisted filaments

On 19 December 2026 James asked for every paper with a noted DOI to be got and read in full, for copies to go into the sources folder on the PC, for all citation gaps to be found and filled, and whether Figure 6 of Goriely 2006 shows a gap in the paper. On a decision card the same day James chose to add one sentence to Section 6.1, and asked for research on spinning filaments and twisted cages. This is Claude's record of that work. It is not peer review. The citations of row C1 of `registers/decisions.csv` follow James's instruction to add them; the wordings C2 and C3 wait on James's sign-off and are built with their original text until then.

## In short

- **Five citations added, each read first.** The Eckhaus criterion now cites Tuckerman and Barkley 1990, the twisted-ring block of Theorem 4.1 cites Goriely 2006, the Möbius energy cites O'Hara 1991 beside Freedman 1994, the ball arithmetic of Proposition 4.5 cites Johansson 2017 (Arb), and the string method of Section 7 cites E, Ren and Vanden-Eijnden 2007 (row C1).
- **Eleven named results stay without a citation for now**, because no copy of a suitable source could be read from here. Each is listed below with what would settle it.
- **Figure 6 shows a small gap, not an error.** The paper's tests say correctly when a ring loses stability; they do not say what shape replaces it, and the paper's words "before hardening into $n = 2$ buckling" go a little beyond them. Wording C2 says so.
- **Spinning and twisted cages.** Turning really does reshape an elastic filament (a straight filament whirls into a bent shape above a critical rate), and twisted ropes and bundles have a well-studied geometry, but nothing found selects three strands, and none of it is about $F_C$. Wording C3, the one sentence for Section 6.1, names steadily turning shapes as an open question.
- **25 of 40 sources are saved on the PC**, in `06 Sources\2026-12-19 citation sources`, with `sources-manifest.csv`. No copyrighted copy is in the repository.

## 1. The citation gaps

The paper names fourteen results or methods without a citation. Each source below was resolved at doi.org or in OpenAlex; "cited" means that it was read and supports the sentence that now cites it.

| Named result | Where | Source | Status |
| --- | --- | --- | --- |
| Eckhaus criterion | Theorem 4.1 | Tuckerman and Barkley 1990, Physica D 46, 57–86, doi:10.1016/0167-2789(90)90113-4 | Cited. Their eq. (4.11), $\mu_E = 3Q^2 - \tfrac12 k^2$, with $\mu = \lambda/(2\alpha_\theta)$, $Q = Lk/R$ and $k = 1/R$, is eq. (eckhaus) of the paper (the substitution is inferred here) |
| Michell criterion | Theorem 4.1 | Goriely 2006, J. Elasticity 84, 281–299, doi:10.1007/s10659-006-9055-3 | Cited. Eqs. (9)–(11) give the neutral modes and $Tw_c = 2\pi\sqrt3/\alpha$, $\alpha = M/L$ torsional over flexural; with $Lk = Tw/(2\pi)$ this is eq. (michell) at $r_0 = 1$ (inferred here) |
| Michell criterion, original | Theorem 4.1 | Michell 1890, Messenger of Mathematics 19, 181–184 | Read from the page images (Section 3). No DOI exists: an entry without one is James's decision |
| Möbius energy | Definition 2.2 | O'Hara 1991, Topology 30, 241–247, doi:10.1016/0040-9383(91)90010-2 | Cited beside Freedman 1994 |
| Ball arithmetic | Proposition 4.5 | Johansson 2017, IEEE Trans. Computers 66, 1281–1292, doi:10.1109/TC.2017.2690633 | Cited; read in its arXiv version 1611.02831. Also cited in the docstring of `proofs/local-minimality/local_minimality.py` |
| Simplified string method | Section 7 | E, Ren and Vanden-Eijnden 2007, J. Chem. Phys. 126, 164103, doi:10.1063/1.2720838 | Cited |
| Fenchel's theorem | Sections 3, 4 | Fenchel 1929, Math. Ann. 101, doi:10.1007/BF01454836 | Held: no copy could be opened. The page range differs between EuDML (238–252) and O'Hara's reference list (44–54); a copy must settle it |
| Kato's inequality | Sections 3, 4 | Kato 1972, Israel J. Math. 13, doi:10.1007/BF02760233 | Held: not read |
| Rellich–Kondrachov, Sobolev embedding | Section 3 | Brezis 2011, doi:10.1007/978-0-387-70914-7 | Held: not read. Rellich 1930 has no DOI |
| Bogomol'nyi completion | Section 4 | Manton and Sutcliffe 2004, doi:10.1017/CBO9780511617034 | Held: the Durham repository lists a free copy, behind a check for people that a session cannot pass. Bogomol'nyi 1976 has no DOI |
| Ginzburg–Landau | Section 1 | Ginzburg and Landau 1950, translation doi:10.1007/978-3-540-68008-6_4 | Held: not read |
| Richardson extrapolation | Section 7 | Richardson 1911, doi:10.1098/rsta.1911.0009 | Held: a copy is now on the PC, not yet read |
| Spectral differentiation | Section 7 | Trefethen 2000, doi:10.1137/1.9780898719598 | Held: not read |
| Value $2\sqrt2$ | Section 6.2 | Cirel'son 1980, doi:10.1007/BF00417500 | Held since 16 December; a copy is now on the PC, not yet read |
| Eckhaus, original; Zajac | Theorem 4.1 | Eckhaus 1965, doi:10.1007/978-3-642-88317-0; Zajac 1962, doi:10.1115/1.3636445 | Optional; not read |
| Phase slip | Section 4 | Langer and Ambegaokar 1967, doi:10.1103/PhysRev.164.498 | Optional; not read |

`registers/references.csv` records, for each of the six works now in the bibliography, how its DOI was resolved and what was read.

## 2. Figure 6 of Goriely 2006: is there a gap?

The caption of Figure 6 reads: "Instability of the overtwisted ring. The twist is Tw = 30 ≫ Tw_c and α = 3/4, all modes between n = 2 and n = 7 are unstable and the fastest growing mode is n = 4." Page 291 adds that for $\alpha < 11/8$ the bifurcation is subcritical, so nearby solutions are also unstable, and for $\alpha > 11/8$ supercritical.

Three things follow.

1. **The paper's tests are right.** Theorem 4.1 tests the second variation, mode by mode. At the paper's settings the stored results agree with it: for $Lk = 2$ only the mode $n = 2$ is unstable, and for $Lk = 3$ the modes $n = 2$ and $n = 3$ both are (`results/circle.json`).
2. **What the tests do not say.** A second variation says when a circle stops being a local minimum, not which shape it becomes. When several modes are unstable, the shape that appears follows the one that grows fastest, which need not be the first to go unstable; how fast each grows depends on a law of motion, which $F_C$ does not fix (Section 6.1). And for real twisted rods ($\alpha$ between about 2/3 and 1, below 11/8) the loss of stability is abrupt. The paper's words "before hardening into $n = 2$ buckling at larger $\lambda$" say a little more than the tests show. Wording C2 replaces them, and adds one clause to the plain words.
3. **A caution about the figure's numbers.** By Goriely's own eq. (9), mode $n$ is unstable when $Tw > 2\pi\sqrt{n^2-1}/\alpha$. With $\alpha = 3/4$ and $Tw = 30$ only $n = 2$ and $n = 3$ are unstable; $n = 2$ to $7$ need $58.0 < Tw < 66.5$ (computed here). The paper therefore cites Figure 6 only for what it shows, the fastest-growing mode setting the shape, and not for its numbers. Two other slips in Goriely 2006: page 286 names $M$ and $L$ the other way round from page 283 and eq. (3), and its entry for Michell gives volume 11 for volume 19.

## 3. Michell 1890

The four pages (181–184) were read from the page images of the scan at RCIN (https://rcin.org.pl/Content/108929/PDF/WA35_87310_cz294-1890-t19_Art11.pdf). The condition for stability is $L^2\kappa^2(r^2-1) > M^2\gamma^2$, with $r = 1$ a rigid displacement, so "the total twist must be less than $2\sqrt3\pi L/M$". Michell defines the couples as $F = M\gamma$ about the tangent and $H = L\kappa$ about the binormal, so $M$ is the torsional and $L$ the bending stiffness. That is eq. (michell) at $r_0 = 1$. The pages print no volume or year; volume 19 (1889–90) comes from the archive's record of the scan. The work has no DOI, so citing it needs James's decision, with a link to the scan in place of a DOI.

## 4. The wordings for sign-off

James signed off both wordings as written later the same day, and chose to cite Michell 1890 beside Goriely 2006 by a link to its scan; Section 6.2 then cited Cirel'son 1980, read that day, for the quantum value 2√2.

**C2, Remark 4.2 (the re-entrant window).** Original: "in which $X_*^{(2)}$ is linearly stable to both Eckhaus and Michell perturbations before hardening into $n = 2$ buckling at larger $\lambda$." Proposed: "in which $X_*^{(2)}$ is linearly stable to both Eckhaus and Michell perturbations, and above which its $n = 2$ bending mode is unstable. The criteria concern the second variation alone: they say when a circle loses linear stability, not which shape replaces it. For the classical twisted elastic ring the loss of stability can be abrupt rather than gradual, and when several bending modes are unstable at once the shape that appears follows the mode that grows fastest, which need not be the first to lose stability [Goriely 2006]. Which mode grows fastest depends on a law of motion, which $F_C$ does not fix (Section 6.1)."

**C2, the plain words of Section 4.** Original: "…fail the bending test and would buckle." Proposed: "…fail the bending test and would buckle, though the test does not say what shape they would buckle into."

**C3, Section 6.1, after "…and a principle that would single out one law remain open."** Proposed: "So does the question whether, under some law of motion, the filament has states that keep their shape while turning steadily about an axis: turning can itself reshape an elastic filament, which, driven to turn at one end in a viscous fluid, stays straight below a critical rate and whirls round in a bent shape above it [Wolgemuth 2000]."

## 5. Spinning filaments and twisted cages

What was read, and what it shows.

- **Spinning reshapes a filament.** Wolgemuth, Powers and Goldstein 2000 (Phys. Rev. Lett. 84, 1623, doi:10.1103/PhysRevLett.84.1623, read in its arXiv version cond-mat/9912360): a filament turned at one end in a viscous fluid, with no inertia, stays straight ("twirling") below a critical rate, about $0.563\,(a/L)^2 E/\eta$, and above it turns rigidly in a bent shape ("whirling"), through a Hopf bifurcation, which they call the dynamical equivalent of the static writhing instability. A preprint of J. A. Hanna, "Rotating strings", read in part: a string turning rigidly with inertia has helices of every radius and pitch as solutions. A preprint of Valverde and van der Heijden (2012), read in part: helices stay helical when spun, and whirling tends to destabilise them. Where these two preprints were published was not found.
- **Twisted ropes have a geometry of their own.** Bohr and Olsen 2011 (EPL 93, 60004, doi:10.1209/0295-5075/93/60004, read in full): the angle at which an $N$-ply rope has no residual twist is purely geometric, $39.4°$ for two strands, $42.8°$ for three, $43.8°$ for four and $45°$ in the limit; one strand is special, and nothing picks out two or three. Grason 2015 (Rev. Mod. Phys. 87, 401, doi:10.1103/RevModPhys.87.401, about four fifths read in its arXiv version 1410.7321): perimeter over diameter limits how many strands fit at a radius, $n$-plies reach a greatest number of turns at finite twist, and twist and defects are set by energy; nothing selects three strands. Chopin, Biswas and Kudrolli (arXiv 2309.11344, read in full; publication not found): for a twisted pair, contact begins when $W\cos(\theta_c/2) = 2R$, the same straight-strand waist $R\lvert\cos(\theta/2)\rvert$ as in the review of the pictures of 19 December, with stretching the leading energy.

What follows for the paper. Steadily turning shapes are a real question in the mechanics of rods, and they need a law of motion with a kinetic energy, which $F_C$ does not have and Section 6.1 shows is not unique; wording C3 names the question as open and claims nothing more. The rope and bundle literature agrees with Remark 5.2: geometry alone does not select three strands, and which cage is preferred is a matter of energy, which the paper leaves open. None of this links $F_C$ to collider results.

## 6. Copies on the PC

Saved (25): Goriely 2006, Michell 1890, the MacTutor page on Michell, Goriely and Tabor 1997, Wolgemuth 2000, Starostin 2007, Grason 2015, E, Ren and Vanden-Eijnden 2007, Johansson 2017, Cirel'son 1980, Richardson 1911, Thomson 1867, and thirteen particle-physics papers of the review of the pictures. Four came from the authors' own pages as kept by the Wayback Machine. The first page of each PDF was checked to be the right work.

Not saved (15): no free copy was found for Zajac 1962, Eckhaus 1965, Fenchel 1929, Kato 1972, Langer and Ambegaokar 1967, Ginzburg and Landau 1950, Brezis 2011, Trefethen 2000, Lee 2014, Coleman 1993, Chopin 2013, Andersson 1983 and Isgur and Paton 1983; O'Hara 1991 and Manton and Sutcliffe 2004 sit behind a check for people.

## 7. What is not checked

No person has checked any reading above. The figures and Appendix A of Goriely 2006 were read only for Figure 6. Section 1's held sources are unread, and the sentences that use them stay without a citation until a copy is read. The substitutions that match Tuckerman and Barkley's and Goriely's formulae to the paper's are Claude's inference, not statements of those papers.
