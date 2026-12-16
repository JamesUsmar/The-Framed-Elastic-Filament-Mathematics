# Changelog

## Unreleased

### Changed (16 December 2026)

- On the author's answer of 16 December 2026, Section 6 cites Clauser, Horne, Shimony and Holt (1969) for the CHSH combination, with the entry in the bibliography and its row in `registers/references.csv`, and Section 5 points forward to item 4 of Section 6 from Remark 5.2 and from its paragraph in plain words. The quantum value 2√2 is still quoted as the standard one without a citation: the source proposed for it (Cirel'son 1980, doi 10.1007/BF00417500) could not be opened, so it is held.

### Changed (15 December 2026)

- Section 6 is rewritten on the author's answer of 15 December 2026 (“Yes, all four items”). Each of the four obstructions now says what F_C lacks, what holds once structure is added to it and what stays open, on the notes of `proofs/obstructions/`; Remark 6.1 proves the CHSH bound for a local classical completion; the paragraph in plain words follows. No obstruction is removed. The wordings proposed on 14 December were checked sentence by sentence against the notes before they went in and were narrowed where they said more than the notes show. No number, figure or result changes.

### Added (14 December 2026, night)

- `proofs/obstructions/`: the attempt on the four obstructions of Section 6, with what was proved, computed and not shown for each, and a proposed wording for each item. The paper is unchanged.

### Changed (14 December 2026, evening)

- F19 is decided. A computer-assisted proof (`proofs/local-minimality/`) shows that the circles X*(0), X*(+1) and X*(−1) at λ = 20 are strict local minimisers of F_C modulo rigid motions, reparametrisations and constant rotations of the normal field, in W^{2,2} × W^{1,2}. On the author's answer, Theorem 4.4 says so, and a new Section 4.4 states and proves it as Proposition 4.5, with a paragraph in plain words, a schematic (Figure 3) and a plot of the coercivity ratio by Fourier mode (Figure 4).
- New `filament/minimality.py`, the closed-form Fourier blocks of the second variation, which writes `results/minimality.json`; the numbers printed beside Proposition 4.5 come from it. `circle.json` and `barrier.json` are unchanged.
- `requirements.txt` adds sympy and python-flint, which the proof script needs.

### Changed (14 December 2026, later)

- The author answered three of the six open wordings: F1, the title (“Variational Existence for … A Reduced One-Field Model Related to Archematrix Mechanics”); F10, r = |v| called a modelling choice; and F24, Section 6, in a fuller wording that names the energy barrier. The alternatives he did not choose are removed from `paper/` and the rows of `registers/decisions.csv` are marked decided.
- On a second answer the same day, F24 says the theorems settle “a lower bound on the energy barrier between them”, since Theorem 4.4 proves only a lower bound.
- F15, F16 and F19 stay open, with the proposed wording in the build.
- The check “decisions” now also stops the build when a decided choice still has its alternatives in the source.

### Added (14 December 2026)

- The Python build of the paper: `filament/` computes every number from `params/` into `results/`, places it in the LaTeX through `paper/values.json`, runs twelve checks and compiles the PDF in the house style of *Principles of Archematrix Mechanics*.
- The text starts from the revision of 10 December 2026 in `source/2026-12-10/`. The six edits that wait on the author (F1, F10, F15, F16, F19, F24) are kept as choices in `registers/decisions.csv`, built with the proposed wording until he decides.
- Numbers recomputed by solving exactly: in Table 2 the lower bound at L_c = 2 is 3.49322 (was 3.49323), ΔF ≥ 0.91880 (was 0.91882), and the optimal length L = 6.0433 (was 6.0405).
- A sentence in Section 7 saying which numbers of the tables are quoted from the author's audit script and which are recomputed.
- A paragraph in plain words at the end of each section, and two figures: Figure 1, the Lk = 2 stability window, and Figure 2, the energy along the phase-slip path with the bounds of Theorem 4.4.
- Every reference ends with its DOI link, as recorded resolving in `registers/references.csv`.
- Tests, the documentation in `docs/`, the wiki's pages in `docs/wiki/`, `CITATION.cff`, and two workflows that run only by hand or on a release tag.
