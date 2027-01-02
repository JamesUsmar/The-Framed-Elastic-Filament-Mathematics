# Changelog

## Unreleased

### Corrected (documentation, 2 January 2027)

- The wiki's page on the paper gave the barrier of Theorem 4.4 as it stood before the change of 19 December 2026 (at least 0.9188), and the tests of Theorem 4.1 as only sufficient with self-repulsion. It now says what version 1.0.0 proves: a least climb strictly between 1.6419 and 2.447613, and tests that are necessary and sufficient. Three statements in the wiki and two in `docs/product-description.md` that were waiting on the author or on publication are brought up to date, the wiki's first page links the release, the DOI and the explainer site, and the README says that the companion repository is private. The paper, its figures and the site are unchanged.

### Corrected (site, 31 December 2026): narrow windows and small phones

- In windows from 900 to about 1,180 pixels wide the loop passed behind the ends of the opening words. Up to about 1,100 pixels, and on phones narrower than 393, the widest equations of the academic reading were cut off at the edge of their card until they were scrolled sideways, so that the bounds of the price seemed to end at “< 2” and not at “< 2.45”. The opening words now keep to the column of the cards, an equation is drawn smaller where its card is narrow, and where the title reaches under the buttons it starts below them. No word changed, and nothing moved in windows of 1,334 pixels and wider, or from 412 to 899. `tests/test_website.py` holds all three, two of them in a browser with `tests/page_fits.js`, and each check is shown to catch the page without its rule. The author chose the correction on 31 December 2026 (“Yes, once it passes my checks”). The paper is unchanged.
- In the academic reading, in windows from 900 to about 1,040 pixels wide, the panel of numbers lay over the ends of the words in the cards, by up to 18 pixels where the window has a scrollbar, and below 950 pixels the buttons did too, by up to 21. A panel is now no wider than the room beside the cards. Where that makes it narrower, the change in energy stands below its name and the names of the four terms of the energy are smaller. In a window 320 pixels wide one equation of the limits was still cut off, and is now drawn smaller. No word changed, and nothing moved from 360 to 899 pixels or from 1,150. The check from the author's PC found the panel; `tests/page_fits.js` now opens the page with a scrollbar and looks at every screen that has a panel.

### Published (site, 31 December 2026)

- At the author's request of 31 December 2026 (“publish to the .oi”, that is, github.io), the site goes to GitHub Pages, from the branch `gh-pages`, which holds `build/site/` as `python -m filament.website` wrote it, with both films. The film's ten Blender files were built again, because `filament/website.py`, from which their shapes come, now also places the films; no shape changed. The paper is unchanged.

### Changed (site, 30 December 2026): the film at the end of the story

- At the author's choice of 30 December 2026 (“Yes, add both films”), the page ends its story with the whole film in place of the ten-second clip: the reading that is chosen picks the film, and the narrator's words can be read under it, taken from `film/narration.json`. The two films are kept out of `main` for their size. `site/media/films.json` holds their hashes; the build shows the film only when both are in `site/media/`, and stops if one is another film. The paper is unchanged.

### Added (film, 30 December 2026): the other nine shots

- At the author's choice of 30 December 2026 (“Yes, build the other nine shots”), which also settles both readings and the look of the closing shot, `film/shots.py` gives the ten shots their shapes, their cameras and the numbers they show, from the shapes of the site and the paper's results. `film/cues.json` says where in each reading the words begin that go with an event of the picture, so that one picture serves both; each shot lasts as long as its longer reading needs, and the film 4 min 25 s. `film/render.py` builds the shots in Blender (`film/scenes/`) and renders them, in a rough quality or the final one; `film/letter.py` letters them, with the equations in the academic film, and joins them with each reading.
- Guards stop a shot whose parts leave the picture or run under its words, a camera in Blender that does not stand where the lettering expects it, and frames of different scenes or qualities in one folder. A rough cut was rendered on the author's PC and sent to him; at his choice (“Yes, with two small fixes first”) the flat ring of the ninth shot is seen from higher, where it mirrors no light, and the plain film calls the eighth shot's number “Energy above no turn”, since it counts from the ring with no turn. In the fifth shot an outline is no longer seen while it lies in the surface of the knot, where the two showed through each other in patches; the other nine shots are the same to the last number. The whole film was then rendered at full quality on his PC, and both films were lettered and joined; where a camera changes within a shot, the picture now goes to black. The paper is unchanged.

### Changed (film, 30 December 2026): the narrator, both readings in full, and the closing shot

- The author did not like the female voice of the test clip and asked for the male voice of his film on multisystem flares; on hearing it he wrote “Like the new voice!”. One narrator now reads both films, a blend of two voices of the open Kokoro model at the same pace as there (`film/finish.py`). A word the pronouncing dictionary does not hold stops the run until its sound is given.
- `film/narration.json` holds both readings of the whole film in ten shots, and `film/narration.py` times them. The words are the author's to sign off before the film is rendered.
- In the closing shot the whole ring now stays in the picture, above the lettering, and the white arrow and its foot shrink to nothing together. The camera stands higher, so that the band's narrowing is seen from its broad side. Guards stop the shot if the ring leaves the picture or the arrow is seen end-on. The clip is rendered on the author's PC and kept without sound in `film/shot08-silent.mp4`, from which `film/finish.py` letters the two clips of the site. The paper is unchanged.

### Added (29 December 2026): a pilot of the explainer site, and one shot of its film

- The explainer site tells the whole story, at the author's choice of 29 December 2026 (“Build the other eight screens”): bending a ring while its turn stays, the object, the five costs, the knots and their floors, the nudges, the two tests of the ring with two turns, its descent to the figure of eight, and the four things the paper does not say, each in both voices, with the equations in the academic one. `filament/models.py` stores the shapes the site draws in `site/models.json`, with the hashes of the files they came from, so that the site builds without Blender and stops when one of them has changed; `explorations/route_to_eight.py` runs the descent of Figure 12 again and keeps the shapes on the way (`explorations/2026-12-29-route-to-eight/`). Works the page cites are links to their DOIs. The paper is unchanged and the site is not published.
- At the author's choice of 29 December 2026 (“Yes, build the pilot first”), `site/` holds two screens of a site that tells the paper's story as the reader scrolls, in plain or academic words, with shapes in three dimensions that can be turned; `python -m filament.website` runs the route of Figure 13 again, compares every number with `results/barrier.json` and writes `build/site/`. The site is not published. `film/shot08_closing.py` builds a ten-second shot of the same route in Blender, to be rendered on the author's PC. `barrier.descent` can return every state of the route; its results are unchanged, and so is the paper.
- The academic voice of the site shows the mathematics as the story builds it, at the author's request of 29 December 2026 (“The Academic one needs more Math detail to show what mathematics is being used as it develops the narrative story”): the field and its angle, the energy and its five terms, the circles' closed forms, the linking number as writhe and twist, the saddle, the zero of the field and the two bounds of Theorem 4.4. The equations are written in LaTeX in `site/index.html`, and `filament/website.py` turns them into MathML; a panel splits the energy along the route into its four terms, which must add up to it. The shot is rendered, on the author's PC, and `film/finish.py` letters it for `site/media/`, with the paper's symbols under the academic voice, and gives it two stand-in voices.

### Recorded (29 December 2026): version 1.0.0 published

- `docs/releases/v1.0.0/published.md` records the release on GitHub, the Zenodo record and the checks made afterwards. The README, `docs/decisions-for-james.md` and the wiki no longer say that the repository is private or that the DOI does not resolve. The paper is unchanged.

## 1.0.0 (29 December 2026)

### Changed (29 December 2026): the first version named, with two corrections

- At the author's choice of 29 December 2026 (“Yes, with both corrections”; `docs/releases/v1.0.0/decision.md`), the paper is version 1.0.0 and dated that day, and two corrections are made. The statement on data and code says that the residuals and the constants C_R of Section 5 are quoted from a separate script that is not in the repository (C7). The entry for Ishizeki's preprint links its DOI, tested on 28 December, in place of its arXiv address, which printed after “scan:” (C8).
- `tests/test_front_matter.py` holds the Declarations to the new record, and shows that only that one statement changed; a new test holds the version and its date to one value in `paper/manifest.json`, `CITATION.cff`, the README, the wiki and the release notes.

### Recorded (28 December 2026): the first release prepared

- `docs/releases/v1.0.0/` holds the draft release notes, the entries for the Zenodo record and the checks made before a first release, with two corrections to the text that wait on the author. The version number is a proposal; nothing is tagged or released, and the paper is unchanged. The register records that the DOI of Ishizeki's preprint now has a record at doi.org, and the README of the review checks no longer says that the paper does not carry their results.

### Changed (22 December 2026): the six wordings of 18 December, one more, and the Möbius integral

- At the author's choice of 22 December 2026 (“All eight as proposed, with strand”, on a card after he read each wording beside the present one; `docs/reviews/2026-12-22-open-wordings/`), rows W16 to W22 and A4 are decided:
  - the caption of Figure 11 says that the thin frosted circle marks where the right-hand ring was (W16); that of Figure 17 names its two curves, Lk = 0 and Lk = ±1, each with its own dashed limit (W17); that of Figure 20 names the orange line of the ball's path (W18);
  - the title of Section 7 says “Towards” (W20);
  - Remark 4.2 prints the window of the circle with Lk = 2 as 3.9478 < λ < 7.1151: its ends are printed with the formats `ceil4` and `floor4`, whose guards stop the build if a printed end lies outside the computed window, and Table 2's ends, and the lower end of its Lk = 1 row, with `ceil3` and `floor3`, which print the same digits as before; Table 1's last heading and three rows of Table 2 say “positive second variation” in place of “stable” (W21);
  - Figure 10 is redrawn with the label “positive second variation for 3.948 < λ < 7.115” (W22);
  - Definition 2.2 writes the Möbius energy out as the full ordered double integral, with |γ̇(u)| |γ̇(y)| in the integrand to match the length in the same sentence, and its alternatives leave the source (A4). No choice is open.
- Figures 11 and 23 are rendered again on the author's PC with their new lettering, “positive second variation” and “strand” (W22, W19).
- Section and subsection headings are set ragged right with no hyphenation, so that the titles of Sections 6 and 7 no longer break “Question” and “Physics”; the build now stops on a numbered heading that breaks a word with a hyphen (`filament/latex.py`, with a test that makes it fail).

### Changed (22 December 2026): the energies $E_0$ and $E_1$ named in the barrier figures

- On his answer of 22 December 2026 (“yes cite Ishizeki's paper at the circle Hessian and make the three small fixes”), the captions of Figures 13 to 15 say what $E_0$ and $E_1$ are, and Figure 14 draws the level that Theorem 4.4 guarantees at a field zero (read from `results/static_barrier.json`, with a guard that the saddle lies at or above it). The labels inside the Blender pictures (Figures 13 and 15) are not changed: they are rendered on his PC.

### Changed (21 December 2026): Figure 12 photographed from the other side

- At the author's choice of 21 December 2026 (“View from behind works best”, of the views of the smooth model), Figure 12 is photographed from 205° round and 30° above, in place of 25° and 38°, so that the band's turn through the crossing is seen face on and not edge-on. The loop, the field, the caption and the sentence that points to the figure are unchanged.

### Added (21 December 2026): a smooth Blender model of the loop of Figure 12

- `explorations/model_buckled_loop.py` builds the loop of Figure 12 as a smooth curve with a smooth band (a periodic cubic spline through the computed vertices, and the computed field carried along it), saves it as a Blender scene on a turntable, and photographs it from five sides, on the author's PC, after he asked to see the loop built properly in 3D. Its guards hold the smooth model to the computed writhe and twist; `tests/test_model_buckled.py` makes each fail. It is not a figure of the paper and changes nothing in it.

### Changed (21 December 2026): a new Figure 12, the computed figure-of-eight loop

- On his answers of 21 December 2026 (“Add”, then “yes, as written” to the words shown), row G1 adds Figure 12 after Figure 11: the loop that the exploration reaches from the circle with Lk = 2 at λ = 20 and α_ex = 0.02, a critical point of the discretisation with no downhill direction, rendered as a blue tube with its normal field as a band (`figures/fig12_buckled_shape.py`), with the caption and the sentence that points to it as he read them. Its numbers are placed by the build from `results/buckled_shape.json`, which `filament/buckled_shape.py` reads from the exploration and checks with numpy alone (`filament/framed_polygon.py`, which `filament/buckled.py` now uses for the writhe); four new keys in `paper/values.json`. `tests/test_buckled_figure.py` makes each guard fail.
- The figures that were 12 to 22 are now 13 to 23: their scripts, pictures, Blender files and records are renamed, the text includes them by their new names, and the heads of their scripts, `filament/barrier.py`, `filament/minimality.py`, the wiki's page “The paper” and the description of the Product give the new numbers. The drawn figures were drawn again in the cloud; the rendered ones are rendered again on the author's PC. The head of the script of Figure 13 (the phase slip) no longer describes the plot of Figure 14 as it was before 18 December.

### Changed (21 December 2026): the paper's DOI

- The author gave the paper's DOI, 10.5281/zenodo.25478423, the Zenodo DOI that always points to its latest version. `paper/manifest.json` carries it, so the title page prints it under the correspondence line as a link to doi.org; `CITATION.cff` and the README give it too. Tested that day through doi.org's handle interface, it did not resolve, while a control DOI fetched by the same route did; a DOI that Zenodo has reserved resolves once its record is published. A test holds the title page and `CITATION.cff` to the same DOI.

### Added (21 December 2026): a script that photographs the buckled shapes

- `explorations/render_buckled_shapes.py` photographs five end shapes of the exploration in Blender (a steel tube with the field as a green and purple ribbon), for the author to look at; they are not figures of the paper. It is run on the author's PC. Its guards check each shape file against its record (the twist recomputed without JAX), and refuse a polygon with an edge under a fifth of the mean; `tests/test_render_buckled.py` makes each fail.
- Checking the shape files found that the Lk = 3 run at α_ex = 0.02 has a collapsed edge and the two at α_ex = 0 are poorly resolved. The record says so in a correction; the Lk = 2 runs behind the sentence of Remark 4.2 are unaffected.

### Changed (21 December 2026): F15 and F16 decided

- On his answer “Adopt both proposed readings” (21 December 2026), rows F15 and F16 are decided: the norm of Proposition 4.3 uses halved Fourier coefficients, so that the printed λ_sur (now equation (26)) is the least ratio exactly, and E is the ring energy with the phase minimised out, in the linking class of the circle. The paper already printed both; the original alternatives are taken out of the source and the title page's date moves to 21 December 2026. They were settled by his decision, not read from his audit script, which has not been supplied; the numbers the audit section quotes from it stay quoted.
- Earlier summaries in the project called these two rows “Figures 15 and 16”, which they are not; his answer of that morning about Figures 15 and 16 was not taken as settling them.

### Changed (21 December 2026): one sentence in Remark 4.2 on the shapes after the circle buckles

- On his answers of 21 December 2026 (“Both”, then “Add the sentence as written” on a decision card), row S1 ends Remark 4.2 with one sentence: a numerical exploration of a discretised F_C, a computation and not a proof, finds the circle with Lk = 2 losing stability abruptly at the upper end of its window, and the energy falling from it towards a figure-of-eight loop in which part of the twist has become writhe, and it names `explorations/buckled_shapes.py`. The sentence holds no number. `tests/test_buckled_sentence.py` holds its words and checks that the results it reports still say so. The date the paper prints is 21 December 2026. The docstrings of `filament/buckled.py` and `explorations/buckled_shapes.py` now give the record's true paths and say that the remark names them.

### Changed (20 December 2026): the page of key points and précis, and the Declarations

- On his answer “Yes, all three as written” (20 December 2026) to the drafts he read, page 2, after the title page, prints ten key points and a précis for general readers in three paragraphs, and a new page before the References prints the Declarations: competing interests, funding, data and code, ethics, the generative-AI statement and the licence. The contents list the Declarations. The paper grows from 36 to 38 pages.
- The words are the ones he read. The brackets that named the statement behind each key point were for checking and are not printed; the numbers are placed by the build (three new keys: the window of the twice-wound circle rounded inwards at two decimals, and the repulsion threshold at four); the AI statement names Proposition 4.5 and Section 7 by cross-reference. The model's name and the licence's name are kept as macros in the preamble, because their version numbers are names, not values of the paper. The page of key points and précis is set at a line spacing of 1.0, as PAM sets its précis, so that it fits on page 2.
- `docs/reviews/2026-12-20-key-points/signed_off.md` records the question, his answer and the text shown; `tests/test_front_matter.py` holds both pages to it word for word, in the LaTeX and in the built PDF, with a test that a changed word is caught. Clauses H21 and H26 of the house style are now met.

### Added (20 December 2026): an exploration of the shapes after the circle buckles

- On his answer “Yes, all three stages” (20 December 2026), a discretised F_C (`filament/buckled.py`), checked against the thresholds of Theorem 4.1 with and without self-repulsion, follows the shapes that leave the circles with Lk = 2 and 3 when they fail the Michell test (`explorations/buckled_shapes.py`, results in `explorations/2026-12-20-buckled-shapes/`). The record is `docs/reviews/2026-12-20-buckled-shapes.md`. It is numerical exploration, not used by the paper; nothing in the paper changes. JAX, which it needs, is in `requirements-explore.txt`, not in the build's requirements; `tests/test_buckled.py` is skipped without it.

### Recorded (20 December 2026): the licences

- The author chose the licences (row L1 of `registers/decisions.csv`): Creative Commons Attribution 4.0 International for the paper, as its PDF and LaTeX with the pictures of its figures (`LICENSE-paper`), and MIT for the code (`LICENSE`). The README, `CITATION.cff`, the wiki's page “Open decisions” and the draft of the Declarations say so. Nothing in the paper changes; the Declarations page waits on his sign-off of its generative-AI statement.

### Changed (20 December 2026): Michell's pages corrected to 181–184

- The entry for Michell 1890 gave pages 181 to 183, and the change of 20 December that credited Langer and Singer kept them, reading page 184 as the start of another article. Page 184 holds both: Michell's article ends in its upper part, with the condition on the total twist that Theorem 4.1 cites him for, and Cayley's next article begins below it (the order of the text on that page in the scan's text layer, fetched on 20 December 2026, and a second reading of the page image on the author's PC). The entry now gives 181–184, the register's record of the reading is corrected, and a test holds the range.

### Changed (20 December 2026): Golovaty, Novack and Sternberg cited before the static barrier

- On his answer “Yes, with the proposed sentence” (20 December 2026), Section 4.3 cites Golovaty, Novack and Sternberg (2021) for a related winding barrier on a fixed interval. The arXiv version 1 was read in full; the journal text was not. Their mountain-pass theorem is not relied on.
- The build's check for a heading stranded at the foot of a page no longer takes the last line of a displayed fraction for one (it now needs a word of lower-case letters), with a test.

### Changed (20 December 2026): Ishizeki and He cited at the Hessian of the Möbius energy

- On his answers of 20 December 2026 (“Cite it by its arXiv address now” and “cite the He (2000) ... better to be safe”), Appendix A cites Ishizeki's preprint (version 2, linked by its arXiv address, as Michell is linked by its scan; its DOI was not tested) for the agreement of the Hessian multiplier, and He (2000) as reported by Ishizeki. He's paper was not read; the register says so, and the sentence, which reads “cited here as cited by Ishizeki”, claims nothing beyond Ishizeki's attribution (the author dropped a closing clause saying so, 20 December 2026).

### Changed (20 December 2026): Langer and Singer credited; "linearly stable" made exact

- On his answer “Ishizeki and Langer-Singer” (20 December 2026) to the priority brief he passed on, row W15 credits Langer and Singer (1985) in Theorem 4.1 for the stability of the bending modes of the once-covered circle, with a locator (Example 1 of their Section 2 and Theorem 3.2). Their paper was read in full; its DOI was followed on 20 December.
- Where no law of motion is given, “linearly stable” becomes “has positive second variation, modulo symmetries” in Remark 4.2 and the caption of the Lk = 2 window figure.
- Not changed: Michell's pages stay 181 to 183 (the scan read on 19 December shows page 184 beginning another article; the brief says 184). Ishizeki (arXiv:2610.02797) is to be cited at the circle Hessian once the test of its DOI has passed (doi.org was rate-limited on 20 December); He (2000) is held until read.

### Changed (19 December 2026): the multi-branch and obstruction sections become research annexes

- On his answer “Both, related work first” (19 December 2026), the audit is now Section 5 and the two sections that no main result depends on follow it as Sections 6 and 7, titled “Research Annex: …”, with the appendices after them in `paper/appendices.tex`. Section 1 says that Theorems 4.1 and 4.4 are the centre and the annexes are separate. No result changes; every cross-reference is by label.
- A draft related-work section, with the six works it would cite, their DOIs and what of each was read (abstract or record only), is in `docs/drafts/2026-12-19-related-work.md`. It is not in the paper or the bibliography; the author decides.

### Changed (19 December 2026): the review's amendments adopted, and four corrections

- On his answer “All three” (19 December 2026), rows A1, A2 and A3 of `registers/decisions.csv` are decided: the paper carries the static barrier of Theorem 4.4 with its new Appendix A path section, the bending test with self-repulsion of Theorem 4.1 with the second-variation appendix, Remark 4.2's repulsion paragraph, and the abstract and Section 1 wording. The numbers of the old barrier that the paper no longer prints are removed from `paper/values.json`. Table 2 now lists the proved barrier interval first and presents the cutoff and length-optimised estimates as weaker comparisons and the circular saddle as a numerical illustration, not as ΔF.
- From an independent comment he passed on: “spectral decoupling” becomes “block reduction of the second variation” (W12); Remark 4.2 says the fixed-modulus instability is at α_ex = 0 (W13); Proposition 4.3 states the holomorphic extension as an assumption and the audit's plain words exclude the quoted residuals and C_R from “can be worked out again” (W14). Row A4, open with the proposed wording as the default, writes out the Möbius integral in Definition 2.2.
- Not changed, and held: the chord–arc and homogeneous-Hessian normalisation points, the audit script's reproducibility claim (F15, F16), the related-work section, the new references and any move of Sections 5 and 6 into annexes.

### Added (19 December 2026): the abstract and Section 1 for the review's results, as an open choice (row A3)

- Row A3 of `registers/decisions.csv` holds, beside the signed-off abstract, a proposed second and third paragraph that state the proposed window, the repulsion threshold and the barrier interval, and the matching sentence of Section 1. Numbers come from `results/static_barrier.json`. It is true only if A1 and A2 are both adopted. The build default is the original. Not included: the review's rewrite of the audit paragraph and its Table 2 rows, which depend on the audit script (F15, F16).

### Added (19 December 2026): the review's bending test with self-repulsion, as an open choice (row A1)

- Row A1 of `registers/decisions.csv` holds, beside the original, the proposed second-variation part of Theorem 4.1 (the Michell test with the Möbius term h = πR_*α_ex/3, valid for every α_ex ≥ 0), the added paragraph of Remark 4.2 (the twice-wound window's upper edge rises with α_ex and disappears at α_ex ≥ 0.05671, from `results/static_barrier.json`), the matching proof and plain words, and the new Appendix A proving the second-variation formula. The build default is the original, so the paper does not change until the author decides. Not checked: the Sobolev and Möbius smoothness argument and the high-frequency step of the appendix. Left out as unverified: the λ = 20 benchmark sentence and the reference to Ishizeki 2026.

### Added (19 December 2026): the review's static barrier, as an open choice (row A2)

- Row A2 of `registers/decisions.csv` holds, beside the original, the proposed Theorem 4.4 of the review: for unwinding in three dimensions, 1.6419 < ΔF < 2.447613, with a proof by a Bogomol'nyi-type identity and an exact circular trial path in a new Appendix A. The build default is the original, so the paper does not change until the author decides. `filament/static_barrier.py` runs the review's exact certificate and writes `results/static_barrier.json`; every number the proposal prints is a `\pv` value. The analytic steps (that a field zero cannot be avoided, the Wirtinger step) are not covered by the checks. `check_figures` now also checks the all-proposed wording of open choices.

### Changed (19 December 2026): what the C of F_C stands for

- On his answer “Constrained.” (19 December 2026), row C6 of `registers/decisions.csv`, Definition 2.2 says that the subscript C stands for constrained: the loop may not cross itself and its arrow must lie flat across it, though the arrow may shrink to nothing. Nothing in the paper, its registers or the cited sources had expanded the letter; the abstract and Section 1 use “coupled” only as an adjective.

### Added (19 December 2026): the checks supplied with the technical review

- `proofs/review-2026-12-19/` keeps, as supplied, the four checks (two exact-integer verifications of the barrier's trial path, 12 symbolic identities and a Cartesian finite-difference Hessian comparison on 136 cases), the proposed amendments as a patch and as an amended paper, and the verification note. All four checks pass when run (Python 3.13, numpy 2.3.5, sympy 1.14.0). `tests/test_review_checks.py` runs them and shows that an altered path stops them. The paper is unchanged by this.

### Changed (19 December 2026): eleven wording fixes from the review of that day

- On his answer “The wording fixes, then the amended paper as well” (19 December 2026), after “agreed to assessment changes”, the paper carries the wordings of rows W1 to W11 of `registers/decisions.csv`, from the assessment in `docs/reviews/2026-12-19-review-assessment.md`: the plain words of Section 2 no longer call the linking number a number of every shape; those of Section 3 say that the limiting shape's energy cannot be higher than the energies settling towards it (they said it cannot drop); those of Section 4 no longer say “for a long time”, because F_C fixes no law of motion; the Schur complement is called a block reduction and Table 1's column the smallest eigenvalue of the reduced block; Remark 4.2 states α_ex = 0; Proposition 4.3 is a conditional estimate and unique modulo constant rotations; Theorem 4.4 defines the barrier as an infimum of suprema; Proposition 5.1 gives the total rotation as one continuous turn; the audit mentions the two descents; Section 1 defines “metastable”. No number or proof changes.

### Changed (19 December 2026): the new title, and “ORCID iD”

- The author chose a new title for the paper, “Topological Metastability and Variational Existence for a Framed Filament”, with no subtitle, in place of “Topological Metastability and Variational Existence for an Abelian–Higgs Framed Filament: A Reduced One-Field Model Related to Archematrix Mechanics” (row T1 of `registers/decisions.csv`). The title page, the running header and the PDF's title print it; the README, `CITATION.cff`, `CLAUDE.md`, the wiki and the draft of the key points name it.
- On his answer of the same day the title page prints “ORCID iD”, ORCID's own spelling, linked to his record.

### Changed (19 December 2026): the abstract in the third person

- The author signed off the abstract in the third person (“The redrafted abstract looks great - thanks”), row C5 of `registers/decisions.csv`: it opens “This paper formulates and analyses …” and says “The paper establishes …” and “it proves …” where it said “we”. The original wording is removed from the sources.

### Fixed (19 December 2026): a heading parted from its text, and the PDF built on the PC

- The heading of Section 4.3 stood alone at the foot of page 14. A subsection's heading now asks for eleven lines of room, up from eight, so that the heading and the opening lines of a theorem that follows it stay together.
- The build stops if a numbered heading is the last line of its page (`stranded_headings` in `filament/latex.py`, with `pdftotext` when present); a test makes it fail.
- `docs/local-pc.md` records that the PDF builds on the author's PC and gives the command.

### Changed (19 December 2026): the title page's date and ORCID link, and the abstract in the third person for the author's sign-off

- The title page printed 10 December 2026, the date of the text the author supplied, which `paper/manifest.json` had kept through every change since, and the PDF recorded the same day as its own. On his question of 19 December 2026 (“why is the date wrong?”) it prints 19 December 2026, and the dates the PDF records are taken from the date the title page prints. A new check, “date”, stops the build when that date is older than the newest change recorded here or answer recorded in `registers/decisions.csv`; a test makes it fail, and another holds the PDF's dates to the title page.
- On his question “why is the ORCID ID not hyperlinked?”, the ORCID iD on the title page links to his record.
- On his suggestion that the abstract start “This paper formulates and analyses …”, recorded as row C5 of `registers/decisions.csv`, the abstract has a proposed wording in the third person throughout. It waits on his sign-off, and the build keeps the abstract as it stands.

### Changed (19 December 2026): the two wordings signed off, Michell 1890 and Cirel'son 1980 cited

- The author signed off both wordings of 19 December 2026 as written (“Sign off all of them as written”): C2, in Remark 4.2 and the plain words of Section 4, says that the criteria of Theorem 4.1 do not say which shape replaces an unstable circle; C3 adds one sentence to Section 6.1 naming steadily turning shapes as open, with Wolgemuth 2000 in the references. Their original wordings are removed from the sources.
- On the author's decision of that day (“Yes, cite it beside Goriely 2006”, row C4), Theorem 4.1 cites Michell 1890, the original source of the Michell criterion, which has no DOI; its entry ends with a link to the scan it was read from, `\scan{...}`, in place of a DOI. The check “references” accepts such an entry only where `registers/references.csv` records the author's decision with that address, and a test makes it fail.
- Section 6.2 cites Cirel'son 1980 for the quantum value 2√2 of the CHSH combination, held since the author's answer of 16 December 2026 until a copy was read.
- `docs/local-pc.md` records that Perl is installed on the PC since 19 December 2026.

### Changed (19 December 2026): sources for named results, and two wordings for the author's sign-off

- On the author's message of 19 December 2026 (“identify all citation gaps - and add into our paper”), recorded as row C1 of `registers/decisions.csv`, five works are cited where the paper named a result or method without a source, each read before it was cited: Tuckerman and Barkley 1990 for the Eckhaus criterion and Goriely 2006 for the twisted-ring block of Theorem 4.1, O'Hara 1991 for the Möbius energy of Definition 2.2, Johansson 2017 (Arb) for the ball arithmetic of Proposition 4.5, and E, Ren and Vanden-Eijnden 2007 for the string method of Section 7. Their rows in `registers/references.csv` record how each DOI was resolved and what was read. The script of Proposition 4.5 cites Arb at its head. Eleven named results stay without a source until a copy can be read; `docs/reviews/2026-12-19-citation-gaps.md` lists them.
- Two wordings wait on the author's sign-off and are built with their original text: C2, which says in Remark 4.2 and in the plain words of Section 4 that the criteria of Theorem 4.1 do not say which shape replaces an unstable circle (from his question on Figure 6 of Goriely 2006), and C3, one sentence in Section 6.1 naming steadily turning shapes as an open question (from his answer “Add one sentence to Section 6.1”), with its entry Wolgemuth 2000.
- The check “references” drops the lines that mark a choice before it reads the entries, so that an entry inside a choice is checked like any other; a test shows it.
- `docs/reviews/2026-12-19-citation-gaps.md` records the gaps, the readings of Goriely 2006 and Michell 1890, the answer on Figure 6 and the research on spinning filaments and twisted cages. `docs/decisions-for-james.md`, the README and the wiki's page “Open decisions” record the questions left for him.

### Recorded (19 December 2026): a review of the pictures the author supplied

- `docs/reviews/2026-12-19-uploaded-pictures.md` reviews the sixteen pictures the author supplied on 19 December 2026 (infographics made with an AI image tool and photographs of a spinning ribbon toy) and his question whether spinning, twisted and caged strings might bear on unusual results at CERN, with the literature on rotating and twisted elastic filaments and on helical and overlapping colour strings at colliders. It finds no new result for the paper and no link to collider data that the paper could claim, and lists candidate sources for the criteria of Michell, Zajac and Eckhaus, which the paper names without citing. `docs/decisions-for-james.md`, the README and the wiki's page “Open decisions” record the one question it leaves for him. Nothing in the paper changes.

### Recorded (19 December 2026): the captions approved, and the facts for the AI statement

- The author approved the captions of all twenty-two figures, their pointers and the two narrowed sentences of Section 6 as they stand. With the captions settled, no figure or table needs a landscape page. He gave the facts for the generative-AI statement, and its draft follows them. `docs/decisions-for-james.md`, the README and the wiki's page “Open decisions” say so. Nothing in the paper changes.

### Changed (19 December 2026): Figure 13 on the path of Figure 12

- On the author's answer of 18 December 2026 (“All”), Figure 13 plots the energy along the path of steepest descent that Figure 12 draws, from the circle with Lk = 1 over the circular saddle to the circle with Lk = 0, with the two lower bounds and the saddle of Theorem 4.4. Its script stops if the two curves do not meet at the saddle, do not end at their circles, rise away from the saddle, or change winding other than once. Its caption and the sentence of Section 4.3 that points to it are rewritten to match and wait on his reading; the two values that named the old path's range of m are no longer used and are removed from `paper/values.json`.

### Changed (17 December 2026, night): the lettering of the figures
### Changed (18 December 2026): what a final check of the figures found

- A final check of the eighteen final pictures and of every page of the PDF, by four sub-sessions that looked and four that tried to refute what the first four found, confirmed the faults below, which are corrected, and the wordings and the older blemishes that `docs/decisions-for-james.md` lists. A second check, by four more sub-sessions, of the pictures made again and of the PDF built from them, confirmed each correction; it also found that Figure 10's note ran across the edge of the window and that Figure 15 drew the slice in the orange of v, both corrected below, and statements of these notes that were wrong or incomplete, which are corrected.
- `figures/studio.py` reads the picture under a leader every half point, so that its white begins and ends within half a point of the edges of what is dark; before, it was smoothed over four points, and on Figure 20's dials the white stopped up to two points short of the edges. A light gap of under two points keeps the white, and a dark stretch of under six points still keeps the colour of the words. Its test makes both fail.
- Figure 2: the name of the tangent T stands on the bare backdrop past the rim of the clear plate, since T stands out of the plate; it lay across the rim.
- Figure 18: the words at the gap stand to the left again, so that their leader comes down across the top of one disc to the double arrow and not along the seam where two discs touch.
- Figures 3, 9 and 11 print “arrow’s” with a typographic apostrophe.
- Figure 11's words under the ring inside the window, and the note on Figure 10, say “linearly stable”, as Section 4 does, where they said “stable”. Figure 10's note prints the window rounded to three places, and its script stops if the window printed is not inside the window computed. The note stands on two lines in the middle of the shaded window, above the curve; on one line it ran across the window's right edge.
- Figure 10: the margin of the Eckhaus criterion, the test of the arrow's size, is orange, and that of the Michell criterion, the test of bending, is blue, the colours of the arrows and of the ring in Figure 11.
- Figure 13: the legend says the lower bound is numerically minimised over L, the line of states is drawn over the levels, and no state is cut by the frame.
- Figure 15: the arrow v is orange, as in Figure 2, and the arrows R_*u and R_*w are black; the slice Σ and the energy along it are black, and the bound c‖x̂‖² grey and dashed, so that orange marks v alone; the titles of the three panels stand on one line; the leader of the angle meets its arc below the curve that crosses it; and panel (b) has a key, “darker: more energy”.
- The test of line endings also reads the shell scripts, `pytest.ini`, `.gitattributes` and `.gitignore`, so that it holds every text file of the repository but its tables (CSV), whose standard ends a row with a carriage return and a line feed.
- `docs/product-description.md` has a sixth reading for the author, A6: in a drawn figure whose shaded levels are drawn without their contour lines, words may stand across the pale levels, as the guard of `common.save` already allows; panel (b) of Figure 15 is lettered so.
- The README, `CLAUDE.md`, `docs/decisions-for-james.md` and the wiki's page “Open decisions” say what waits on the author now: the questions of the review of 16 December 2026 answered on 17 December, the six wordings of 18 December, six readings of the house style for figures, and clause F12.
- The eighteen rendered figures made again on the author's PC, on its graphics card, since the change to `figures/studio.py` touches them all; Figures 10, 13 and 15, which are drawn, made again in the cloud.

### Changed (17 to 18 December 2026, night): the lettering of the figures, and their final pictures made on the author's PC

- On the author's requests of 17 December 2026 about the drafts made on his PC, no words on a figure have an outline or glow behind them, words stand in clear space with thin leaders, and Figure 3's key says what it measures (“cost at each point: least … most”, “each loop has its own scale”) and stands under all five loops. `docs/product-description.md` records the rule as clause F12, with two readings, A4 and A5.
- `figures/studio.py` stops a rendered figure whose words lie over a model or within 1.5 points of one, seen in a mask of the models rendered with the same camera, unless the label names that model as their place (the clear plate of Figure 2, the dials of Figure 20); holds what an overlay letters to the same rules as a label; stops a figure whose words a leader or a line drawn by an overlay crosses; and draws a leader white where it crosses something dark. With `FILAMENT_DEVICE=GPU` it renders on a graphics card; the processor stays the default, and the record names the device. Its tests make each guard fail.
- `figures/common.py`: `save` stops a drawn figure whose words lie on, or within 1.5 points of, a line, curve, marker, arrow or line of a contour, or overlap other words (`require_clear_words`), with tests that make it fail.
- Words moved in Figures 1, 3, 6, 7, 10, 12, 15 and 18; Figures 2 and 20 name the models their words stand on; Figure 15's panel (b) keeps its shaded levels without their contour lines. Figures 10 and 15 drawn again.
- The eighteen rendered figures (1 to 9, 11, 12, 14 and 17 to 22) made at their final size on the author's PC, on its graphics card, by his rule of 17 December 2026; their records name the card. The PDF has 28 pages, one more than before, and Figures 3, 4, 10, 12 and 14 each print a page later.
- `figures/studio.py` leaves no path of the machine in a figure's Blender file. Blender keeps a path in a text field of fixed length and writes the whole field, so a shorter path set over a longer one left the end of the longer one behind, and the file browser of its start-up interface held the user's folder: the Blender files made before, in the cloud and then on the PC, kept such paths. The studio now fills those fields to the end and clears them before it saves, reads the file back and stops the figure if a path of the machine is left (`require_no_paths`), with a test that makes it fail; a test of the repository looks for such a path in every Blender file of `figures/`.
- The build writes its JSON, its LaTeX and the figures' SVGs with line feeds alone on every system, since on Windows Python's text mode adds a carriage return to each line; a test holds the repository's Python, JSON, LaTeX, SVG, Markdown, text and YAML files, and `CITATION.cff`, to that, outside the frozen source and the build.
- `.gitattributes` has every file checked out byte for byte, so that the recorded hashes hold on Windows.
- `docs/local-pc.md`, `docs/build-pipeline.md`, the README and the wiki's page “Working on the PC”: the graphics card, the new guards, and what the set-up of the PC found.

### Changed (17 December 2026, night): three wordings from the review of 16 December, on the author's answer

- On the author's answer of 17 December 2026 (“Apply all three”; rows R2 to R4 of `registers/decisions.csv`):
  - Every printed lower bound of Theorem 4.4, its proof, the abstract, the paragraph in plain words and Table 2 is rounded down: 0.919 is now 0.918, 1.407 is 1.406, 1.4067 is 1.4066, 3.9811 is 3.9810, 3.49322 is 3.49321, 3.98107 is 3.98106 and 1.40666 is 1.40665. `filament/values.py` has a format `floorN` whose guard stops the build if the printed text would stand above the value, with a test that makes it fail.
  - Remark 5.2 says that only the cube root of the full twist in B₃ comes from a rigid twist, since σ₁σ₂σ₁ exchanges two corners and fixes the third, and that a rigid twist of an N-strand cage gives N-ths of the full twist for every N; Proposition 5.1 says that Δ² generates the centre of B_N for N ≥ 3; Section 5's paragraph in plain words follows. The note of `proofs/obstructions/4-n3-charge/` that quoted the old remark says so.
  - Theorem 3.1 states coercivity on the constant-speed slice with γ(0) = 0, as its proof already fixes.

### Changed (17 December 2026, late evening): the project's instructions in place

- The author put the proposed instructions of the paper's Claude Project into the project word for word; `docs/project-instructions.md`, `CLAUDE.md`, the README, `docs/decisions-for-james.md` and the wiki's page “Open decisions” say so. Nothing in the paper, the results or the figures changes.

### Changed (17 December 2026, evening): the repository renamed, and the paper's project of its own

- The author renamed the repository JamesUsmar/The-Framed-Elastic-Filament-Mathematics. `CITATION.cff`, the README and the wiki's home page give the new name. The paper's title and its running header are unchanged.
- `docs/product-description.md`: the house style of *Principles of Archematrix Mechanics*, reviewed that day at the author's request, carried over clause by clause with where this paper stands, and two clauses for rendered figures: F10, Claude's proposal of how a rendered figure is made and kept, and F11, the author's rule that every render is made on his PC. The paper meets the house style in its settings, equations, figures and code; it has no page of key points, no declarations and no DOI yet, and nothing checks its preamble against the settings.
- `docs/project-instructions.md`: the proposed instructions of the paper's Claude Project, from those of the PAM project, with the house style.
- `docs/local-pc.md` and the wiki's page “Working on the PC”: the folder on the author's PC, its layout, the set-up of Blender there and how figures are rendered and sent back. `CLAUDE.md`, the README, `docs/build-pipeline.md` and the wiki's page “Building and checking” say that figures are rendered on the PC.
- `docs/decisions-for-james.md` and the wiki's page “Open decisions” list what the new project leaves to the author.
- Nothing in the paper, the results or the figures changes.

### Added (17 December 2026)

- On the author's request of 16 December 2026, eighteen figures that are photographs of three-dimensional models rendered with Blender's Python module: 1, the framed filament; 2, the normal plane and its frame; 3, the five costs of F_C; 4, the linking number; 5, twist and writhe; 6, four ways a minimising sequence could fail to settle; 7, the energy floors of three knot classes; 8, the circular equilibria with Lk = 0 to 3; 9, the moves and deformations of a circle; 11, the circle with Lk = 2 below, inside and above its window; 12, six states on a path of steepest descent through the phase slip; 14, the barrier of Theorem 4.4 as a landscape; 17, rigid twists of cages of two, three and four strands; 18, tangent discs; 19, two laws of motion; 20, the hypotheses of the CHSH bound; 21, worldsheets under an added action; 22, separate loops under one extension of F_C. Each has its own script, a picture 2000 pixels wide, the Blender file of its scene and a record of its inputs; its caption says whether it is a schematic or a plot of computed numbers, a sentence in the text points to it, and all but Figures 2 and 5 are also pointed to from the paragraphs in plain words. The captions, the lettering and the pointing sentences are proposed for the author's reading.
- `figures/studio.py`, the shared studio of the rendered figures, which stops a figure whose lettering leaves the picture or whose labels overlap; `figures/geometry.py`, the curves, frames and fields of the models; `requirements-render.txt`, Blender's module, which the build of the paper does not need; and their tests.
- `filament/barrier.py` computes the two curves of steepest descent from the circular saddle to the circles with Lk = 1 and Lk = 0, in the measure dR² + ∫|dψ|² dφ, into `results/barrier.json` for Figure 12; the results that were there are unchanged.
- `python -m filament figures --rendered` runs the rendered figures too, and `--only` the scripts whose names contain a given text.

### Changed (17 December 2026)

- On the author's answer of 17 December 2026 the frame of the chart is e1 = e2 × T, pointing to the circle's centre, in `filament/hessian.py`, `filament/minimality.py`, `proofs/local-minimality/` (run again; every guard passed), the sentence of Section 4.4 and panel (a) of Figure 15. Theorem 4.1 is printed as before and Lk is the usual linking number; a test holds the signs that Theorem 4.1 prints.
- Pagination and paragraphs, on the author's request of 16 December 2026: long paragraphs are split where a sentence ends, with no word changed, in the abstract, in Sections 1, 4, 5 and 7 and in the longer paragraphs in plain words; Section 6's four items are Sections 6.1 to 6.4; the preamble keeps a heading, a statement or a paragraph's first lines from standing alone at the foot of a page and lets more figures share a page.
- The figures are numbered by their place in the PDF. The four drawn ones are now Figures 10 (the window of Lk = 2), 13 (the phase-slip path), 15 (the schematic of Proposition 4.5) and 16 (the coercivity by Fourier mode), and their files are renamed with them; their pictures are unchanged.
- Corollary 3.2 and Remark 5.2 have labels, so that captions can refer to them; nothing printed changes.
- `figures/common.py`: the SVG of a drawn figure no longer changes from run to run, and a figure that asks for a result file that does not exist stops.
- The account of the circular path in `filament/barrier.py` no longer calls its states the least energy with ψ(0) held, and neither does the caption of Figure 13, whose words are Claude's: it says how the states are found, that its path is not that of Figure 12, and that E±1 is the energy of the circles with Lk = ±1, and its legend prints the two lower bounds rounded down. Three other questions from the review the author supplied on 16 December 2026 wait on him (`docs/decisions-for-james.md`).
- After a final check of the branch by two more sub-sessions, one reading every caption against the text and one every page: the caption of Figure 21 keeps the statuses of Section 6.3; the captions of Figures 6, 8 and 22 say what their pictures show; sentences of the main text point to Figures 10 and 13; Figure 15 stands next to its first mention; the pointer in Section 3's plain words names the four failures of Figure 6; and two sentences of Section 6's plain words, on small wobbles of the round loops and on special relativity, are narrowed to what the section states.
- Layout: Figure 13's legend sits under its axes, so that no line is hidden; four labels of Figure 15 and the integral signs of Figure 3, now written ∫_γ as in equation (4), no longer touch a line; the PDF's bookmarks print the mathematics of four headings; the References have a line in the contents and a bookmark; the PDF names its title and author; and a count in Table 2 keeps its word on one line.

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
