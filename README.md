# The Framed Elastic Filament Mathematics

The paper *Topological Metastability and Variational Existence for a Framed Filament* by James Alexander Usmar (ORCID 0009-0001-2491-1066), and the Python build that produces its LaTeX, its PDF and its figures. Every number the paper prints is declared in `params/` or computed into `results/` and placed by the build; nothing numerical is typed into the LaTeX.

The paper is a companion to *Principles of Archematrix Mechanics* ([JamesUsmar/Principles-of-Archematrix-Mechanics](https://github.com/JamesUsmar/Principles-of-Archematrix-Mechanics)). It studies one reduced model: a closed elastic filament in ℝ³ carrying a single section of its normal bundle, scored by the functional F_C. It proves existence of minimisers in every knot class, gives the circular equilibria and their Eckhaus and Michell stability criteria in closed form, and bounds the energy barrier between linking sectors. It drops PAM's caging and routing fields, its hard thickness and its burdens, and it does not change PAM's manuscript.

## Where the work is done

This repository, JamesUsmar/The-Framed-Elastic-Filament-Mathematics, holds everything that can be built and goes into GitHub, and is the source of truth. The author's PC holds the temporary working files, the intermediate products and the releases, in the folder that [`docs/local-pc.md`](docs/local-pc.md) describes, and every Blender render of a figure is made there; a cloud session renders none. The paper has a Claude Project of its own, whose instructions are copied in [`docs/project-instructions.md`](docs/project-instructions.md). Its house style, clause by clause with where the paper stands, is [`docs/product-description.md`](docs/product-description.md).

## Status

The paper is at version 1.0.0, dated 29 December 2026, its first named version; the author chose to release it that day, with two corrections, to the statement on data and code (C7) and to the link of one reference (C8) ([`docs/releases/v1.0.0/`](docs/releases/v1.0.0/)). No wording recorded in the register waits on the author (see [Decisions](#decisions)); the build manifest lists none as open. Of the four questions raised by a review he supplied on 16 December 2026, three were answered on 17 December and the fourth on 18 December, when Figure 13 was replotted on the path of Figure 12; the captions of the figures were approved on 19 December; six more wordings, set out by a final check of the figures on 18 December 2026, were decided on 22 December with the Möbius integral of Definition 2.2 ([`docs/reviews/2026-12-22-open-wordings/`](docs/reviews/2026-12-22-open-wordings/)); a review of pictures he supplied on 19 December 2026 ([`docs/reviews/2026-12-19-uploaded-pictures.md`](docs/reviews/2026-12-19-uploaded-pictures.md)) led to one new sentence for Section 6.1, which he signed off; and sources for results the paper named without one were read and cited that day ([`docs/reviews/2026-12-19-citation-gaps.md`](docs/reviews/2026-12-19-citation-gaps.md)). On 20 December 2026 he signed off the page of key points and précis and the Declarations, which the paper now prints on page 2 and before the References. [`docs/decisions-for-james.md`](docs/decisions-for-james.md) sets them all out. The paper's DOI is [10.5281/zenodo.25478423](https://doi.org/10.5281/zenodo.25478423), the Zenodo DOI that always points to its latest version, given by the author on 21 December 2026. It has resolved since 29 December 2026, when the [Zenodo record](https://zenodo.org/records/25478424) was published; version 1.0.0 has its own DOI there, 10.5281/zenodo.25478424. The title page, `CITATION.cff` and `paper/manifest.json` carry it.

## Building

```
pip install -r requirements.txt
# LaTeX, poppler and the lettering of the figures (Ubuntu):
sudo apt-get install latexmk lmodern texlive-latex-base texlive-latex-recommended texlive-latex-extra \
  texlive-fonts-recommended texlive-lang-english poppler-utils fonts-urw-base35

python -m filament results          # write results/ from params/   (--check recomputes and compares)
python -m filament figures          # run the script of each drawn figure
python -m filament check            # the thirteen checks, no LaTeX needed
python -m filament build            # the checks, then build/abelian-higgs-framed-filament.tex and .pdf
python -m filament decisions        # the open decisions and the option the build uses for each
python -m pytest                    # the tests; the PDF test is skipped without LaTeX, the studio's without Blender, the page's layout without Node and Playwright
```

Most figures are photographs of three-dimensional models, rendered with Blender's Python module. The build of the paper does not need it: their pictures are kept in `figures/`, and the check “figures” says when one is out of date. They are made again on the author's PC, as [`docs/local-pc.md`](docs/local-pc.md) says, with:

```
pip install -r requirements-render.txt          # Blender as a Python module (bpy), which needs Python 3.13
python -m filament figures --rendered           # every figure, the rendered ones too: minutes each, on the processor
FILAMENT_DEVICE=GPU python -m filament figures --rendered   # the same on a graphics card, much quicker
python -m filament figures --only fig08         # the scripts whose names contain fig08
FILAMENT_RENDER=draft python figures/fig08_circular_equilibria.py   # a quick small draft, in build/drafts/
```

## Layout

| Folder | What it holds |
| --- | --- |
| `paper/` | The LaTeX sources, one file per section; `manifest.json` (order, version, date, DOI); `values.json`, the registry of every printed number |
| `params/` | `model.json`, the author's parameter record; `quoted.json`, numbers quoted from the author's own audit script, which is not in this repository |
| `results/` | The computed numbers, with `MANIFEST.json` recording the hash of each file and of the parameters they came from |
| `filament/` | The build: `circle.py` (closed forms of Theorem 4.1), `hessian.py` (Table 1), `barrier.py` (Theorem 4.4, and the path of steepest descent from its saddle), `minimality.py` (Proposition 4.5), `results.py`, `values.py`, `assemble.py`, `checks.py`, `latex.py`, `params.py`, `paths.py` |
| `figures/` | One script per figure, `figNN_topic.py`, numbered as the PDF prints it. A drawn figure writes PNG for the PDF, SVG for web pages and a JSON record of the hashes of its inputs; a figure rendered with Blender writes a JPEG for the PDF, the Blender file `.blend` that holds its scene, and the record. `common.py` holds the lettering and the guards, `geometry.py` the curves and frames of the models, `studio.py` the shared studio of the rendered figures |
| `registers/` | `references.csv` (every cited work, its DOI and the record of its resolution); `decisions.csv` (the open choices) |
| `source/2026-12-10/` | The text of 10 December 2026 with the 47 edits proposed after review (`changes.md`, `edits.json`), frozen and checked by hash |
| `docs/` | `decisions-for-james.md`, `build-pipeline.md`, `ai-involvement.md`, `product-description.md` (the house style), `project-instructions.md` (the instructions of the Claude Project), `local-pc.md` (the folder on the author's PC and rendering there), `reviews/` (reviews of material the author supplies), `releases/` (the notes and checks prepared for a release), and the wiki's pages in `docs/wiki/` |
| `proofs/` | `local-minimality/`: the computer-assisted part of the proof of Proposition 4.5 (exact second variation in sympy, positivity in ball arithmetic), its log `run.txt` and the full argument `proof.md` |
| `proofs/review-2026-12-19/` | The four checks and the proposed amendments supplied with the technical review of 19 December 2026, kept as supplied, with `tests/test_review_checks.py`; its results are in the paper as Theorems 4.1 and 4.4 and their appendices (`README.md` there) |
| `proofs/obstructions/` | The attempt of 14 December 2026 on the four obstructions of Section 6: a note, scripts and an independent verification for each, with the wordings proposed then; Section 6 of the paper has carried them, tightened after a further check, since the author's answer of 15 December 2026 (`README.md` there) |
| `explorations/` | Numerical explorations that the build does not run: `buckled_shapes.py`, the shapes that the circles of Theorem 4.1 give way to (with `filament/buckled.py`, which needs JAX, `requirements-explore.txt`), which Remark 4.2 names, and its results; `render_buckled_shapes.py`, which photographs those shapes in Blender; `model_buckled_loop.py`, a smooth Blender model of the loop of Figure 12 to turn and look at; the record is `docs/reviews/2026-12-20-buckled-shapes.md` |
| `site/` | The sources of the explainer site, published at <https://jamesusmar.github.io/The-Framed-Elastic-Filament-Mathematics/> from the branch `gh-pages`, which holds the built page with both films and nothing else: the page, its style and scripts, its stored shapes (`models.json`, which `python -m filament.models` makes where Blender's module is installed), and three.js under its own licence in `vendor/`. `python -m filament.website` computes its shapes, places its numbers and writes `build/site/`. The two films are kept out of `main` for their size: put them in `site/media/` from the folder `media/` of `gh-pages` before building, or the page has no film (`site/media/films.json` holds their hashes) |
| `film/` | The film: `shots.py` gives its ten shots, built from the paper's results, and `render.py` turns them into the Blender files of `scenes/` and renders them, on the author's PC; `narration.json` holds the words of both readings, which `narration.py` times and `finish.py` has spoken; `letter.py` letters the shots and joins the two films. `shot08_closing.py` is the first shot made |
| `tests/` | The tests, run before every pull request |

## Decisions

Six wordings were set out for the author at first. He answered four on 14 December 2026 (F1, F10, F24 and F19). The other two, F15 and F16, were to be read from his audit script; on 21 December 2026 he settled both without it, adopting the proposed readings. He answered three more, from the review of 16 December 2026, on 17 December (R2 to R4). On 19 December he asked for the paper's citation gaps to be filled (C1), signed off the two wordings that followed (C2 and C3), and chose to cite Michell 1890, which has no DOI, by a link to its scan (C4); that day he also suggested that the abstract speak of the paper in the third person, and signed off the wording that followed (C5), and chose a new title, “Topological Metastability and Variational Existence for a Framed Filament” (T1). They are set out, with the text before and after, in [`docs/decisions-for-james.md`](docs/decisions-for-james.md), and recorded in [`registers/decisions.csv`](registers/decisions.csv). The six wordings that a final check of the figures set out on 18 December 2026, one more found on 22 December and the Möbius integral of Definition 2.2 (A4) were shown to him side by side on 22 December, and he chose “All eight as proposed, with strand” (W16 to W22 and A4); Figures 11 and 23 were rendered again on his PC that day with their new lettering.

| Item | What it decides | Status |
| --- | --- | --- |
| F1 | The title: “Variational Existence … A Reduced One-Field Model” (replaced by T1) | decided |
| F10 | r = \|v\| as the inversion degree of freedom is called a modelling choice | decided |
| F24 | Section 6: the theorems “settle existence, the stability of circular states and a lower bound on the energy barrier between them” | decided |
| F15 | The norm of Proposition 4.3 uses halved Fourier coefficients | decided |
| F16 | E is F_ring with the phase minimised out | decided |
| F19 | Theorem 4.4 calls the circles at λ = 20 strict local minimisers, by the computer-assisted Proposition 4.5 | decided |
| R2 | Every printed lower bound is rounded down, so that each inequality says no more than was proved | decided |
| R3 | Remark 5.2: only the cube root of the full twist in B₃ comes from a rigid twist; Proposition 5.1: Δ² generates the centre of B_N for N ≥ 3 | decided |
| R4 | Theorem 3.1 states coercivity on the constant-speed slice with γ(0) = 0 | decided |
| C1 | Five sources cited for results and methods the paper named without one | decided |
| C2 | Remark 4.2 and Section 4's plain words: the criteria do not say which shape replaces an unstable circle | decided |
| C3 | One sentence in Section 6.1 naming steadily turning shapes as open | decided |
| C4 | Theorem 4.1 cites Michell 1890, which has no DOI, by a link to its scan | decided |
| C5 | The abstract speaks of the paper in the third person (“This paper formulates and analyses …”) in place of “we” | decided |
| T1 | The title: “Topological Metastability and Variational Existence for a Framed Filament”, with no subtitle | decided |
| W16–W22 | Captions of Figures 11, 17 and 20; “strand” on Figure 23; “Towards” in Section 7's title; the Lk = 2 window rounded inwards and “positive second variation” in Tables 1 and 2 and on Figures 10 and 11 | decided |
| A4 | Definition 2.2 writes the Möbius energy out as the full ordered double integral | decided |
| C7 | The statement on data and code says that the residuals and the constants C_R are quoted from a script that is not in the repository | decided |
| C8 | The entry for Ishizeki's preprint links its DOI | decided |

## Evidence and claim discipline

The paper follows the rules of its companion: no theorem language without a proof object, standard physics terms only as target language, nothing called derived or predicted that the mathematics does not give, and a reduced benchmark never presented as empirical evidence. Each cited work has a DOI recorded as resolving at doi.org (`registers/references.csv`). The eight works added on 19 December 2026 were read by Claude before they were cited, and one of them, Michell 1890, has no DOI and links its scan by the author's decision; the claims the older entries are cited for have not been checked against the sources for this paper; and no person has checked either. The register says so row by row. The derivation of the bound M(ρ_c) in Proposition 4.3 is not supplied, and the proposition says that its conclusions rest on it.

The review that led to the edits of 10 December 2026 is kept in the companion repository, which is private, so that the link opens only for the author, at [`review/2026-12-10-abelian-higgs-filament-paper/`](https://github.com/JamesUsmar/Principles-of-Archematrix-Mechanics/tree/main/review/2026-12-10-abelian-higgs-filament-paper) (pull requests 71 and 74 there). It was written by Claude at the author's request; it is not peer review.

## GitHub Actions

Actions are kept to a minimum. `build.yml` runs the tests and the build only when started by hand or when a release tag `v*` is pushed; `wiki.yml` copies `docs/wiki/` into the GitHub wiki when started by hand, once the wiki's first page has been made on the website.

## Licence and citation

- **The paper**, as its PDF and its LaTeX, with the pictures of its figures: [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/) (`LICENSE-paper`).
- **The code** (the package `filament/`, the scripts of the figures and proofs, and the tests): MIT (`LICENSE`).

The author chose both on 20 December 2026. `CITATION.cff` gives the citation, with the DOI 10.5281/zenodo.25478423.
