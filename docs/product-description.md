# The Product: description

What the Product must be, clause by clause, and whether the paper meets each clause today. The Product is the paper's PDF, its LaTeX and every figure. The repository also holds an explainer site with two films (`site/`, `film/`); these clauses were written for the paper, and the site has not been measured against them.

The rules are James's. On 4 December 2026 he set a house style, and rules on equations, figures and code, for *Principles of Archematrix Mechanics* (PAM), whose description of its Product, `docs/product-description.md` of JamesUsmar/Principles-of-Archematrix-Mechanics, gives every value and the line of the reference it was read on. The reference is his manuscript *Simulating Multisystem Flares Across Neuroimmune, Autonomic and Connective-Tissue Phenotypes: A Computational Scaffold for Future Digital-Twin Development*, as released in v1.3.1 of JamesUsmar/Simulating-Multisystem-Flares-with-Connective-Tissue-Phenotypes (commit `8e9a91d`). On 17 December 2026, when he made this paper a project of its own, he asked for that house style to be reviewed and added to the new project's directions. This file carries it over: the clauses keep PAM's names and values, and each says where the paper stands. Clauses F10 to F12 are new. F11 and F12 are his rules of 17 December 2026; F10, and the readings marked “reading” or “addition”, are Claude's proposals until he says otherwise (section 7).

The statuses were read on 17 December 2026 at commit `882c87e`, from the sources and from the PDF built from them, 27 pages; those of H2 and F10 to F12 again on 18 December 2026, when the lettering of the figures had been changed and their final pictures made again on James's PC, from the PDF then built, 28 pages. They mean what PAM's mean:

- **Met** means the paper meets the clause and a check of the build or a test, named beside it, would fail if it stopped.
- **Met, not held** means it is met today and nothing would notice if it stopped being.
- **Met in part** says what is missing.
- **Not met** says what is missing.
- **Nothing to judge** means the paper has nothing yet to which the clause applies.

## 1. What the Product is, and its standing rules

**P1. The Product.** The PDF, the LaTeX and every figure, graphic, infographic and animation, all built from Python; the scripts are individual, except those that assemble the products. James's instructions for the Project. Met: `python -m filament build` makes the LaTeX and the PDF, and each figure has its own script.

**P2. No history.** The Product carries no drafting and no history of its own development, and no comment of that kind in its sources. Met: the check “product” and `test_drafting_word_is_caught`.

**P3. References are links.** Every in-line citation is a link to its entry, and every entry ends with a link to its DOI at doi.org whose resolution was tested and recorded in `registers/references.csv`. A reference shown on a figure links its DOI directly, because a figure may stand alone. Met for the text: the check “references” and `test_reference_register_rows_have_a_resolution_record`. One work has no DOI, Michell 1890; by the author's decision of 19 December 2026 its entry ends with a link to the scan it was read from, and the check accepts that only with the decision recorded in the register. Nothing to judge for figures: no picture names a cited work (the lettering of all twenty-two was read on 17 December 2026); the scripts that draw on cited work say so at their heads (C3).

**P4. In plain words.** Every section ends with a paragraph for a reader of 14 or 15, on a subtle coloured background, which claims no more than the section; a long or complex section may have more. Met: the check “plain words”. The paper has nine such paragraphs, and eight of them point to a figure.

**P5. The rendered PDF is reviewed.** After a build the PDF is looked at: page formatting, fonts, figure positions and formulae. The log reports no overfull and no underfull box. Met for what the build can judge: `filament/latex.py` stops the build on a bad box, an undefined reference or a font that is not embedded, and `test_pdf_builds_cleanly` runs it. Ink in a margin, which the log does not report, is found only by looking at the pages, which is done at each build and said in the pull request.

## 2. House style: fonts, spacing and pagination

The values are PAM's (H1). Nothing in this repository checks the preamble against them, so the settings it makes are met and not held; the few clauses that the build does hold name what holds them. A check like PAM's “house style” (`pam/house_style.py`), which would stop the build when the preamble drops a setting, is proposed in section 6.

| Clause | The house style | The paper |
|---|---|---|
| **H1. The reference** | The Flares manuscript at release v1.3.1, commit `8e9a91d` (PAM's reading R2) | Followed through PAM's values |
| **H2. Paper** | A4, upright | Met, not held: 28 pages, all upright A4 |
| **H3. Margins** | 2.2 cm on all four sides | Met, not held: `geometry` with `margin=2.2cm` |
| **H4. Text face** | Helvetica by `helvet`, at its natural size, as the default family | Met, not held: `helvet` without `scaled`, `\familydefault` set to the sans-serif family |
| **H5. Type size** | 10 pt: `article` with no size option, and `fix-cm` | Met, not held |
| **H6. Encoding and hyphenation** | T1; British hyphenation by `babel` | Met, not held |
| **H7. Mathematics** | Computer Modern, with `amsmath` and `amssymb` | Met, not held |
| **H8. Monospaced text** | Latin Modern Mono (PAM's reading R6) | Met, not held: `\ttdefault` is `lmtt` |
| **H9. Outline fonts** | Every font embedded, none a bitmap | Met for embedding, by the guard of `filament/latex.py`; none is a bitmap (all 28 fonts are Type 1, read with `pdffonts` on 17 December 2026), which nothing holds |
| **H10. Line spacing** | A stretch of 1.2 | Met, not held |
| **H11. Paragraphs** | No indent; 0.55 em between paragraphs | Met, not held |
| **H12. Justification** | Justified, emergency stretch 2 em, no `microtype` | Met, not held |
| **H13. Lists** | `leftmargin=*`; 0.25 em above and below, 0.15 em between items | Met, not held |
| **H14. Tables** | `booktabs` rules; rows at 1.18 with 1.2 pt of extra height; column padding 4 pt (PAM's reading R15) | Met, not held |
| **H15. Captions** | Small type, the label in bold | Met, not held |
| **H16. Links** | No colour and no box | Met, not held: every link is black and none is boxed |
| **H17. Title page** | A page of its own with no header or footer, counted as page 1: title, author, affiliation, correspondence and ORCID, DOI and date, then the abstract | Met: the title page prints the DOI James gave on 21 December 2026, 10.5281/zenodo.25478423, from `paper/manifest.json`, as a link to doi.org, where it has resolved since 29 December 2026. The ORCID iD links to his record. The date is held by the check “date”, which stops the build when it is older than the newest change, and the PDF records the same date as its own |
| **H18. Running header** | At the left over a rule of 0.4 pt, head height 14 pt; the words are the paper's own (PAM's reading R4) | Met, not held: the paper's title at the left and the author at the right |
| **H19. Footer** | “Page N of M”, centred, under a rule of 1 pt, on every page after the title page | Met, not held |
| **H20. Contents** | On pages of their own, at a stretch of 1.05 with no space between paragraphs | Met in part, not held: the contents stand on a page of their own, at the text's stretch of 1.2 |
| **H21. New pages** | The declarations start a new page, and so do the references | Met. The Declarations start a new page before the references, and the contents list them; `tests/test_front_matter.py` holds that and holds their six statements (competing interests, funding, data and code, ethics, the generative-AI statement, the licence) to the words James signed off on 20 December 2026, with the statement on data and code as corrected on 29 December 2026 (`docs/releases/v1.0.0/decision.md`) (`docs/reviews/2026-12-20-key-points/`). The references start a new page, which nothing holds |
| **H22. References** | Listed in the contents; no entry split across two pages | Met, not held: the contents list them, and `\interlinepenalty` keeps each entry whole |
| **H23. Landscape pages** | A figure or table too wide for the upright page goes on a landscape page built at 297 mm by 210 mm, with no rotation | Nothing to judge: no page needs one |
| **H24. Floats** | A float stays in its section; a page of floats is centred | Met: the check “figures” requires `[!htbp]` and a `\FloatBarrier` before the next heading; the preamble centres a page of floats |
| **H25. A long table** | Repeats its heading on each page and says it is continued | Nothing to judge: both tables fit on one page |
| **H26. Key points and précis** | After the title page, a page of key points and a précis for general readers, whose words James signs off before they go in | Met, held: page 2 prints the ten key points and the three paragraphs of the précis that James signed off on 20 December 2026, set at a line spacing of 1.0, as PAM sets its précis, so that they fit on the page. `tests/test_front_matter.py` compares the page, in the LaTeX and in the PDF, with the record of his sign-off (`docs/reviews/2026-12-20-key-points/signed_off.md`) |

## 3. Equations

**E1. Every displayed equation is numbered.** One equation, one number; a formula inside a sentence or a table cell is not a displayed equation (PAM's reading R9). Met: the check “equations”.

**E2. One sequence.** The numbers run in one sequence through the paper, in parentheses at the right. Met, not held: the preamble numbers equations in one sequence.

**E3. An equation is cited by its label.** Through `\eqref`, never by a typed number. Met: the check “equations”.

## 4. Figures

The paper has twenty-three figures, in six of its seven sections: nineteen are photographs of three-dimensional models rendered with Blender, and four are drawn with matplotlib. The check “figures” of `python -m filament check` holds, for each figure the paper includes, that it is drawn by its own script, numbered as its file is named, up to date with its inputs, placed as the rules ask, with a caption that says its kind and a sentence that points to it.

**F1. Made by Python.** Every illustration, graphic and infographic is generated from Python code; none is drawn by hand, taken from elsewhere or made by a generative image tool. James's rule. Met: the eighteen rendered figures are made by their scripts through Blender's Python module, `bpy`, and the four drawn ones by matplotlib.

**F2. One script, one figure.** Each figure has its own script, which runs on its own; the scripts that assemble the products call them. A shared module may hold what the figures have in common and draws no figure itself (PAM's reading R10). Here three modules are shared: `figures/common.py`, the lettering and the guards; `figures/geometry.py`, the curves and frames of the models; and `figures/studio.py`, the stage, lights, materials, mesh builders, camera and lettering of the rendered figures, which holds no model of its own (reading). Met: `test_every_figure_has_its_three_files`.

**F3. The file name.** `figures/figNN_topic.py`, where `NN` is the number the PDF prints, in two digits, and `topic` is taken from the part of the paper the figure serves; the files are renamed when a number changes (PAM's reading R10). Met: the check “figures” and `test_figure_numbers_are_used_once`.

**F4. Used reasonably often.** Graphics are used reasonably often to explain complex and abstract ideas, in the mathematical sections and in the paragraphs in plain words alike. Met in part: six of the seven sections have figures, and eight of the nine paragraphs in plain words point to one; Section 7, the numerical audit, has none. Whether that is reasonably often is James's to say. No register of figures by section is kept (PAM's reading R12).

**F5. A figure claims no more than the text.** A figure shows what the text states, at the status the text gives it, and its caption says whether it is a schematic or a plot of computed numbers. Met for the kind: the check “figures” requires the caption to begin with one of the two. That a figure claims no more than its text is judged by reading: James approved the twenty-two captions of that day on 19 December 2026, and later answers cover the caption of the added Figure 12 and the captions changed since.

**F6. Numbers come from the build.** A number a figure plots or prints is read from `params/` or `results/`, or computed by the script from the paper's own formula under a guard; none is typed in. Met: each script's guards, and each figure's record, which hashes the files it was drawn from so that the check “figures” reports it out of date when one changes.

**F7. Lettering.** In Nimbus Sans, the sans-serif face of the text, and no smaller at the printed size than a caption. Met: `figures/common.py` stops a script on a machine without the face. In a rendered figure the lettering is laid over the picture by matplotlib, not modelled in the scene (F10).

**F8. Formats.** PNG for the PDF and the LaTeX, SVG for web pages. Met for the four drawn figures, which write both. A rendered figure writes a JPEG instead, and no SVG (F10).

**F9. Sources.** Where anything a figure shows is based on, or explains, something that is cited, the figure carries the reference as a link to its DOI (P3) and its script cites it (C3). Met as P3 and C3 say: no picture names a cited work, and the scripts that draw on cited work give the entry and its DOI.

**F10. Rendered figures (addition, 17 December 2026).** A figure that shows a three-dimensional model may be photographed with Blender, by its own script through `bpy`. It writes `figNN_topic.jpg` for the PDF and the LaTeX, because a photograph saved as PNG is several times larger with no visible gain; `figNN_topic.blend`, the scene as it was photographed, self-contained, with every material procedural and no path of the machine that made it; and `figNN_topic.json`, the record of its inputs and of the render. A photograph has no vector form, so no SVG is made. The final picture is 2000 pixels wide, about 300 pixels to the inch at the full width of the text, path traced by Cycles with 256 samples, as `figures/studio.py` sets them, on the processor or, with `FILAMENT_DEVICE=GPU`, on a graphics card; the record names which. The lettering is laid over the picture in Nimbus Sans (F7), clear of the models (F12). Met: the check “figures”, `test_every_figure_has_its_three_files`, `test_no_stray_blender_backup_is_kept` and `test_no_blender_file_keeps_a_path_of_a_machine`; and `figures/studio.py` reads each Blender file back after saving it and stops the figure if the file keeps a path of the machine (`require_no_paths`, made to fail in `tests/test_studio.py`); the picture is written before that check, so a figure it stops keeps its new picture and loses its Blender file, which `test_every_figure_has_its_three_files` reports. The `.blend` files open in the version of Blender that `requirements-render.txt` names, or a later one.

**F11. Where figures are rendered (James's rule of 17 December 2026).** Every Blender render of a figure, draft or final, is made with Blender on James's PC (“Use Blender on the local PC for ALL rendering (re)work”), in a Remote Control session started in the project's folder there; `docs/local-pc.md` says how. A cloud session writes and checks the scripts and the paper and renders no figure. The tests of the studio, which make tiny test scenes and no picture of the paper, run wherever the tests run (reading). Met, not held: the eighteen pictures now in `figures/` were rendered on James's PC, on its graphics card, and each record names the card; nothing in the build would stop a picture rendered elsewhere.

**F12. Clear lettering (James's rule of 17 December 2026).** Words on a figure have no outline, glow or halo behind them (of the white glow on the drafts: “doesn't look professional”). They stand in clear space beside what they name, joined to it where needed by a thin leader, so that they read clearly with nothing behind them (“deconflict writing with the graphic, so that the writing is clearly readable”); and a key says what it measures (he asked what “less” and “more” meant on Figure 3). In a drawn figure no words lie on, or within 1.5 points of, a line, curve, marker, arrow or line of a contour, and no two pieces of words overlap; a pale flat fill may lie under them, and the pale levels of a contour drawn without its lines count as such (reading A6) (`common.require_clear_words`, which `common.save` calls). In a rendered figure no words lie over a model or within 1.5 points of one, which the studio sees in a mask of the models rendered with the same camera; no line drawn over the picture (a leader, the dot at its end, or a rule, hook, arrow or frame of an overlay) crosses any words; and a leader is drawn white where it crosses something dark, so that it shows. A label may name the models it is meant to stand on, as the names of the vectors stand on the clear plate of Figure 2 and the numbers on the dials of Figure 20 (reading A4). Met: the four drawn figures meet it, held by the guard in `common.save`, whose tests in `tests/test_common.py` make it fail, and by the check “figures”, which reports a figure whose script or `common.py` has changed since it was drawn; the eighteen rendered figures meet it in their final pictures, made again on James's PC on 18 December 2026, and the guards of `figures/studio.py`, made to fail in `tests/test_studio.py`, stop any that does not. Whether a key says what it measures is judged by reading: Figure 3's reads “cost at each point: least … most” and “each loop has its own scale”.

## 5. Code

**C1. Well documented.** Every module and script opens with what it is for, what it reads and writes and how it is run, and for a figure which figure and which part of the paper it serves; every function and class says what it does; a comment gives a reason the code cannot show. Met: `test_every_module_function_and_class_is_documented`.

**C2. RegGuards.** A RegGuard is a check that stops a script, with a message and without output, when something it relies on is missing, stale, unsourced or changed, and a test shows that it can fail. Met: the thirteen checks run before every compile, and the tests feed them faults (`tests/test_paper.py`); the figures' guards are made to fail in `tests/test_common.py` and `tests/test_studio.py`.

**C3. Sources are cited.** Where anything shown is based on, or explains, something cited, the code cites it where it is used: the entry, its DOI and the part drawn on. Met, not held: the scripts of Figures 4 and 17, for example, cite the works of Section 2 and of Proposition 5.1 by entry and DOI. Nothing stops a script from citing a work the register does not list, as PAM's `figures/common.py` does.

## 6. What the paper does not yet meet, and what would hold it

The paper meets the house style in its settings, its equations, its figures and its code, and since 20 December 2026 it has the page of key points and précis (H26) and the Declarations (H21), in the words James signed off. Since 21 December 2026 the title page also prints the DOI James gave (H17). One thing is missing:

1. **A check of the house style.** Nothing holds the settings of section 2. A check like PAM's would stop the build when the preamble drops one, and a test would show that it fails. This is build work, which Claude can do without asking.

One smaller setting differs from PAM's and can be brought into line with that check: the contents at a stretch of 1.05 with no space between paragraphs (H20).

## 7. Readings and additions

These are Claude's proposals of 17 December 2026, for James's reading. PAM's readings R1 to R18, which he settled on 4, 5 and 7 December 2026, carry over where they apply: R2, R4, R6, R9, R10, R12 and R15 above.

| | What was taken | Why |
|---|---|---|
| A1 | F10: a rendered figure is a JPEG with its `.blend` file and no SVG | A photograph saved as PNG is several times larger, and has no vector form. The `.blend` file lets anyone open the scene as it was photographed |
| A2 | F2: `figures/studio.py` and `figures/geometry.py` are shared modules that hold no figure of their own | Nineteen scripts share one stage, one set of lights and materials, and the same curves; keeping them in one place keeps the pictures alike and each script about its own model |
| A3 | F11: the tests of the studio may run where the tests run | They render a few pixels of a test scene to show the guards work; they make no picture of the paper |
| A4 | F12: words may stand on a model that is made to carry them, when their label names it | The names of the vectors of Figure 2 are read on the clear plate that holds them, and the numbers of Figure 21's dials on the dial faces, as numbers stand on a real dial; everywhere else words stand on bare backdrop |
| A5 | F12: words keep 1.5 points of clear space from a model and from the lines of a drawn figure; a line drawn over a rendered picture, such as a leader or a hook of Figure 21's gauge, may come up to words but not cross them | A leader or a hook is there to lead the eye to its words, so it may come close to them; a model or a curve of a plot is not |
| A6 | F12: in a drawn figure whose shaded levels are drawn without their contour lines, the pale levels count as flat fills, and words may stand across them | Panel (b) of Figure 16 letters a landscape whose pale shades change step by step; a line would be ink behind the words, while a change of pale shade is not, and `common.save` already treats the colours between contours so |
