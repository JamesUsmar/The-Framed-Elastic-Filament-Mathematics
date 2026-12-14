# How the paper is built, and how to change it

## From parameters to PDF

1. `params/model.json` declares the author's parameter record: α_T = α_K = α_θ = 0.5, λ = 20, the grids, the cutoff L_c and ρ_c. Each entry has units and a source beginning `authored:`. `params/quoted.json` holds the numbers the paper quotes from the author's own audit script (its residuals and the constants C_R); each source begins `quoted:`.
2. `python -m filament results` computes `results/circle.json` (equilibria, Table 1, the stability windows, equation (17), Proposition 4.3) and `results/barrier.json` (the lower bound and the saddle of Theorem 4.4), and records their hashes, and those of `params/`, in `results/MANIFEST.json`. Nothing is sampled, so no seed is needed.
3. Each figure's script, `figures/figNN_topic.py`, reads `results/` through the manifest and writes its PNG, SVG and a record of the hashes of its inputs.
4. `python -m filament build` runs the twelve checks, assembles `build/abelian-higgs-framed-filament.tex` from the parts that `paper/manifest.json` lists, places every `\pv{key}` from `paper/values.json`, writes `build/value_ledger.csv`, compiles the PDF and writes `build/build_manifest.json`.

## Placing a number

Write `\pv{key}` in the LaTeX and add the key to `paper/values.json` with its source and format, for example

```json
"case3_4": {"from": "results:barrier.json:lower_bound.case3", "format": "f4"}
```

The check “typed numbers” stops the build on a decimal typed into `paper/`. Whole numbers inside formulas stay, and the check “symbolic constants” holds the ones that depend on the parameters (√10, 5L, 10, L ≤ 2, Δ_geom).

## The open choices

A passage whose wording waits on a decision is written as alternatives:

```
%choice F19 original
… linearly stable local minimisers …
%choice F19 proposed
… linearly stable critical points …
%endchoice F19
```

`registers/decisions.csv` says for each ID whether it is open or decided and which option the build uses. When the author decides, set `status` to `decided`, fill `answer`, `decided_on` and `record`, and remove the other alternative and the marker lines from the source in the same pull request.

## Adding a figure

Copy one of the scripts in `figures/`, keep its account at the head (which figure, which section, what it reads and writes, its guards), call `common.style()` first and end with `common.save(...)`. Include it in a `figure` environment placed `[!htbp]`, with a caption that begins “Schematic” or “Plot of computed numbers”, a label after the caption, a sentence that refers to it, and `\FloatBarrier` before the next heading. The check “figures” holds all of this and reports a figure whose inputs have changed since it was drawn.

## The checks

`source`, `params`, `results`, `typed numbers`, `symbolic constants`, `values`, `decisions`, `references`, `equations`, `figures`, `plain words`, `product`. `filament/checks.py` says what each one holds. The LaTeX log is checked too: an undefined reference, an overfull or underfull box, missing British hyphenation patterns or a font that is not embedded stops the build.
