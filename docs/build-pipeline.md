# How the paper is built, and how to change it

## From parameters to PDF

1. `params/model.json` declares the author's parameter record: α_T = α_K = α_θ = 0.5, λ = 20, the grids, the cutoff L_c and ρ_c. Each entry has units and a source beginning `authored:`. `params/quoted.json` holds the numbers the paper quotes from the author's own audit script (its residuals and the constants C_R); each source begins `quoted:`.
2. `python -m filament results` computes `results/circle.json` (equilibria, Table 1, the stability windows, equation (17), Proposition 4.3) and `results/barrier.json` (the lower bound and the saddle of Theorem 4.4), and records their hashes, and those of `params/`, in `results/MANIFEST.json`. Nothing is sampled, so no seed is needed.
3. Each figure's script, `figures/figNN_topic.py`, reads `results/` through the manifest and writes its picture and a record of the hashes of its inputs: a drawn figure writes PNG and SVG, and a figure rendered with Blender writes a JPEG and the Blender file of its scene. `python -m filament figures` runs the drawn ones; the rendered ones take minutes each and need `requirements-render.txt`, so they run only with `--rendered` or `--only NAME`.
4. `python -m filament build` runs the thirteen checks, assembles `build/abelian-higgs-framed-filament.tex` from the parts that `paper/manifest.json` lists, places every `\pv{key}` from `paper/values.json`, writes `build/value_ledger.csv`, compiles the PDF and writes `build/build_manifest.json`.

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

Copy one of the scripts in `figures/`, keep its account at the head (which figure, which section, what it reads and writes, its guards), call `common.style()` first and end with `common.save(...)`, which stops a figure whose words lie on, or within 1.5 points of, a line, curve, marker, arrow or line of a contour, or overlap other words. Include it in a `figure` environment placed `[!htbp]`, with a caption that begins “Schematic” or “Plot of computed numbers”, a label after the caption, a sentence that refers to it, and `\FloatBarrier` before the next heading. The check “figures” holds all of this and reports a figure whose inputs have changed since it was drawn.

A figure that shows a three-dimensional model is rendered instead. Its script has `import studio` on a line of its own (that is how the build tells it is rendered), opens `studio.Stage(__file__, ...)`, builds its models from the curves and frames of `figures/geometry.py` with the stage's methods, places the camera, adds its labels and ends with `stage.finish(names, kind)`. A number it letters is read from `results/` or computed from the geometry it draws, and its guards stop it, with a message and without output, when what it shows is not true of what it draws. It is run on the author's PC, drafts and finals alike (`docs/local-pc.md`). Run it with `FILAMENT_RENDER=draft` while working on it: a small picture goes to `build/drafts/` and nothing else is written. Run without it, the script writes `figNN_topic.jpg`, `figNN_topic.blend` and `figNN_topic.json` beside itself. It is included as `figures/figNN_topic.jpg`, and the check “figures” requires the Blender file beside it. The studio stops a figure whose lettering runs off the picture, whose labels overlap, whose words lie over a model or within 1.5 points of one (unless the label names that model in `over`), or whose words a leader or a line drawn by an overlay crosses; no words have an outline behind them. The Blender file holds no path of the machine that made it: the studio reads it back after saving it and stops the figure if one is left. With `FILAMENT_DEVICE=GPU` the studio renders on a graphics card.

## The checks

`source`, `params`, `results`, `typed numbers`, `symbolic constants`, `values`, `decisions`, `references`, `equations`, `figures`, `plain words`, `product`. `filament/checks.py` says what each one holds. The LaTeX log is checked too: an undefined reference, an overfull or underfull box, missing British hyphenation patterns, a font that is not embedded or a numbered heading alone at the foot of its page stops the build.
