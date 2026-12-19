# Building and checking

```
pip install -r requirements.txt
python -m filament results --check   # recompute every result and compare with results/
python -m filament figures           # run the script of each drawn figure
python -m filament check             # the thirteen checks
python -m filament build             # the checks, the LaTeX and the PDF, into build/
python -m pytest                     # the tests
```

The PDF needs LaTeX with Helvetica and the British hyphenation patterns, and the figures need Nimbus Sans; on Ubuntu, `latexmk texlive-latex-extra texlive-fonts-recommended texlive-lang-english poppler-utils fonts-urw-base35`.

Most figures are photographs of three-dimensional models rendered with Blender's Python module. The build uses the pictures kept in `figures/`, beside the Blender file of each scene, and does not need Blender. They are made again on the author's PC (see [Working on the PC](Working-on-the-PC)): with `requirements-render.txt` installed (Python 3.13), `python -m filament figures --rendered` takes minutes for each figure, and `FILAMENT_RENDER=draft python figures/<script>.py` makes a quick small draft in `build/drafts/`.

No number is typed into the LaTeX. Each is written `\pv{key}`, declared in `paper/values.json`, and read from `params/` or `results/` when the paper is assembled. `build/value_ledger.csv` lists every number with its source and printed form.

The checks hold: the supplied source files unchanged; parameters with units and sources; `results/` matching its manifest; no typed decimals; the integers of the proof of Theorem 4.4 matching the parameters; every value readable; every choice registered; every citation linked to an entry ending in its DOI, as recorded in `registers/references.csv`, or, for a work with no DOI and by the author's decision recorded there, in a link to its scan; every equation numbered; every figure drawn by its script and up to date; a paragraph in plain words in every section; no drafting words or comment lines in the assembled LaTeX; and a date on the title page no older than the newest change recorded in `CHANGELOG.md` or answer recorded in `registers/decisions.csv`. The PDF records the same date as its own. The LaTeX log is checked for undefined references and bad boxes, and the PDF for unembedded fonts.
