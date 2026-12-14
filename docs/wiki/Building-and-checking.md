# Building and checking

```
pip install -r requirements.txt
python -m filament results --check   # recompute every result and compare with results/
python -m filament figures           # run each figure's script
python -m filament check             # the twelve checks
python -m filament build             # the checks, the LaTeX and the PDF, into build/
python -m pytest                     # the tests
```

The PDF needs LaTeX with Helvetica and the British hyphenation patterns, and the figures need Nimbus Sans; on Ubuntu, `latexmk texlive-latex-extra texlive-fonts-recommended texlive-lang-english poppler-utils fonts-urw-base35`.

No number is typed into the LaTeX. Each is written `\pv{key}`, declared in `paper/values.json`, and read from `params/` or `results/` when the paper is assembled. `build/value_ledger.csv` lists every number with its source and printed form.

The checks hold: the supplied source files unchanged; parameters with units and sources; `results/` matching its manifest; no typed decimals; the integers of the proof of Theorem 4.4 matching the parameters; every value readable; every choice registered; every citation linked to an entry ending in its DOI, as recorded in `registers/references.csv`; every equation numbered; every figure drawn by its script and up to date; a paragraph in plain words in every section; and no drafting words or comment lines in the assembled LaTeX. The LaTeX log is checked for undefined references and bad boxes, and the PDF for unembedded fonts.
