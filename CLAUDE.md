# CLAUDE.md

Working rules for AI-assisted sessions in this repository. They follow the rules James set for the companion repository *Principles of Archematrix Mechanics* (its `CLAUDE.md`), adapted to this paper. If the Claude Project's instructions and this file disagree, stop and ask James.

## What this is

The paper *Topological Metastability and Variational Existence for an Abelian–Higgs Framed Filament* by James Alexander Usmar, a companion to PAM, and the Python build of its LaTeX, PDF and figures. James chose on 10 December 2026 that it is a separate companion paper: PAM's manuscript is not changed by it. On 14 December 2026 he asked for this repository to be built out with Python, a README and a wiki.

## Decisions that are James's

Scientific claims, definitions, statuses and scope; the six open wordings of `registers/decisions.csv`; any new change to what the paper says; authored values; the bibliography; the licence; authorship and the generative-AI statement; the DOI; naming a version and cutting a release. Set out the options with a recommendation, for a reader of thirteen, and stop. Everything else (branches, commits, pull requests, merging Claude's own pull requests once the tests and the build pass) is done without asking.

## Claim discipline and evidence (RegGuard)

- Never strengthen a claim. No theorem language without a proof. Standard physics terms are target language only.
- Run the code before reporting a result, and say what each statement rests on: run, read in a named source, inferred, or not checked.
- No number is typed into `paper/`: each is `\pv{key}`, declared in `paper/values.json` and read from `params/` or `results/`. Every parameter carries units and a source (`authored:` or `quoted:`).
- A reference is cited only once its DOI has been resolved and recorded in `registers/references.csv`; an entry ends with `\doi{...}`.
- Never edit `source/2026-12-10/`; the check “source” holds its hashes.
- The Product (the PDF, the LaTeX, the figures) carries no drafting and no history of its own development. That history belongs in `CHANGELOG.md`, the registers and `docs/`.
- Every section ends with a paragraph in plain words for a reader of fourteen or fifteen, which claims no more than the section.

## Working

- Work on a `claude/` branch, run `python -m pytest` and `python -m filament build`, look at the rendered PDF, and open a pull request with the commands and their outcomes.
- Keep `README.md` and `docs/wiki/` true in the same commit as the change that affects them.
- Record what AI tools produced in `docs/ai-involvement.md`.
- Keep GitHub Actions minimal: workflows run only by hand or on a `v*` tag. Do not add or change a workflow without asking.
- British spelling; titles of cited works keep their own.
