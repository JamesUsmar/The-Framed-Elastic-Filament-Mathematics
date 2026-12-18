# CLAUDE.md

Working rules for AI-assisted sessions in this repository. They follow the rules James set for the companion repository *Principles of Archematrix Mechanics* (its `CLAUDE.md`), adapted to this paper. If the Claude Project's instructions and this file disagree, stop and ask James.

## What this is

The paper *Topological Metastability and Variational Existence for an Abelian–Higgs Framed Filament* by James Alexander Usmar, a companion to PAM, and the Python build of its LaTeX, PDF and figures. James chose on 10 December 2026 that it is a separate companion paper: PAM's manuscript is not changed by it. On 14 December 2026 he asked for this repository to be built out with Python, a README and a wiki. On 17 December 2026 he renamed it JamesUsmar/The-Framed-Elastic-Filament-Mathematics and gave the paper a Claude Project of its own; `docs/project-instructions.md` is a copy of that project's instructions, which he put in place that day.

## Where the work is done

- This repository holds everything that can be built and goes into GitHub, and is the source of truth.
- James's PC holds the temporary working files, the intermediate products and the releases, in `C:\Users\james\OneDrive\CloudDocuments\AI Projects\The Framed Elastic Filament Mathematics`, laid out as `docs/local-pc.md` says. Nothing the repository should have is kept only there.
- Every Blender render of a figure, draft or final, is made on his PC (his rule of 17 December 2026), in a Remote Control session started in the folder the Claude desktop app serves, working only inside this project's folder. Never start one in another project's folder; if the folder is not offered, ask him to add it in the desktop app (Settings > Claude Code > Remote Control > Add folder). A cloud session writes and checks the scripts and the paper and renders no figure; the tests of the studio, which render tiny test scenes and no picture of the paper, run wherever the tests run.
- James watches his usage: say what a costly step will take before starting it.

## House style

The Product follows the house style that `docs/product-description.md` sets out clause by clause: PAM's, carried over with its values, and three new clauses for figures: F10 and F11 for rendered figures, and F12, clear lettering, for all of them. A change that meets a clause, or stops meeting one, changes its status there in the same pull request.

## Decisions that are James's

Scientific claims, definitions, statuses and scope; the open wordings of `registers/decisions.csv`; any new change to what the paper says; authored values; the bibliography; the licence; authorship and the generative-AI statement; the DOI; naming a version and cutting a release. Set out the options with a recommendation, for a reader of thirteen, and stop. Everything else (branches, commits, pull requests, merging Claude's own pull requests once the tests and the build pass) is done without asking.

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
