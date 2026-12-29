# Checks before the first release, 28 December 2026

Made by Claude on commit 474aa37 at James's request, “Prepare the release.” The version number, 1.0.0, is a proposal. When these checks were made nothing had been tagged, released or made public. On 29 December 2026 he chose version 1.0.0 with both corrections (`decision.md`).

## What was checked

| Check | Outcome |
| --- | --- |
| `python -m filament results --check` | Agrees with a fresh computation |
| `python -m filament build` | Thirteen checks pass; 38 pages; no open choice |
| `python -m pytest` | 125 passed, 3 skipped for want of JAX, Blender and `zstandard`; the third then passed with `zstandard` installed. The other two were not run |
| The pages | All 38 looked at as small pages, and pages 1 and 2 at reading size; no fault seen |
| The LaTeX with its pictures, alone in an empty folder | Compiles to 38 pages |
| The DOIs of the works cited | Every one has a record at doi.org (`doi.org/api/handles`, response code 1), Ishizeki's arXiv DOI and Golovaty, Novack and Sternberg's among them |
| The preprint cited | arXiv still shows version 2, of 7 October 2026, as its latest |
| The paper's own DOI | Not registered at doi.org (response code 100): the Zenodo record is not published |

## What becomes public with the repository

The search covered every file, the whole git history, and the descriptions and comments of the pull requests.

- No password, key or token was found by pattern. No path of the author's PC was found in any picture, PDF or Blender file of the history. The only personal address in the files is the one the paper prints.
- The working records are there to be read: James's answers quoted in `docs/`, `registers/` and the change log; the reviews written by AI tools; the note in `docs/decisions-for-james.md` on what the AI statement leaves out; the address of the folder on his PC; and links to the Claude Project.
- The README links to the companion repository, which is private, so an outside reader will find those links broken.
- Making a repository public cannot be fully undone: anyone may have copied it.

## Two corrections proposed to the text

Each waits on James. Both can be seen in the preview PDF given with the question.

**1. The statement on data and code.** The paper says in Section 5 that the residuals and the constants C_R are quoted from a verification script. That script is not in the repository (`params/quoted.json`), so the present sentence claims too much.

| | Wording |
| --- | --- |
| Now | The code that computes every number and draws every figure, the declared parameters, the computed results and the scripts of the figures are available at [the repository]. |
| Proposed | The code that computes the numbers and draws every figure, the declared parameters, the computed results and the scripts of the figures are available at [the repository]. The residuals and the constants C_R of Section 5 are quoted from the run of a separate verification script, which is not included there. |

If James supplies the script, it can go into the repository instead and the sentence can say so.

**2. The link of reference 12 (Ishizeki).** The entry prints “scan:” before an arXiv address, because it borrowed the form made for Michell's scanned paper. On 20 December James chose the address because the DOI could not be tested. It has now been tested.

| | Wording |
| --- | --- |
| Now | scan: https://arxiv.org/abs/2610.02797 |
| Proposed | doi:10.48550/arXiv.2610.02797 |

## The steps to release

1. James approves the version number and says yes or no to the two corrections.
2. Claude names the version in `paper/manifest.json`, `CITATION.cff`, the README, the wiki and the change log, sets the date of the title page if the text changes, records the new words of the Declarations in place of the old for `tests/test_front_matter.py`, runs the tests and the build, and merges.
3. Claude tags the commit `v1.0.0`, which starts the build workflow once, builds the files from the tag, and publishes the GitHub release with them.
4. James makes the repository public. Step 3 can be looked at privately first.
5. James publishes the Zenodo record (`zenodo-record.md`).
6. Claude checks that the DOI and the repository's address open for an outside reader.
