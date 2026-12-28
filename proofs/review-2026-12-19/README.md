# Checks supplied with the technical review of 19 December 2026

The author supplied, on 19 December 2026, a technical review and a package of proposed amendments with four checks. This folder keeps the checks and the proposal as supplied, unchanged apart from their place, so that the claims they support can be re-run. The paper has carried its results since the author adopted them on 19 December 2026 (rows A1 to A3 of `registers/decisions.csv`), and Appendix B cites the checks. None of it is peer review.

What is here:

- `checks/`: the four checks and their archived outputs. `certificate.py` and `alias_check.py` are two independent exact-integer verifications that the trial path of the barrier's upper bound stays under its cap on every closed edge, and `certificate.py` also encloses the lower bound. `symbolic.py` holds 12 exact identities (the second variation, the window endpoints 529/134 and 4(11+7√3)/13, the repulsion threshold, the barrier's pointwise identity). `full_field_check.py` compares a Cartesian finite-difference Hessian with the closed forms on 136 cases, with a tolerance of 2e-6. `run_all.py` runs all four and compares them with the archive.
- `amendments/`: the proposed changes as a unified patch against the assembled LaTeX, the two-page verification note, and `amended-main.tex` (one level up), the paper as amended. `README-from-package.md` is the package's own account.
- Run: `python proofs/review-2026-12-19/checks/run_all.py` (needs numpy and sympy, as in `requirements.txt`). Outputs are JSON on standard output and a non-zero exit status on failure.

What the checks establish, as run in a cloud session on 19 December 2026 (Python 3.13, numpy 2.3.5, sympy 1.14.0): all four pass and agree with the archive. The analytic arguments in the amended paper (that a field zero is unavoidable, the Sobolev regularity of the Möbius energy) are not covered by them.

`tests/test_review_checks.py` runs the checks and shows that a changed path stops them.
