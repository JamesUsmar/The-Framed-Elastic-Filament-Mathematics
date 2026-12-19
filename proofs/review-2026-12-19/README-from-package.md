# Framed filament | proposed amendments, proofs and checks

This package accompanies the 19 December 2026 manuscript *Topological Metastability and Variational Existence for a Framed Filament*. It is an unversioned proposed amendment. No public release or change to the author's repository is implied.

## Reading and compiling

Open main.tex as the root document in Overleaf using pdfLaTeX. The complete 22-figure set is in figures/. No shell escape, bibliography run or Python pre-processing is needed. Locally run the following command three times to settle links, the contents and the last page.

    pdflatex -interaction=nonstopmode -halt-on-error main.tex

The supplied build has 36 pages. Definition 2.2 is on p. 5. Theorem 4.1 and Remark 4.2 are on pp. 10–13, Theorem 4.4 on pp. 15–16 and the full supporting appendices on pp. 29–34. The manuscript preserves equation numbers 1–35. References 17–22 give the sources added for this analysis. The two-page independent verification note and its LaTeX source in amendments/ are separate from the paper.

## Repeating the tests

Run from this directory. The recorded run used CPython 3.12.16 on Linux. The same commands work in PowerShell with Python on PATH. The archived JSON files are read-only reference outputs for the runner.

    python -m pip install -r requirements.txt
    python checks/run_all.py

For a fresh collection of the detailed JSON files use a previously unused folder name.

    python checks/run_all.py --output my-results

For the exact barrier proof alone, no external dependencies are needed.

    python checks/certificate.py

For individual reports run python followed by checks/alias_check.py, checks/symbolic.py or checks/full_field_check.py. All tests are deterministic. A missing dependency or failed condition raises an exception and a non-zero exit status. Success produces a JSON report with status PASS. There are no fitted parameters, random seeds, solver histories or network calls in these tests.

## What each test establishes

1. **certificate.py** reads checks/path.json. All integers are scaled by D = 100000000, including the energy cap numerator 359855965. The fields are in a parallel frame on round circles. The test constructs each homogeneous polynomial directly by integer multiplication and sums the complete autocorrelation from -60 to 60. Each row in coefficients_ascending_t is ordered by increasing power of t, starting with the s^6 coefficient. It checks both winding signs, the endpoints, the initial connection, the field zero, strict inequalities and the lower estimate by rational comparisons. Floating-point scalar outputs are for display only. The input SHA-256 is checked on raw bytes so preserve the original line endings.
2. **alias_check.py** uses the same five vertices, with no import from the first implementation. It squares the complex Fourier field by cyclic multiplication, recovers the mean quartic term as the squared norm, and interpolates the proven degree-six gap over exact integers. The exponents in the quartic are between -120 and 120. Moduli 127 and 121 recover its constant term, whereas 120 aliases it. Seven evaluation points are 0, 1, 2, 4, 7, 9, 13. The four further points are 3, 5, 11, 20. The driver compares all 28 integers between implementations and with the archive.
3. **symbolic.py** differentiates the moving-frame connection and exact local density with SymPy. The discarded derivative integrates to zero by periodicity. It also checks the exact frequency sum, reduced determinant, endpoint formulas, concavity, critical weight and scalar calibration. These 12 identities have no numerical tolerance. The Sobolev regularity and degree arguments are in the paper.
4. **full_field_check.py** evaluates the nonlinear energy in Cartesian coordinates with spectral derivatives. The nonlocal term uses the cosine formula with a zero diagonal and each unordered pair weighted twice. Its predictions are calculated separately. At the circular states of (16), all three local weights are 1/2. The deterministic cases() function supplies every winding, lambda, alpha_ex and mode, also recorded in records/full_field.json. It includes m = 0, 1, 2, 3 and -2, n = 0 to 3 and 5, both sides of the two window boundaries and of the lambda = 20 crossing, and a finite lambda = 500 example at the limiting critical weight. Additional mixed perturbations combine modes 0–7. The baseline perturbation is zero. Modes use the order u-cos, u-sin, w-cos, w-sin, rho-cos, rho-sin, theta-cos, theta-sin. Mode zero uses only radius and amplitude.
5. **run_all.py** launches all four scripts in separate processes. It checks coverage, positive coefficients, agreement of independent integers, the archived result and the directions of sign changes. The released mathematical claims use the analytic arguments and exact comparisons. None follows from an empirical pass rate.

## Numerical error and sensitivity

The finite tests use 63, 64, 127 and 128 angular samples. The step is 0.012/max(1,n) with two halvings. The weighted combination (1,-20,64)/45 cancels the second- and fourth-order centred-difference terms. Polarisation reconstructs the entire Hessian, followed by a phase Schur complement. A mixed-mode check repeats at half the initial step. For all 136 cases the recorded maximum absolute errors are 3.91e-8 or less in the full entries, 9.04e-8 or less after elimination, and 6.75e-8 or less for the selected pair minimum. The mixed direction differs by less than 6.1e-9. The absolute threshold 2e-6 allows a factor above 20 over the observed worst discrepancy for floating-point and platform variation. It is below one nineteenth of the smallest nonzero offset signal near the three tested crossings (about 3.95e-5). It is an empirical regression tolerance, never an interval enclosure. All exact tests require exact agreement.

Eight adverse controls check that a reduced cap, missing autocorrelation tail, endpoint-only shortcut, undersampled quartic, steeper calibration, reversed mixed sign, half-weighted repulsion and frozen phase are detected. Failing to detect any one rejects the run. The saddle is not used to determine a barrier.

## Provenance and applying the amendment

The target was paper-2026-12-19-new-title.pdf, 28 pages, SHA-256 c4d54fb2c36ad1b4031457389c0d872629d2048d5e430c9b3eca3075bc4c21c8. The two hypotheses and rational vertices came from the 19 December review and companion path data. The proof implementations are separate from the original audit. The figures were recovered from the supplied PDF. Captions and Table 2 distinguish the weaker plotted comparisons from the exact interval.

The companion source was read at JamesUsmar/The-Framed-Elastic-Filament-Mathematics, commit 941c8388e4aaecd503d87fabd57b97edcaf08aa8e8afa4289f3632340ea436e0. The assembled baseline LaTeX SHA-256 is 606f9b141f9e1954531bdc30d774052fc0656eae52607f4f88ad6e29bb73684c. Its compiled text matched the supplied paper after whitespace and hyphenation normalisation.

The packaged main.tex already includes the changes. For comparison or manual transfer, amendments/assembled.patch is a unified diff against the fully assembled baseline named main.tex. To reproduce main.tex on a separate copy of that baseline run the command below in the copy's directory, adjusting the patch path. Do not apply it twice. The patch does not target the upstream template fragments or change ledger entries.

    patch -p1 < amendments/assembled.patch

The source mapping for a future repository integration is paper/front.tex for the abstract, paper/sections/01-introduction.tex through 04-stability.tex for the definitions and proofs, paper/sections/07-audit.tex for the tables and audit, followed by both new appendices before paper/bibliography.tex. The six new references are numbered after the existing bibliography. Unrelated sections 5 and 6 and all original graphics remain in place. The archive supplies the checks for the two strengthened results. It does not reproduce the original figure generation, historical audit script or separate interval computation cited in Proposition 4.5.

## Integrity

SHA256SUMS lists every archived file except itself. To verify the extracted bytes, run the following in the extracted directory.

    python verify_files.py

