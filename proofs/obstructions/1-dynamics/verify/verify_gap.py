"""Interval-arithmetic check that the least positive rate sigma_* of ``../note.md`` is attained at n = 0, for every n.

What it is for: the note computes sigma_* (the least positive generalised eigenvalue of H_n x = sigma M x, with
M = R diag(mu R^2, mu R^2, nu, nu r0^2) at mu = nu = 1, an ADDED mass form) by a floating-point search over n <= 3000.
This script closes the gap for n > 3000 and replaces the floating-point search for 2 <= n <= 3000: with python-flint's
arb balls it shows, for Lk = +1 and -1 at alpha_T = alpha_K = alpha_theta = 1/2, lambda = 20,

  (a) H_n - s0 M is positive definite for every real n >= 2, with s0 = 3/5: the four leading principal minors of
      D (H_{1/t} - s0 M) D, D = diag(t^2, t^2, t, t), are polynomials in t and are shown positive on [0, 1/2] by interval
      evaluation with bisection (the method of Lemma 4 of proofs/local-minimality/proof.md, applied to a shifted matrix);
  (b) at n = 1 the two non-zero eigenvalues a, b satisfy a + b > 2 s0 and (a - s0)(b - s0) > 0, so both exceed s0
      (this uses that the kernel of H_1 is two-dimensional, which the note proves from the symmetries);
  (c) at n = 0 the block decouples into (u, rho) and the zero modes (w, theta), and the smaller eigenvalue of the
      (u, rho) pencil is enclosed in a ball inside (0.4996381, 0.4996382).

Hence sigma_* = 0.49963813... < 3/5 is attained at n = 0 and only there. The same is run for Lk = 0 with s0 = 3/2
(where the note's closed form already gives sigma_* = 1) as a check of the method. H_n is transcribed from
``filament/minimality.py`` (function ``block``) and the transcription is compared with it numerically at n = 0..9.
R_* and r_0 are entered as the exact algebraic numbers of Lemma 4 of the local-minimality proof and are checked in
ball arithmetic to satisfy the two equilibrium conditions.

Reads: ``filament/minimality.py``, ``filament/circle.py`` (comparison only). Writes: nothing (prints a log).
Run: ``python proofs/obstructions/1-dynamics/verify/verify_gap.py`` from the repository root. Stops with an
AssertionError naming the check when any check fails. Status of what it shows: computer-assisted (ball arithmetic,
python-flint), resting on the correctness of the closed-form blocks H_n (Lemma 3 of the local-minimality proof).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from flint import acb, acb_poly, arb, ctx

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))
from filament import circle, minimality  # noqa: E402

ctx.prec = 200
HALF = arb(1) / 2
LAM = arb(20)
WEIGHT = [2, 2, 1, 1]                      # powers of t in D


def check(ok: bool, what: str) -> None:
    """Stop with an error naming the failed check."""
    if not ok:
        raise AssertionError("CHECK FAILED: " + what)


def exact_circle(lk: int):
    """R_* and r_0 as balls, from the closed form; checked against the two equilibrium conditions."""
    if lk == 0:
        radius, r0 = arb(1), arb(1)
    else:
        radius = (1 + arb(370).sqrt() / 20).sqrt()
        r0 = (1 - 1 / (20 + arb(370).sqrt())).sqrt()
    c1 = 2 * HALF * lk ** 2 / radius ** 2 - LAM * (1 - r0 ** 2)
    c2 = HALF + LAM / 4 * (r0 ** 2 - 1) ** 2 - (HALF + HALF * lk ** 2 * r0 ** 2) / radius ** 2
    check(c1.contains(0) and c2.contains(0) and abs(c1.mid()) < 1e-50 and abs(c2.mid()) < 1e-50, "equilibrium conditions in ball arithmetic")
    f_r, f_r0 = circle.equilibrium(circle.Coefficients(0.5, 0.5, 0.5), lk, 20.0)
    check(abs(float(radius) - f_r) < 1e-12 and abs(float(r0) - f_r0) < 1e-12, "R_*, r_0 agree with filament.circle")
    return radius, r0


def block_polys(lk: int, radius, r0):
    """H_n as a 4 x 4 array of polynomials in n (acb_poly, lowest degree first), transcribed from minimality.block."""
    a_t = a_k = a_th = HALF
    R2 = radius ** 2
    pot = LAM * (r0 ** 2 - 1) ** 2
    i = acb(0, 1)
    z = acb(0)
    h = [[None] * 4 for _ in range(4)]
    h[0][0] = [(8 * lk ** 2 * a_th * r0 ** 2 + 8 * a_k) / (4 * radius), z,
               (-4 * lk ** 2 * a_th * r0 ** 2 + R2 * (4 * a_t + pot) - 20 * a_k) / (4 * radius), z, 8 * a_k / (4 * radius)]
    h[0][1] = [z, -2 * i * lk * a_th * r0 ** 2 * (-2) / radius, z, -2 * i * lk * a_th * r0 ** 2 / radius]
    h[0][2] = [r0 * (-2 * lk ** 2 * a_th + R2 * LAM * (r0 ** 2 - 1)) / radius]
    h[0][3] = [z, -2 * i * lk * a_th * r0 ** 2 / radius]
    h[1][1] = [z, z, (-4 * lk ** 2 * a_th * r0 ** 2 + R2 * (4 * a_t + pot) - 12 * a_k + 8 * a_th * r0 ** 2) / (4 * radius), z,
               8 * a_k / (4 * radius)]
    h[1][2] = [z, 4 * i * lk * a_th * r0 / radius]
    h[1][3] = [z, z, -2 * a_th * r0 ** 2 / radius]
    h[2][2] = [(2 * lk ** 2 * a_th + R2 * LAM * (3 * r0 ** 2 - 1)) / radius, z, 2 * a_th / radius]
    h[2][3] = [z, 4 * i * lk * a_th * r0 / radius]
    h[3][3] = [z, z, 2 * a_th * r0 ** 2 / radius]
    for a in range(4):
        for b in range(a):
            h[a][b] = [acb(c).conjugate() for c in h[b][a]]
    return [[[acb(c) for c in h[a][b]] for b in range(4)] for a in range(4)]


def eval_block(hp, n):
    """The numeric matrix H_n from the polynomial coefficients (midpoints)."""
    return np.array([[sum(complex(c) * n ** k for k, c in enumerate(hp[a][b])) for b in range(4)] for a in range(4)])


def scaled(hp, mass, s0):
    """P(t) = D (H_{1/t} - s0 M) D as acb_poly entries in t."""
    out = [[None] * 4 for _ in range(4)]
    for a in range(4):
        for b in range(4):
            deg = WEIGHT[a] + WEIGHT[b]
            coeffs = [acb(0)] * (deg + 1)
            for k, c in enumerate(hp[a][b]):
                check(k <= deg, "degree of an entry of H_n fits the weights")
                coeffs[deg - k] = coeffs[deg - k] + c
            if a == b:
                coeffs[deg] = coeffs[deg] - s0 * mass[a]
            out[a][b] = acb_poly(coeffs)
    return out


def det(m):
    """Determinant of a small square array of polynomials by Laplace expansion along the first row."""
    k = len(m)
    if k == 1:
        return m[0][0]
    total = acb_poly([0])
    for col in range(k):
        minor = [[m[r][c] for c in range(k) if c != col] for r in range(1, k)]
        term = m[0][col] * det(minor)
        total = total + term if col % 2 == 0 else total - term
    return total


def positive_on(poly, lo: float, hi: float, depth: int = 0) -> int:
    """Number of sub-intervals used to show Re poly > 0 on [lo, hi] by ball evaluation and bisection; stops on failure."""
    mid, rad = (arb(lo) + arb(hi)) / 2, (arb(hi) - arb(lo)) / 2
    ball = acb(arb(mid.mid(), rad.upper()))
    val = poly(ball)
    if val.real > 0:
        return 1
    check(depth < 40, f"positivity not certified near t = {float(mid)}")
    m = (lo + hi) / 2
    return positive_on(poly, lo, m, depth + 1) + positive_on(poly, m, hi, depth + 1)


def main() -> None:
    for lk, s0 in ((1, arb(3) / 5), (-1, arb(3) / 5), (0, arb(3) / 2)):
        radius, r0 = exact_circle(lk)
        hp = block_polys(lk, radius, r0)
        worst = max(np.abs(eval_block(hp, n) - minimality.block(circle.Coefficients(0.5, 0.5, 0.5), lk, 20.0, n)).max()
                    / max(1.0, np.abs(eval_block(hp, n)).max()) for n in range(10))
        check(worst < 1e-13, "transcription of H_n agrees with filament.minimality.block")
        mass = [radius ** 3, radius ** 3, radius, radius * r0 ** 2]            # mu = nu = 1
        P = scaled(hp, mass, s0)
        # numeric spot check of the scaling at t = 1/3
        t = 1 / 3
        Dn = np.diag([t ** 2, t ** 2, t, t])
        Pn = np.array([[complex(P[a][b](acb(t))) for b in range(4)] for a in range(4)])
        ref = Dn @ (eval_block(hp, 3) - float(s0) * np.diag([float(x) for x in mass])) @ Dn
        check(np.abs(Pn - ref).max() < 1e-12, "scaling D (H - s0 M) D")
        pieces = []
        for k in range(1, 5):
            minor = det([[P[a][b] for b in range(k)] for a in range(k)])
            imag = max(abs(complex(c).imag) for c in minor.coeffs())
            check(imag < 1e-40, "the minor has real coefficients")
            pieces.append(positive_on(minor, 0.0, 0.5))
        print(f"Lk = {lk:+d}: (a) the four leading principal minors of D(H_(1/t) - s0 M)D, s0 = {float(s0)}, are positive on [0, 1/2] "
              f"(sub-intervals used: {pieces}); so H_n - {float(s0)} M > 0 for every n >= 2.")
        # (b) n = 1
        H1 = [[sum((c for c in hp[a][b]), acb(0)) for b in range(4)] for a in range(4)]
        Sm = [[H1[a][b] / (mass[a] * mass[b]).sqrt() for b in range(4)] for a in range(4)]
        tr = sum((Sm[a][a] for a in range(4)), acb(0)).real
        e2 = sum(((Sm[a][a] * Sm[b][b] - Sm[a][b] * Sm[b][a]) for a in range(4) for b in range(a + 1, 4)), acb(0)).real
        check(tr - 2 * s0 > 0 and e2 - s0 * tr + s0 ** 2 > 0, "n = 1: both non-zero eigenvalues exceed s0")
        disc = (tr ** 2 - 4 * e2).sqrt()
        print(f"        (b) n = 1: non-zero eigenvalues {((tr - disc) / 2).str(12)} and {((tr + disc) / 2).str(12)}, both > {float(s0)} "
              "(given the two-dimensional kernel).")
        # (c) n = 0
        H0 = [[hp[a][b][0] for b in range(4)] for a in range(4)]
        for (a, b) in ((0, 1), (0, 3), (1, 1), (1, 2), (1, 3), (2, 3), (3, 3)):
            check(H0[a][b].real.contains(0) and H0[a][b].imag.contains(0) and abs(complex(H0[a][b])) == 0, "H_0 decouples")
        a11, a12, a22 = (H0[0][0] / mass[0]).real, (H0[0][2] / (mass[0] * mass[2]).sqrt()).real, (H0[2][2] / mass[2]).real
        d0 = ((a11 - a22) ** 2 + 4 * a12 ** 2).sqrt()
        low, high = (a11 + a22 - d0) / 2, (a11 + a22 + d0) / 2
        print(f"        (c) n = 0: eigenvalues 0, 0, {low.str(15)}, {high.str(12)}.")
        check(low > 0 and low < s0, "n = 0: the least positive eigenvalue is below s0")
        if lk != 0:
            check(low > arb("0.4996381") and low < arb("0.4996382"), "sigma_* for Lk = +-1")
            check((low.sqrt() - arb("0.706850858")).abs_upper() < 1e-9, "least omega")
        else:
            check((low - 1).abs_upper() < 1e-50, "sigma_* = 1 for Lk = 0")
        print(f"        Hence sigma_* = {low.str(12)} is attained at n = 0 only, over all n >= 0.")
    print("verify_gap.py: all checks passed.")


if __name__ == "__main__":
    main()
