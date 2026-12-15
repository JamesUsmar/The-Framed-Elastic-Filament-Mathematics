"""Independent check of note.md B3 (zero-point sum) and of the arithmetic of B4's spectrum coefficients.

What it is for: the adversarial verification of obstruction 2. For Lk = 0 it uses only the closed-form frequencies
stated in the note (re-derived by hand from the 2 x 2 block [[n^4, -n^2], [-n^2, n^2]]), in 40-digit mpmath, with
no fit: the coefficients a0 = -1, a_-1 = lambda - 1/2 are obtained symbolically (sympy series) and the constant c
by Richardson extrapolation in N. For Lk = +-1 it uses filament.minimality.block (which verify_b_modes.py confirmed
from first principles for n <= 4) in double precision and extracts a0, a_-1 and c by extrapolation. It then checks
the wavenumber-cut-off statement: the N^2 coefficient (a2 + a1)/2 contains, besides the term proportional to
Lambda^2 L, a term sqrt(2 alpha_K / mu) Lambda^2 that does NOT scale with the length.

Reads: params via constants below; filament/minimality.py and filament/circle.py for Lk = +-1.
Writes: standard output. Run: python verify_b_sums.py   (about a minute)
Guards: SystemExit when a number of the note is not reproduced.
"""
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy.linalg as sl
import sympy as sp

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))
from filament import circle, minimality   # noqa: E402

LAM = 20


def stop(msg):
    sys.exit("VERIFY FAILED: " + msg)


def lk0():
    # symbolic large-n expansion of s_n from the closed forms
    n = sp.symbols("n", positive=True)
    lam = sp.Integer(LAM)
    root = sp.sqrt(n ** 4 - 2 * n ** 2 + 5)
    s = (n ** 2 - 1) + sp.sqrt(n ** 2 + 2 * lam) + n * sp.sqrt((n ** 2 + 1 + root) / 2) + n * sp.sqrt(
        (n ** 2 + 1 - root) / 2)
    x = sp.symbols("x", positive=True)
    ser = sp.series(sp.simplify(s.subs(n, 1 / x) * x ** 2), x, 0, 5).removeO()
    coeffs = [sp.nsimplify(ser.coeff(x, k)) for k in range(5)]      # a2, a1, a0, a_-1, a_-2
    print(f"  Lk = 0, symbolic: a2, a1, a0, a_-1, a_-2 = {coeffs}")
    if coeffs[:4] != [2, 2, -1, sp.Rational(2 * LAM - 1, 2)]:
        stop(f"Lk = 0 expansion coefficients {coeffs} differ from the note's 2, 2, -1, lambda - 1/2")
    mp.mp.dps = 40

    def s_n(k):
        k = mp.mpf(k)
        r = mp.sqrt(k ** 4 - 2 * k ** 2 + 5)
        return (k * k - 1) + mp.sqrt(k * k + 2 * LAM) + k * mp.sqrt((k * k + 1 + r) / 2) + k * mp.sqrt(
            max((k * k + 1 - r) / 2, mp.mpf(0)))

    half0 = (1 + mp.sqrt(2 * LAM)) / 2

    def c_at(big):
        tot = half0 + mp.fsum(s_n(k) for k in range(1, big + 1))
        return tot - (mp.mpf(2) / 3 * big ** 3 + 2 * big ** 2 + (mp.mpf(1) / 3) * big + mp.mpf("19.5") * mp.log(big))

    c1, c2, c4 = c_at(1000), c_at(2000), c_at(4000)
    rich = 2 * c4 - c2
    rich2 = (4 * (2 * c4 - c2) - (2 * c2 - c1) * 1) / 3
    print(f"  Lk = 0: c(N=1000, 2000, 4000) = {float(c1):.6f}, {float(c2):.6f}, {float(c4):.6f}; extrapolated "
          f"{float(rich):.6f} / {float(rich2):.6f}; note says -12.590856")
    if abs(rich2 + 12.590856) > 2e-5:
        stop("the constant c of Lk = 0 is not reproduced")


def lk1():
    c = circle.Coefficients(0.5, 0.5, 0.5)
    radius, r0 = circle.equilibrium(c, 1, float(LAM))
    m = radius * np.diag([radius ** 2, radius ** 2, 1.0, r0 ** 2])
    a2, a1 = 2 / radius ** 2, 2 / radius

    def s_n(k):
        w2 = sl.eigh(minimality.block(c, 1, float(LAM), k), m, eigvals_only=True)
        return float(np.sqrt(np.clip(w2, 0, None)).sum())

    # a0 and a_-1 from e(n) = s_n - a2 n^2 - a1 n = a0 + a_-1/n + a_-2/n^2 + a_-3/n^3 at four n (double precision)
    pts = [60, 90, 135, 200]
    e = np.array([s_n(k) - a2 * k * k - a1 * k for k in pts])
    v = np.array([[k ** -j for j in range(4)] for k in pts], dtype=float)
    a0, am1 = np.linalg.solve(v, e)[:2]
    print(f"  Lk = +-1: a2 = {a2:.6f}, a1 = {a1:.6f}, a0 = {a0:.5f}, a_-1 = {am1:.4f}; "
          f"note says 1.019488, 1.427927, -0.637263, 26.236824")
    if abs(a2 - 1.019488) > 1e-6 or abs(a1 - 1.427927) > 1e-6 or abs(a0 + 0.637263) > 2e-4 or abs(am1 - 26.236824) > 2e-2:
        stop("Lk = +-1 coefficients not reproduced")
    a0n, am1n = -0.6372627307, 26.2368238904          # the note's values, to test its constant
    w0 = sl.eigh(minimality.block(c, 1, float(LAM), 0), m, eigvals_only=True)
    half0 = float(np.sqrt(np.clip(w0, 0, None)).sum()) / 2

    def c_at(big):
        tot = half0 + math.fsum(s_n(k) for k in range(1, big + 1))
        return tot - (a2 / 3 * big ** 3 + (a2 + a1) / 2 * big ** 2 + (a2 / 6 + a1 / 2 + a0n) * big + am1n * math.log(big))

    c1, c2 = c_at(400), c_at(800)
    rich = 2 * c2 - c1
    print(f"  Lk = +-1: c(N=400, 800) = {c1:.5f}, {c2:.5f}; extrapolated {rich:.4f}; note says -24.373290")
    if abs(rich + 24.373290) > 5e-3:
        stop("the constant c of Lk = +-1 is not reproduced")
    return radius


def wavenumber(radius1):
    """(a2/3) N^3 + ((a2 + a1)/2) N^2 with N = Lambda R, L = 2 pi R, at alpha_K = alpha_theta = 1/2, mu = nu = 1."""
    for label, radius in (("0", 1.0), ("+-1", radius1)):
        a2, a1 = 2 / radius ** 2, 2 / radius
        length = 2 * math.pi * radius
        cube = a2 / 3 * radius ** 3 / length           # coefficient of Lambda^3 L
        sq_len = a1 / 2 * radius ** 2 / length         # coefficient of Lambda^2 L
        sq_const = a2 / 2 * radius ** 2                # coefficient of Lambda^2, NOT times L
        print(f"  Lk = {label}: {cube:.6f} Lambda^3 L + {sq_len:.6f} Lambda^2 L + {sq_const:.6f} Lambda^2 + O(Lambda)")
        if abs(cube - 1 / (3 * math.pi)) > 1e-12 or abs(sq_len - 1 / (2 * math.pi)) > 1e-12 or abs(sq_const - 1) > 1e-12:
            stop("wavenumber coefficients")
    print("  so at order Lambda^2 there is, besides [sqrt(2 a_th/nu)/(2 pi)] Lambda^2 L, a length-independent term "
          "sqrt(2 a_K/mu) Lambda^2 (same in both sectors) that note.md B3 as first written omitted")


def spectrum_coefficients(radius1):
    r0 = math.sqrt(1 - 1 / (LAM * radius1 ** 2))
    i_th0, i_eff0 = 2 * math.pi, 2 * math.pi
    i_th1 = 2 * math.pi * r0 ** 2 * radius1
    m_par = math.pi * (radius1 + r0 ** 2 / radius1)
    i_perp = math.pi * (radius1 ** 3 + r0 ** 2 * radius1)
    g = math.pi * r0 ** 2
    i_eff1 = i_perp - g * g / m_par
    # inverse of the (V, Omega) block [[M, g], [g, I]]: its Omega-Omega entry is 1 / I_eff
    inv = np.linalg.inv(np.array([[m_par, g], [g, i_perp]]))
    if abs(inv[1, 1] - 1 / i_eff1) > 1e-12:
        stop("I_eff is not the Schur complement")
    got = (1 / (2 * i_th0), 1 / (2 * i_eff0), 1 / (2 * i_th1), 1 / (2 * i_eff1))
    want = (0.079577, 0.079577, 0.058301, 0.043489)
    print("  spectrum coefficients 1/(2 I_theta), 1/(2 I_eff): " + ", ".join(f"{x:.6f}" for x in got))
    if max(abs(a - b) for a, b in zip(got, want)) > 1e-6:
        stop("spectrum coefficients of B4 not reproduced")


if __name__ == "__main__":
    print("verify_b_sums.py: independent check of note.md B3 and of the coefficients of B4")
    lk0()
    r1 = lk1()
    wavenumber(r1)
    spectrum_coefficients(r1)
    print("all checks of verify_b_sums.py passed")
