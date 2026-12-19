"""Computer-assisted part of the proof that the circles X*(0), X*(+1), X*(-1) are strict local minimisers (open decision F19).

What it is for: the note ``proof.md`` beside this script. It computes, in exact arithmetic, the second variation of the
local part G of the functional F_C (equation (4) with alpha_ex = 0) at the circular equilibria of Theorem 4.1, in the
polar-angle chart gamma = R((1 + u) cos phi, (1 + u) sin phi, w), v = (r0 + rho)(cos(Lk phi + theta) e1 + sin(...) e2)
with e2 the vertical projected onto the normal plane and e1 = e2 x T (the chart of Theorem 4.1 and of
``filament/hessian.py``). It then proves with ball (interval) arithmetic that the Fourier blocks are positive definite
where the proof needs them, and compares the exact blocks with the independent finite-difference Hessian of
``filament/hessian.py``.

Steps, each printed to the log:
1. The integrand L of G as a function of the jet (u, u', u'', w, w', w'', r, r', theta'); checks that it does not depend
   on phi or on w (rotation and vertical translation invariance) and that it is of degree at most two in the top-order
   variables (u'', w'', r', theta'), which is what makes G of class C^2 on H^2 x H^2 x H^1 x H^1.
2. Its gradient at the circle (criticality: the coefficients of u and r must vanish on the closed form (16)).
3. The constant 8 x 8 Hessian M of L and the Hermitian 4 x 4 Fourier blocks H_n = V_n^* M V_n in (u, w, rho, theta).
4. A rigorous proof, at alpha_T = alpha_K = alpha_theta = 1/2 and lambda = 20 for Lk = 0, 1, -1, that
   (a) the scaled block S(t) = D(t) H_{1/t} D(t), D = diag(t^2, t^2, t, t), has positive leading principal minors for
       every t in [0, 1/2] (all n >= 2 and the limit n -> infinity); the minors are polynomials in t whose coefficients
       are enclosed in arb balls and positivity is shown by interval Horner evaluation with bisection;
   (b) the (rho, theta) block of H_1 and the (u, rho) block of H_0 are positive definite.
5. A cross-check of the eigenvalues of H_n against ``filament.hessian.mode_hessian`` (spectral grid N = 64, central
   differences with a Richardson step), and the coercivity ratios in the norm of the note (floating point, reported
   only as numbers computed, not as part of the proof).

The formulas are the paper's own (equations (4) and (16)). The ball arithmetic is that of Arb, through the arb type
of python-flint: F. Johansson, "Arb: efficient arbitrary-precision midpoint-radius interval arithmetic", IEEE
Transactions on Computers 66(8) (2017), doi:10.1109/TC.2017.2690633, the entry Johansson2017 of the paper.

What it reads: the package ``filament`` of this repository (for the cross-check). What it writes: ``run.txt`` beside it.
How it is run: ``python proofs/local-minimality/local_minimality.py`` from the root of the repository; it needs
sympy, numpy, scipy and python-flint, and takes about two minutes.

Guards: it stops with ``GuardError`` and writes no log when the circle is not critical, when L depends on phi or w,
when L is not quadratic in the top-order variables, when any minor is not proved positive, or when the exact and
finite-difference eigenvalues disagree by more than 1e-4.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import sympy as sp
from flint import arb, ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from filament.circle import Coefficients, equilibrium  # noqa: E402
from filament.hessian import Grid, mode_hessian  # noqa: E402
from filament.paths import GuardError  # noqa: E402

ctx.prec = 200
LOG: list[str] = []


def say(text: str) -> None:
    """Print a line and keep it for the log."""
    print(text)
    LOG.append(text)


PHI = sp.symbols("phi", real=True)
R, R0, LK, AT, AK, ATH, LAM = sp.symbols("R r0 Lk alpha_T alpha_K alpha_theta lambda", real=True)
JET = sp.symbols("U U1 U2 W W1 W2 Rr R1 TH1", real=True)
U, U1, U2, W, W1, W2, RR, R1, TH1 = JET


def integrand() -> sp.Expr:
    """The integrand of G in d phi as a function of phi and the jet symbols."""
    u, w, r, th = (sp.Function(name)(PHI) for name in "uwrt")
    g = sp.Matrix([R * (1 + u) * sp.cos(PHI), R * (1 + u) * sp.sin(PHI), R * w])
    gp = g.diff(PHI)
    sig = sp.sqrt(gp.dot(gp))
    tan = gp / sig
    tanp = tan.diff(PHI)
    z = sp.Matrix([0, 0, 1])
    e2 = (z - tan[2] * tan) / sp.sqrt(1 - tan[2] ** 2)
    e1 = e2.cross(tan)
    omega = e1.diff(PHI).dot(e2)
    lag = (AT * sig + AK * tanp.dot(tanp) / sig
           + ATH * (r.diff(PHI) ** 2 + r ** 2 * (th.diff(PHI) + omega) ** 2) / sig
           + LAM / 4 * (r ** 2 - 1) ** 2 * sig)
    for a, b in [(u.diff(PHI, 2), U2), (u.diff(PHI), U1), (w.diff(PHI, 2), W2), (w.diff(PHI), W1),
                 (r.diff(PHI), R1), (th.diff(PHI), TH1), (u, U), (w, W), (r, RR)]:
        lag = lag.subs(a, b)
    return lag


def structure_checks(lag: sp.Expr) -> sp.Expr:
    """Step 1: no dependence on phi or w, and degree at most two in the top-order variables; returns L at phi = 0."""
    probe = {U: 0.03, U1: -0.02, U2: 0.05, W: 0.1, W1: 0.04, W2: -0.03, RR: 0.9, R1: 0.02, TH1: 1.1, R: 1.4,
             AT: 0.5, AK: 0.5, ATH: 0.5, LAM: 20}
    values = [float(sp.N(lag.subs(probe).subs(PHI, p), 30)) for p in (0, 0.7, 2.3, 4.1)]
    if max(values) - min(values) > 1e-12:
        raise GuardError(f"the integrand depends on phi: {values}")
    lag0 = lag.subs(PHI, 0)
    if lag0.has(W):
        raise GuardError("the integrand depends on w itself")
    top = [U2, W2, R1, TH1]
    for i, a in enumerate(top):
        for j in range(i, 4):
            for k in range(j, 4):
                if sp.simplify(sp.diff(lag0, a, top[j], top[k])) != 0:
                    raise GuardError(f"a third derivative in {a}, {top[j]}, {top[k]} does not vanish")
    say("Step 1. L is independent of phi (values at four angles agree to 1e-12) and of w, and every third derivative "
        "in (u'', w'', r', theta') vanishes identically: L is a quadratic polynomial in the top-order variables.")
    return lag0


def hessian(lag0: sp.Expr) -> tuple[list, sp.Matrix]:
    """Steps 2 and 3: the gradient and the Hessian of L at the circle, in the order (U, U1, U2, W1, W2, Rr, R1, TH1)."""
    order = [U, U1, U2, W1, W2, RR, R1, TH1]
    base = {U: 0, U1: 0, U2: 0, W1: 0, W2: 0, RR: R0, R1: 0, TH1: LK}
    grad = [sp.simplify(sp.diff(lag0, v).subs(base).subs(sp.Abs(R), R)) for v in order]
    mat = sp.Matrix(8, 8, lambda i, j: sp.simplify(sp.diff(lag0, order[i], order[j]).subs(base).subs(sp.Abs(R), R)))
    return grad, mat


def blocks(mat: sp.Matrix) -> sp.Matrix:
    """The Hermitian Fourier block H_n = V_n^* M V_n in the amplitudes (u, w, rho, theta) of exp(i n phi)."""
    n = sp.Symbol("n", positive=True)
    i = sp.I
    v = sp.Matrix([[1, 0, 0, 0], [i * n, 0, 0, 0], [-n ** 2, 0, 0, 0], [0, i * n, 0, 0], [0, -n ** 2, 0, 0],
                   [0, 0, 1, 0], [0, 0, i * n, 0], [0, 0, 0, i * n]])
    return sp.simplify(v.H * mat * v)


PARAMS = {AT: sp.Rational(1, 2), AK: sp.Rational(1, 2), ATH: sp.Rational(1, 2), LAM: 20}


def exact_circle(lk: int) -> tuple[sp.Expr, sp.Expr]:
    """R_* and r_0 of equation (16) at the parameters of Theorem 4.4, as exact algebraic numbers."""
    b = PARAMS[AK] + PARAMS[ATH] * lk ** 2
    disc = b ** 2 - 12 * PARAMS[AT] * PARAMS[ATH] ** 2 * lk ** 4 / PARAMS[LAM]
    r2 = (b + sp.sqrt(disc)) / (2 * PARAMS[AT])
    return sp.sqrt(r2), sp.sqrt(1 - 2 * PARAMS[ATH] * lk ** 2 / (PARAMS[LAM] * r2))


def to_arb(e: sp.Expr) -> arb:
    """An arb ball that contains the exact real algebraic number e (built from rationals, sums, products, powers)."""
    e = sp.sympify(e)
    if e.is_Rational:
        return arb(e.p) / arb(e.q)
    if e.is_Add or e.is_Mul:
        out = arb(0) if e.is_Add else arb(1)
        for a in e.args:
            out = out + to_arb(a) if e.is_Add else out * to_arb(a)
        return out
    if e.is_Pow and e.exp.is_Rational:
        base = to_arb(e.base)
        if e.exp.q == 2:
            return base.sqrt() ** int(e.exp.p)
        if e.exp.q == 1:
            return base ** int(e.exp.p)
    raise GuardError(f"cannot enclose {e}")


def positive_on(coeffs: list, a: float, b: float, depth: int = 0) -> bool:
    """Whether the polynomial with arb coefficients (lowest first) is provably positive on [a, b], by bisection."""
    x = arb((a + b) / 2, (b - a) / 2)
    val = arb(0)
    for c in reversed(coeffs):
        val = val * x + c
    if val > 0:
        return True
    if depth > 40:
        return False
    m = (a + b) / 2
    return positive_on(coeffs, a, m, depth + 1) and positive_on(coeffs, m, b, depth + 1)


def real_enclosure(expr: sp.Expr, sub: dict) -> arb:
    """The arb enclosure of a minor at the circle; stops if its imaginary part does not vanish exactly."""
    val = sp.expand(expr.subs(sub))
    if sp.simplify(sp.im(val)) != 0:
        raise GuardError(f"a minor of a Hermitian block is not real: {val}")
    return to_arb(sp.re(val))


def prove(hn: sp.Matrix) -> None:
    """Step 4: the rigorous positivity of the blocks the proof needs, for Lk = 0, 1, -1."""
    n, t = sp.Symbol("n", positive=True), sp.Symbol("t", positive=True)
    scale = sp.diag(t ** 2, t ** 2, t, t)
    for lk in (0, 1, -1):
        rv, r0v = exact_circle(lk)
        h = hn.subs({LK: lk, **PARAMS})
        s = sp.expand(scale * h.subs(n, 1 / t) * scale)
        sub = {R: rv, R0: r0v}
        say(f"Step 4, Lk = {lk}: R_* = {sp.N(rv, 15)}, r_0 = {sp.N(r0v, 15)} (exact: R_* = {rv}, r_0 = {r0v}).")
        for k in range(1, 5):
            poly = sp.Poly(sp.expand(sp.simplify(s[:k, :k].det())), t)
            coeffs = [real_enclosure(c, sub) for c in poly.all_coeffs()[::-1]]
            if not positive_on(coeffs, 0.0, 0.5):
                raise GuardError(f"leading minor {k} of S(t) not proved positive on [0, 1/2] for Lk = {lk}")
            say(f"  (a) leading minor {k} of S(t), a polynomial of degree {poly.degree()} in t = 1/n: proved positive "
                f"on [0, 1/2] (every n >= 2 and n -> infinity).")
        for name, blk in (("(rho, theta) block of H_1", h.subs(n, 1)[2:, 2:]),
                          ("(u, rho) block of H_0", h.subs(n, 0).extract([0, 2], [0, 2]))):
            minors = [real_enclosure(sp.simplify(blk[:k, :k].det()), sub) for k in (1, 2)]
            if not all(m > 0 for m in minors):
                raise GuardError(f"the {name} is not proved positive definite for Lk = {lk}")
            say(f"  (b) {name}: leading minors {', '.join(m.str(10) for m in minors)}; positive definite.")


def cross_check(hn: sp.Matrix) -> None:
    """Step 5: exact eigenvalues against the finite-difference Hessian, and the coercivity ratios (floating point)."""
    n = sp.Symbol("n", positive=True)
    f = sp.lambdify((n, R, R0, LK, AT, AK, ATH, LAM), hn, "numpy")
    c = Coefficients(0.5, 0.5, 0.5)
    grid = Grid(64)
    for lk in (0, 1, -1):
        rv, r0v = equilibrium(c, lk, 20.0)
        worst = 0.0
        for m in (0, 1, 2, 3, 5):
            ev = np.sort(np.linalg.eigvalsh(np.array(f(m, rv, r0v, lk, .5, .5, .5, 20.), dtype=complex)))
            ev = ev * np.pi * (2 if m == 0 else 1)
            exact = np.sort(np.concatenate([ev, [0.0] * 4] if m == 0 else [ev, ev]))
            fd = np.sort(np.linalg.eigvalsh(mode_hessian(grid, c, m, lk, 20.0)))
            worst = max(worst, float(np.max(np.abs(exact - fd))))
            if m == 1:
                say(f"Step 5, Lk = {lk}: eigenvalues of pi H_1: {np.round(ev, 6).tolist()} (two zeros: the four "
                    f"rigid motions that move the circle out of its plane or sideways).")
        if worst > 1e-4:
            raise GuardError(f"exact and finite-difference eigenvalues differ by {worst:.2e} for Lk = {lk}")
        say(f"  largest difference from the finite-difference Hessian (N = 64), modes 0, 1, 2, 3, 5: {worst:.1e}.")
        ratios = []
        for m in range(0, 3001):
            h = np.array(f(m, rv, r0v, lk, .5, .5, .5, 20.), dtype=complex)
            wgt = np.array([1 + m ** 4, 1 + m ** 4, 1 + m ** 2, 1 + m ** 2], float)
            idx = [0, 2] if m == 0 else ([2, 3] if m == 1 else [0, 1, 2, 3])
            blk = h[np.ix_(idx, idx)] / np.sqrt(np.outer(wgt[idx], wgt[idx]))
            ratios.append((float(np.linalg.eigvalsh(blk).min()), m))
        low = min(ratios)
        say(f"  coercivity ratio on the slice, least over n <= 3000: {low[0]:.6f} at n = {low[1]}; at n = 3000: "
            f"{ratios[-1][0]:.6f} (floating point, not part of the proof).")


def main() -> None:
    """Run the five steps and write run.txt."""
    lag0 = structure_checks(integrand())
    grad, mat = hessian(lag0)
    say("Step 2. Gradient of L at the circle, (U, U1, U2, W1, W2, r, r', theta'): " + str(grad))
    for lk in (0, 1, -1):
        rv, r0v = exact_circle(lk)
        for idx in (0, 5):
            val = sp.simplify(grad[idx].subs({LK: lk, R: rv, R0: r0v, **PARAMS}))
            if val != 0:
                raise GuardError(f"the circle Lk = {lk} is not critical: coefficient {idx} of the gradient is {val}")
    say("  The coefficients of U and r vanish exactly on the closed form (16) for Lk = 0, 1, -1; the others multiply "
        "derivatives of periodic functions and integrate to zero. Each circle is a critical point of G.")
    say("Step 3. Hessian M of L at the circle: " + str(mat.tolist()))
    hn = blocks(mat)
    say("  Fourier block H_n in (u, w, rho, theta): " + str(hn.tolist()))
    prove(hn)
    cross_check(hn)
    say("All guards passed.")
    (Path(__file__).with_name("run.txt")).write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
