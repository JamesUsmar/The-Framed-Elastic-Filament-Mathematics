"""Small fluctuations: characteristic speeds, the tuning conditions, and the negative-energy branch (note.md, Section C).

What it is for: obstruction 3 of Section 6 of the paper. F_C has no time, so every equation of motion below is a
MODELLING CHOICE. The script works out what each choice implies for small fluctuations, which is the only place a
"cone" could be read off from the model.

  C1  (symbolic) the quadratic Lagrangian of the covariant action of covariant.py about the straight static filament
      X = (t, y1, y2, s), V = (1 + rho)(cos theta, sin theta) in the plane normal to it; the symbol D(omega, k) of each
      of the four polarisations (y1, y2, rho, theta).
  C2  (symbolic) the family K of kinetic completions with the same static part,
        L2 = (mu/2)|y_t|^2 - a|y_tt|^2 + b|y_ts|^2 + (nu_rho/2) rho_t^2 + (nu_theta/2) theta_t^2 - (static part),
      its dispersion relations, its characteristic speeds from the top-degree part of the symbols, and the
      conditions on (mu, a, b, nu_rho, nu_theta) under which all polarisations share one speed c.
  C3  (symbolic) the conserved energy of the shape sector of family K (an identity checked for an arbitrary function
      y(t, s)), and its sign on each branch of plane waves: the massive branch of the covariant action has negative
      energy.
  C4  the quadratic Lagrangian of the covariant action about a circle of radius R, modulus r0 and linking number Lk,
      in the paper's polar chart (Proposition 4.5) with an orthonormal frame of the worldsheet's normal bundle:
      (symbolic, exact) the blocks R D_n(omega) = -R H_n + W K_n - 2 alpha_K W^2 diag(1,1,0,0), W = R^2 omega^2, for
      symbolic R, r0, Lk, n and coefficients, by exact second-order series arithmetic; the factorisation at Lk = 0
      for all coefficients, with the breathing mode W^2 = -1 and the discriminant of the (w, theta) cubic;
      (checks) the frame formula against covariant.pieces on a moving configuration, D_n(0) = -H_n against
      filament/minimality.py, the exact blocks against a finite-difference Hessian of the Lagrangian;
      (ball arithmetic, python-flint) for the three circles at the paper's parameters and every n <= N_MAX, the
      determinant as a polynomial in W with enclosed coefficients and the certification of non-real roots;
      (floating point) the roots themselves, growth rates, and the sign of the energy of each real mode.
  C5  (floating point) the same circles under second-order-in-time dynamics with constant inertia (model N):
      omega ~ n^2 for the shape modes and omega ~ n for the modes of the normal field.
  C6  (symbolic) the Einstein tensor of an arbitrary two-dimensional metric vanishes identically.

What it reads: covariant.py and b_boosted_circle.py (for the parameter reader) beside it; params/model.json;
filament/circle.py and filament/minimality.py (read only).
What it writes: nothing; it prints its report (kept in run.txt).
How it is run: python proofs/obstructions/3-lorentz/c_fluctuations.py      (under a minute)
It stops with an error when a check fails; a finding that is not a check (for example an unstable mode) is reported
and does not stop it. Nothing is drawn from a cited work.
"""
from __future__ import annotations

import os
import sys

import mpmath as mp
import numpy as np
import scipy.linalg as sla
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)
import covariant as cv  # noqa: E402
from b_boosted_circle import parameters  # noqa: E402
from filament import circle, minimality  # noqa: E402

N_MAX = 200          # every mode 0..N_MAX is examined in C4
JET = ('', '_t', '_s', '_tt', '_ts', '_ss')


class CheckFailed(RuntimeError):
    """Raised when a check of this script does not come out as note.md states."""


def require(cond: bool, what: str) -> None:
    """Stop unless the condition holds; print the check otherwise."""
    if not cond:
        raise CheckFailed(what)
    print(f"  ok  {what}")


# ----------------------------------------------------------------------------------------------------------------
# C1: the covariant action about the straight filament
# ----------------------------------------------------------------------------------------------------------------

def straight_symbols():
    """The jet symbols of the four fields y1, y2, rho, theta about the straight filament."""
    return {f: [sp.Symbol(f + j, real=True) for j in JET] for f in ('y1', 'y2', 'rho', 'theta')}


class Series2:
    """A quantity c0 + eps c1 + eps^2 c2 truncated after eps^2, with exact sympy coefficients.

    The jets of the fluctuation carry one factor eps each; running the Lagrangian of covariant.py on such quantities
    gives its expansion to second order exactly, without differentiating a large expression.
    """

    def __init__(self, c0, c1=0, c2=0):
        self.c = (sp.sympify(c0), sp.expand(c1), sp.expand(c2))

    @staticmethod
    def lift(x):
        """Turn a plain number or expression into a series with no eps."""
        return x if isinstance(x, Series2) else Series2(x)

    def __add__(self, o):
        o = Series2.lift(o)
        return Series2(*[p + q for p, q in zip(self.c, o.c)])

    __radd__ = __add__

    def __neg__(self):
        return Series2(*[-p for p in self.c])

    def __sub__(self, o):
        return self + (-Series2.lift(o))

    def __rsub__(self, o):
        return Series2.lift(o) + (-self)

    def __mul__(self, o):
        o = Series2.lift(o)
        a, b = self.c, o.c
        return Series2(a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[1] * b[1] + a[2] * b[0])

    __rmul__ = __mul__

    def inverse(self):
        """1 / (c0 + eps c1 + eps^2 c2) to second order; c0 must not vanish."""
        a = self.c
        return Series2(1 / a[0], -a[1] / a[0] ** 2, a[1] ** 2 / a[0] ** 3 - a[2] / a[0] ** 2)

    def __truediv__(self, o):
        return self * Series2.lift(o).inverse()

    def __rtruediv__(self, o):
        return Series2.lift(o) * self.inverse()

    def __pow__(self, n):
        if n != 2:
            raise CheckFailed("Series2 supports only the square")
        return self * self

    def sqrt(self):
        """The square root to second order; c0 must be positive."""
        a = self.c
        root = sp.sqrt(a[0])
        return Series2(root, a[1] / (2 * root), a[2] / (2 * root) - a[1] ** 2 / (8 * root ** 3))


def straight_lagrangian(js, a_t, a_k, a_th, lam):
    """The covariant Lagrangian on X = (t, y1, y2, s), W = (0, (1+rho) cos theta, (1+rho) sin theta, 0), to second order.

    Returns the Series2 whose coefficients are the background value, the part linear in the jets and the part
    quadratic in the jets.
    """
    def e(sym):
        """A jet as a first-order quantity."""
        return Series2(0, sym, 0)

    y1, y2, rh, th = js['y1'], js['y2'], js['rho'], js['theta']
    r = Series2(1, rh[0], 0)
    c, s = Series2(1, 0, -th[0] ** 2 / 2), Series2(0, th[0], 0)          # cos and sin of eps * theta
    xt, xs = [1, e(y1[1]), e(y2[1]), 0], [0, e(y1[2]), e(y2[2]), 1]
    xtt, xts, xss = [0, e(y1[3]), e(y2[3]), 0], [0, e(y1[4]), e(y2[4]), 0], [0, e(y1[5]), e(y2[5]), 0]
    w = [0, r * c, r * s, 0]
    wt = [0, e(rh[1]) * c - r * e(th[1]) * s, e(rh[1]) * s + r * e(th[1]) * c, 0]
    ws = [0, e(rh[2]) * c - r * e(th[2]) * s, e(rh[2]) * s + r * e(th[2]) * c, 0]
    return cv.lagrangian(xt, xs, xtt, xts, xss, w, wt, ws, a_t, a_k, a_th, lam, lambda z: Series2.lift(z).sqrt())


def quadratic_form(lag, flat):
    """The background value, the linear part and the Hessian in the jets of a Series2 Lagrangian."""
    c0, c1, c2 = [sp.expand(sp.simplify(c)) for c in lag.c]
    n = len(flat)
    q = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            q[i, j] = q[j, i] = sp.simplify(sp.diff(c2, flat[i], flat[j]))
    if sp.expand(c2 - sum(q[i, j] * flat[i] * flat[j] for i in range(n) for j in range(n)) / 2) != 0:
        raise CheckFailed("the second-order part of the Lagrangian is not a quadratic form in the jets")
    return c0, c1, q


def plane_wave_symbol(q, fields, omega, k):
    """D(omega, k) = V^* Q V for f = Re(amplitude * exp(i(k s - omega t))), one column of V for each field."""
    col = sp.Matrix([1, -sp.I * omega, sp.I * k, -omega ** 2, omega * k, -k ** 2])
    v = sp.zeros(6 * len(fields), len(fields))
    for a in range(len(fields)):
        v[6 * a:6 * a + 6, a] = col
    return (v.H * q * v).applyfunc(sp.simplify)


def part_c1():
    """C1: symbols of the covariant action about the straight filament."""
    print("C1  covariant action about the straight static filament (symbolic)")
    a_t, a_k, a_th, lam = sp.symbols('alpha_T alpha_K alpha_theta lambda', positive=True)
    js = straight_symbols()
    fields = list(js)
    flat = [s for f in fields for s in js[f]]
    lag = straight_lagrangian(js, a_t, a_k, a_th, lam)
    c0, c1, q = quadratic_form(lag, flat)
    require(sp.simplify(c0 + a_t) == 0, "background value L = -alpha_T (tension of the straight filament)")
    require(c1 == 0, "the part of L linear in the jets vanishes at the background: it is a solution")
    om, k = sp.symbols('omega k', real=True)
    d = plane_wave_symbol(q, fields, om, k)
    x = sp.Symbol('x')          # x stands for omega^2 - k^2
    expect = sp.diag(a_t * x - 2 * a_k * x ** 2, a_t * x - 2 * a_k * x ** 2, 2 * a_th * x - 2 * lam, 2 * a_th * x)
    diff = (d - expect.subs(x, om ** 2 - k ** 2)).applyfunc(sp.expand)
    require(diff == sp.zeros(4, 4),
            "D(omega,k) = diag(d_y, d_y, d_rho, d_theta), d_y = alpha_T x - 2 alpha_K x^2, d_rho = 2 alpha_theta x - 2 lambda, "
            "d_theta = 2 alpha_theta x, x = omega^2 - k^2")
    print("      branches: y: omega^2 = k^2 and omega^2 = k^2 + alpha_T/(2 alpha_K);  rho: omega^2 = k^2 + lambda/alpha_theta;"
          "  theta: omega^2 = k^2")
    print("      every symbol is a function of omega^2 - k^2 alone: one cone, the cone of the Minkowski metric put in by hand")
    return q, fields, flat


# ----------------------------------------------------------------------------------------------------------------
# C2 and C3: the family K of kinetic completions; tuning; energy
# ----------------------------------------------------------------------------------------------------------------

def part_c2():
    """C2: dispersion relations and characteristic speeds of the family K, and the single-speed conditions."""
    print("C2  the family K of kinetic completions with the static part of G (symbolic)")
    a_t, a_k, a_th, lam = sp.symbols('alpha_T alpha_K alpha_theta lambda', positive=True)
    mu, a, b, nr, nth, c = sp.symbols('mu a b nu_rho nu_theta c', positive=True)
    om, k = sp.symbols('omega k', positive=True)
    # symbols: L2 on Re(A exp(i(ks - omega t))) averages to |A|^2 d / 2 with d as below (same convention as C1 / 2)
    d_y = sp.Rational(1, 2) * mu * om ** 2 - a * om ** 4 + b * om ** 2 * k ** 2 - sp.Rational(1, 2) * a_t * k ** 2 - a_k * k ** 4
    d_rho = sp.Rational(1, 2) * nr * om ** 2 - a_th * k ** 2 - lam
    d_th = sp.Rational(1, 2) * nth * om ** 2 - a_th * k ** 2
    # (i) the covariant action is the member mu = alpha_T, a = alpha_K, b = 2 alpha_K, nu = 2 alpha_theta (c = 1)
    cov = {mu: a_t, a: a_k, b: 2 * a_k, nr: 2 * a_th, nth: 2 * a_th}
    x = om ** 2 - k ** 2
    require(sp.expand(d_y.subs(cov) - (a_t * x - 2 * a_k * x ** 2) / 2) == 0
            and sp.expand(d_rho.subs(cov) - (2 * a_th * x - 2 * lam) / 2) == 0
            and sp.expand(d_th.subs(cov) - a_th * x) == 0,
            "the covariant action of C1 is the member mu = alpha_T, a = alpha_K, b = 2 alpha_K, nu_rho = nu_theta = 2 alpha_theta")
    # (ii) second order in time with constant inertia (a = b = 0): no finite characteristic speed for the shape modes
    w2 = sp.solve(d_y.subs({a: 0, b: 0}), om ** 2)[0]
    require(sp.simplify(w2 - (a_t * k ** 2 + 2 * a_k * k ** 4) / mu) == 0,
            "a = b = 0: omega^2 = (alpha_T k^2 + 2 alpha_K k^4)/mu for the shape modes")
    vg = sp.diff(sp.sqrt(w2), k)
    require(sp.limit(vg / k, k, sp.oo) == 2 * sp.sqrt(2 * a_k / mu),
            "a = b = 0: group velocity ~ 2 k sqrt(2 alpha_K/mu), unbounded: the top-degree part of the symbol is -alpha_K k^4, "
            "with no omega in it, so the only characteristics are the lines t = const")
    require(sp.simplify(sp.solve(d_th, om ** 2)[0] - 2 * a_th * k ** 2 / nth) == 0
            and sp.simplify(sp.solve(d_rho, om ** 2)[0] - (2 * a_th * k ** 2 + 2 * lam) / nr) == 0,
            "normal field: omega^2 = 2 alpha_theta k^2/nu_theta (phase), omega^2 = (2 alpha_theta k^2 + 2 lambda)/nu_rho (modulus): "
            "speeds sqrt(2 alpha_theta/nu_theta) and sqrt(2 alpha_theta/nu_rho)")
    # (iii) a > 0: top-degree part -(a omega^4 - b omega^2 k^2 + alpha_K k^4); one double speed iff b^2 = 4 a alpha_K
    top = a * om ** 4 - b * om ** 2 * k ** 2 + a_k * k ** 4
    big_w = sp.Symbol('W')
    top_w = a * big_w ** 2 - b * big_w * k ** 2 + a_k * k ** 4
    require(sp.expand(top - top_w.subs(big_w, om ** 2)) == 0
            and sp.expand(sp.discriminant(top_w, big_w) - k ** 4 * (b ** 2 - 4 * a * a_k)) == 0,
            "a > 0: the two characteristic speeds squared are (b +- sqrt(b^2 - 4 a alpha_K))/(2a); they coincide iff b^2 = 4 a alpha_K")
    sol4 = sp.solve([sp.expand(top - a * (om ** 2 - c ** 2 * k ** 2) ** 2).coeff(om, 2), sp.expand(top - a * (om ** 2 - c ** 2 * k ** 2) ** 2).coeff(om, 0)],
                    [a, b], dict=True)
    require(len(sol4) == 1 and sp.simplify(sol4[0][a] - a_k / c ** 4) == 0 and sp.simplify(sol4[0][b] - 2 * a_k / c ** 2) == 0,
            "fourth order in time: the top-degree part is -a(omega^2 - c^2 k^2)^2 iff a = alpha_K/c^4 and b = 2 alpha_K/c^2")
    full4 = d_y.subs({a: a_k / c ** 4, b: 2 * a_k / c ** 2})
    xc = om ** 2 - c ** 2 * k ** 2
    require(sp.expand(full4.subs(mu, a_t / c ** 2) - (a_t * xc / (2 * c ** 2) - a_k * xc ** 2 / c ** 4)) == 0,
            "  and with mu = alpha_T/c^2 the whole symbol is a function of omega^2 - c^2 k^2: the covariant member, "
            "branches omega^2 = c^2 k^2 and omega^2 = c^2 k^2 + alpha_T c^2/(2 alpha_K)")
    # (iv) a = 0, b > 0 (second order in time, inertia of rotation of the tangent): omega^2 = (alpha_T k^2 + 2 alpha_K k^4)/(mu + 2 b k^2)
    w2r = sp.solve(d_y.subs(a, 0), om ** 2)[0]
    require(sp.simplify(w2r - (a_t * k ** 2 + 2 * a_k * k ** 4) / (mu + 2 * b * k ** 2)) == 0,
            "a = 0, b > 0: omega^2 = (alpha_T k^2 + 2 alpha_K k^4)/(mu + 2 b k^2); omega/k -> sqrt(alpha_K/b) as k -> infinity")
    require(sp.limit(w2r / k ** 2, k, sp.oo) == a_k / b, "  limit of omega^2/k^2 is alpha_K/b")
    tuned = {a: 0, b: a_k / c ** 2, mu: a_t / c ** 2}
    require(sp.simplify(w2r.subs(tuned) - c ** 2 * k ** 2) == 0,
            "TUNING (second order in time): a = 0, b = alpha_K/c^2, mu = alpha_T/c^2 gives omega^2 = c^2 k^2 exactly for the shape modes")
    require(sp.expand(d_y.subs(tuned) - (a_t / c ** 2 + 2 * a_k * k ** 2 / c ** 2) * (om ** 2 - c ** 2 * k ** 2) / 2) == 0,
            "  there the symbol factorises as (alpha_T + 2 alpha_K k^2)(omega^2 - c^2 k^2)/(2 c^2): an elliptic factor times the wave symbol")
    print("      with nu_rho = nu_theta = 2 alpha_theta/c^2 as well, all four polarisations then have the one speed c at linear order")
    print("      about the straight filament (five kinetic coefficients, four conditions, one free speed c).")
    return d_y, (mu, a, b), (a_t, a_k), (om, k)


def part_c3(d_y, kin, stat, wave):
    """C3: the conserved energy of the shape sector of family K and its sign on plane waves."""
    print("C3  the energy of the shape sector of family K (symbolic)")
    mu, a, b = kin
    a_t, a_k = stat
    om, k = wave
    t, s = sp.symbols('t s', real=True)
    y = sp.Function('y')(t, s)
    yt, ys, ytt, yts, yss = sp.diff(y, t), sp.diff(y, s), sp.diff(y, t, 2), sp.diff(y, t, s), sp.diff(y, s, 2)
    half = sp.Rational(1, 2)
    lag = half * mu * yt ** 2 - a * ytt ** 2 + b * yts ** 2 - half * a_t * ys ** 2 - a_k * yss ** 2
    l_t, l_s, l_tt, l_ts, l_ss = mu * yt, -a_t * ys, -2 * a * ytt, 2 * b * yts, -2 * a_k * yss
    el = sp.diff(l_tt, t, 2) + sp.diff(l_ts, t, s) + sp.diff(l_ss, s, 2) - sp.diff(l_t, t) - sp.diff(l_s, s)
    energy = yt * (l_t - sp.diff(l_tt, t) - sp.diff(l_ts, s)) + ytt * l_tt - lag
    flux = yt * l_s + ytt * l_ts - yt * sp.diff(l_ss, s) + yts * l_ss
    require(sp.expand(sp.diff(energy, t) + sp.diff(flux, s) + yt * el) == 0,
            "identity d_t(energy density) + d_s(flux) = -y_t * (Euler-Lagrange expression), for an arbitrary y(t, s)")
    amp = sp.Symbol('A', positive=True)
    wave_y = amp * sp.cos(k * s - om * t)
    e_wave = energy.subs(y, wave_y).doit()
    mean = sp.simplify(sp.integrate(sp.expand(e_wave.subs(t, 0)), (s, 0, 2 * sp.pi / k)) * k / (2 * sp.pi))
    require(sp.simplify(mean - amp ** 2 * (om * sp.diff(d_y, om) - d_y) / 2) == 0,
            "mean energy density of y = A cos(ks - omega t) is (A^2/2)(omega dD/d omega - D), D the symbol of C2; "
            "on a solution D = 0, so its sign is the sign of omega dD/d omega")
    # the covariant member, c = 1
    cov = {mu: a_t, a: a_k, b: 2 * a_k}
    m2 = a_t / (2 * a_k)
    e_massless = sp.simplify(mean.subs(cov).subs(om, k))
    e_massive = sp.simplify(mean.subs(cov).subs(om, sp.sqrt(k ** 2 + m2)))
    require(sp.simplify(e_massless - amp ** 2 * a_t * k ** 2 / 2) == 0,
            "covariant member, branch omega^2 = k^2: mean energy density = +alpha_T A^2 k^2 / 2 > 0")
    require(sp.simplify(e_massive + amp ** 2 * a_t * (k ** 2 + m2) / 2) == 0,
            "covariant member, branch omega^2 = k^2 + alpha_T/(2 alpha_K): mean energy density = -alpha_T A^2 omega^2 / 2 < 0")
    c = sp.Symbol('c', positive=True)
    tuned = {a: 0, b: a_k / c ** 2, mu: a_t / c ** 2}
    e_tuned = sp.simplify(mean.subs(tuned).subs(om, c * k))
    require(sp.simplify(e_tuned - amp ** 2 * k ** 2 * (a_t + 2 * a_k * k ** 2) / 2) == 0,
            "tuned second-order member: mean energy density = A^2 k^2 (alpha_T + 2 alpha_K k^2)/2 > 0 on its only branch")


# ----------------------------------------------------------------------------------------------------------------
# C4: the covariant action about the circles
# ----------------------------------------------------------------------------------------------------------------

FIELDS = ('u', 'w', 'rho', 'theta')


def cross3(p, q):
    """The vector product of two 3-vectors."""
    return [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]]


def dot3(p, q):
    """The Euclidean product of two 3-vectors."""
    return p[0] * q[0] + p[1] * q[1] + p[2] * q[2]


def spatial_frame(g, dgs, sqrt):
    """T, e1, e2 of Proposition 4.5 for the tangent direction g, and the derivatives of e1 along the given dg's.

    e2 is the vertical projected onto the plane normal to g and normalised, e1 = T x e2. For each dg in ``dgs`` (the
    derivative of g along some parameter) the derivative of e1 is returned, by the product rule written out.
    """
    norm = sqrt(dot3(g, g))
    tan = [c / norm for c in g]
    s2 = 1 - tan[2] * tan[2]
    s1 = sqrt(s2)
    e2 = [-tan[2] * tan[0] / s1, -tan[2] * tan[1] / s1, s2 / s1]
    e1 = cross3(tan, e2)
    de1s = []
    for dg in dgs:
        proj = dot3(tan, dg)
        dtan = [(dg[i] - tan[i] * proj) / norm for i in range(3)]
        ds1 = -tan[2] * dtan[2] / s1                                   # derivative of sqrt(1 - T_z^2)
        raw = [-tan[2] * tan[0], -tan[2] * tan[1], s2]
        draw = [-dtan[2] * tan[0] - tan[2] * dtan[0], -dtan[2] * tan[1] - tan[2] * dtan[1], -2 * tan[2] * dtan[2]]
        de2 = [draw[i] / s1 - raw[i] * ds1 / s2 for i in range(3)]
        dc1, dc2 = cross3(dtan, e2), cross3(tan, de2)
        de1s.append([dc1[i] + dc2[i] for i in range(3)])
    return tan, e1, e2, de1s


def circle_lagrangian(jet, cphi, sphi, big_r, r0, lk, par, sqrt, parts=False):
    """The covariant Lagrangian per dt dphi in the chart about the circle, for any arithmetic (mpmath or Series2).

    The chart: X = (t, R(1+u) cos phi, R(1+u) sin phi, R w), with u, w, rho, theta functions of (t, phi); the
    worldsheet parameters are (t, phi), so the static gauge and the polar angle fix the reparametrisations.
    The normal field is V = r (cos psi E1 + sin psi E2), r = r0 + rho, psi = Lk phi + theta, where (E1, E2) is the
    Minkowski-orthonormal frame of the worldsheet's normal plane obtained by projecting (0, e1), (0, e2) with P and
    applying Gram-Schmidt, (e1, e2) being the frame of Proposition 4.5. On a static configuration E_i = (0, e_i),
    so the chart is the paper's. In an orthonormal frame of the normal bundle,
        h^{ab} D_aV.D_bV = h^{ab} [ r_a r_b + r^2 (psi_a + omega_a)(psi_b + omega_b) ],  omega_a = E2 . d_a E1,  V.V = r^2,
    and omega_a = E2 . [ (0, d_a e1) - h^{cd} X_ca (X_d . (0, e1)) ] / |P(0, e1)|, because E2 is normal to the
    worldsheet and to E1. ``check_frame_formula`` tests this against covariant.pieces on a moving configuration.

    ``jet`` maps each of u, w, rho, theta to its six jets (f, f_t, f_s, f_tt, f_ts, f_ss), s standing for phi.
    With parts=True the pieces (-det h, H.H, DD, V.V) are returned instead of L.
    """
    u, w, rh, th = jet['u'], jet['w'], jet['rho'], jet['theta']
    c, s = cphi, sphi
    one_u = 1 + u[0]
    xt = [1, big_r * u[1] * c, big_r * u[1] * s, big_r * w[1]]
    xs = [0, big_r * (u[2] * c - one_u * s), big_r * (u[2] * s + one_u * c), big_r * w[2]]
    xtt = [0, big_r * u[3] * c, big_r * u[3] * s, big_r * w[3]]
    xts = [0, big_r * (u[4] * c - u[1] * s), big_r * (u[4] * s + u[1] * c), big_r * w[4]]
    xss = [0, big_r * (u[5] * c - 2 * u[2] * s - one_u * c), big_r * (u[5] * s + 2 * u[2] * c - one_u * s), big_r * w[5]]
    det, (itt, its, iss), proj = cv.geometry(xt, xs)
    k_tt, k_ts, k_ss = proj(xtt), proj(xts), proj(xss)
    h_vec = [itt * k_tt[i] + 2 * its * k_ts[i] + iss * k_ss[i] for i in range(4)]
    hh = cv.mdot(h_vec, h_vec)
    _, e1, e2, (de1_t, de1_s) = spatial_frame(xs[1:], [xts[1:], xss[1:]], sqrt)
    n1, n2 = proj([0] + e1), proj([0] + e2)
    len1 = sqrt(cv.mdot(n1, n1))
    big_e1 = [x / len1 for x in n1]
    overlap = cv.mdot(n2, big_e1)
    n2p = [n2[i] - overlap * big_e1[i] for i in range(4)]
    len2 = sqrt(cv.mdot(n2p, n2p))
    big_e2 = [x / len2 for x in n2p]
    at, as_ = cv.mdot(xt, [0] + e1), cv.mdot(xs, [0] + e1)
    ct, cs = itt * at + its * as_, its * at + iss * as_                    # h^{cd} (X_d . (0, e1))
    om_t = cv.mdot(big_e2, [([0] + de1_t)[i] - ct * xtt[i] - cs * xts[i] for i in range(4)]) / len1
    om_s = cv.mdot(big_e2, [([0] + de1_s)[i] - ct * xts[i] - cs * xss[i] for i in range(4)]) / len1
    r = r0 + rh[0]
    pt, ps = th[1] + om_t, lk + th[2] + om_s
    dd = (itt * (rh[1] * rh[1] + r * r * pt * pt) + 2 * its * (rh[1] * rh[2] + r * r * pt * ps)
          + iss * (rh[2] * rh[2] + r * r * ps * ps))
    if parts:
        return {'mdet': -det, 'HH': hh, 'DD': dd, 'VV': r * r}
    dens = par[0] + par[1] * hh + par[2] * dd + par[3] * (r * r - 1) * (r * r - 1) / 4
    return -sqrt(-det) * dens


def check_frame_formula():
    """The frame formula of ``circle_lagrangian`` against covariant.pieces on a moving, non-symmetric configuration.

    The fields are trigonometric polynomials of (t, phi); V is built numerically as r(cos psi E1 + sin psi E2), its
    derivatives are taken by mpmath's numerical differentiation, and covariant.pieces is applied to the result.
    """
    mp.mp.dps = 40
    big_r, r0, lk = mp.mpf('1.3'), mp.mpf('0.9'), 1
    amp = {'u': ('0.11', 1, '0.7'), 'w': ('0.09', 2, '0.4'), 'rho': ('0.07', 1, '1.1'), 'theta': ('0.13', 3, '0.5')}

    def field_jets(t, ph):
        """The six jets of each field f = a sin(m phi + c t + 0.2) at (t, phi)."""
        out = {}
        for name, (a, m, cc) in amp.items():
            a, cc = mp.mpf(a), mp.mpf(cc)
            arg = m * ph + cc * t + mp.mpf('0.2')
            sn, cs = mp.sin(arg), mp.cos(arg)
            out[name] = [a * sn, a * cc * cs, a * m * cs, -a * cc * cc * sn, -a * cc * m * sn, -a * m * m * sn]
        return out

    def config(t, ph):
        """X jets and the vector V at (t, phi), built with the same frame as ``circle_lagrangian``."""
        j = field_jets(t, ph)
        u, w, rh, th = j['u'], j['w'], j['rho'], j['theta']
        c, s = mp.cos(ph), mp.sin(ph)
        xt = [1, big_r * u[1] * c, big_r * u[1] * s, big_r * w[1]]
        xs = [0, big_r * (u[2] * c - (1 + u[0]) * s), big_r * (u[2] * s + (1 + u[0]) * c), big_r * w[2]]
        _, _, proj = cv.geometry(xt, xs)
        _, e1, e2, _ = spatial_frame(xs[1:], [], mp.sqrt)
        n1, n2 = proj([0] + e1), proj([0] + e2)
        len1 = mp.sqrt(cv.mdot(n1, n1))
        big_e1 = [x / len1 for x in n1]
        n2p = [n2[i] - cv.mdot(n2, big_e1) * big_e1[i] for i in range(4)]
        len2 = mp.sqrt(cv.mdot(n2p, n2p))
        big_e2 = [x / len2 for x in n2p]
        psi = lk * ph + th[0]
        r = r0 + rh[0]
        return j, [r * (mp.cos(psi) * big_e1[i] + mp.sin(psi) * big_e2[i]) for i in range(4)]

    t0, p0 = mp.mpf('0.37'), mp.mpf('1.21')
    j, v = config(t0, p0)
    vt = [mp.diff(lambda t, i=i: config(t, p0)[1][i], t0) for i in range(4)]
    vs = [mp.diff(lambda p, i=i: config(t0, p)[1][i], p0) for i in range(4)]
    u, w = j['u'], j['w']
    c, s = mp.cos(p0), mp.sin(p0)
    xt = [1, big_r * u[1] * c, big_r * u[1] * s, big_r * w[1]]
    xs = [0, big_r * (u[2] * c - (1 + u[0]) * s), big_r * (u[2] * s + (1 + u[0]) * c), big_r * w[2]]
    xtt = [0, big_r * u[3] * c, big_r * u[3] * s, big_r * w[3]]
    xts = [0, big_r * (u[4] * c - u[1] * s), big_r * (u[4] * s + u[1] * c), big_r * w[4]]
    xss = [0, big_r * (u[5] * c - 2 * u[2] * s - (1 + u[0]) * c), big_r * (u[5] * s + 2 * u[2] * c - (1 + u[0]) * s), big_r * w[5]]
    ref = cv.pieces(xt, xs, xtt, xts, xss, v, vt, vs)
    got = circle_lagrangian(j, c, s, big_r, r0, lk, None, mp.sqrt, parts=True)
    worst = max(abs(ref[k] - got[k]) for k in ('mdet', 'HH', 'DD', 'VV'))
    require(worst < mp.mpf(10) ** (-25),
            f"frame formula for -det h, H.H, DD, V.V agrees with covariant.pieces on a moving configuration (largest difference {float(worst):.1e}; DD = {float(ref['DD']):.6f})")


def hessian_at_circle(radius, r0, lk, par, phi):
    """The value, the gradient and the Hessian of the Lagrangian in the 24 jets at the circle, by central differences."""
    mp.mp.dps = 40
    step = mp.mpf(10) ** (-9)
    cphi, sphi = mp.cos(mp.mpf(phi)), mp.sin(mp.mpf(phi))
    pars = [mp.mpf(par[k]) for k in ('alpha_T', 'alpha_K', 'alpha_theta', 'lambda')]
    n = 24

    def val(shifts):
        """The Lagrangian with the listed (index, multiple of step) shifts applied to the zero jets."""
        j = [mp.mpf(0)] * n
        for i, m in shifts:
            j[i] += m * step
        jet = {name: j[6 * a:6 * a + 6] for a, name in enumerate(FIELDS)}
        return circle_lagrangian(jet, cphi, sphi, mp.mpf(radius), mp.mpf(r0), lk, pars, mp.sqrt)

    base = val([])
    grad = np.zeros(n)
    q = np.zeros((n, n))
    for i in range(n):
        plus, minus = val([(i, 1)]), val([(i, -1)])
        grad[i] = float((plus - minus) / (2 * step))
        q[i, i] = float((plus - 2 * base + minus) / step ** 2)
        for j in range(i + 1, n):
            q[i, j] = q[j, i] = float((val([(i, 1), (j, 1)]) - val([(i, 1), (j, -1)]) - val([(i, -1), (j, 1)])
                                       + val([(i, -1), (j, -1)])) / (4 * step ** 2))
    return float(base), grad, q


def mode_blocks(q, n):
    """C0..C4 with D_n(omega) = sum_k omega^k C_k, for amplitudes of exp(i(n phi - omega t)), from a numerical Hessian."""
    v = [np.zeros((24, 4), dtype=complex) for _ in range(3)]
    for a in range(4):
        v[0][6 * a + 0, a], v[0][6 * a + 2, a], v[0][6 * a + 5, a] = 1, 1j * n, -n * n
        v[1][6 * a + 1, a], v[1][6 * a + 4, a] = -1j, n
        v[2][6 * a + 3, a] = -1
    out = []
    for power in range(5):
        c = np.zeros((4, 4), dtype=complex)
        for i in range(3):
            j = power - i
            if 0 <= j <= 2:
                c += v[i].conj().T @ q @ v[j]
        out.append(c)
    return out


def symbolic_blocks():
    """D_n(omega) of the covariant action about a circle of radius R with modulus r0 and linking number Lk, exactly.

    Runs ``circle_lagrangian`` in Series2 arithmetic at phi = 0 with every parameter a symbol, so that the result is
    the exact expansion of the Lagrangian to second order in the 24 jets. Returns the background value, the linear
    part, the 4 x 4 matrix R * D_n(omega) in the amplitudes (u, w, rho, theta) of exp(i(n phi - omega t)), written
    in W = R^2 omega^2, and the symbols. The dependence on phi was removed by the choice of chart; ``part_c4``
    checks that numerically at two other angles.
    """
    syms = {n: [sp.Symbol(n + j, real=True) for j in JET] for n in FIELDS}
    jet = {n: [Series2(0, x, 0) for x in syms[n]] for n in FIELDS}
    big_r, r0 = sp.symbols('R r0', positive=True)
    lk = sp.Symbol('Lk', real=True)
    par = sp.symbols('alpha_T alpha_K alpha_theta lambda', positive=True)
    lag = circle_lagrangian(jet, 1, 0, big_r, r0, lk, par, lambda z: Series2.lift(z).sqrt())
    flat = [x for n in FIELDS for x in syms[n]]
    c0, c1, q = quadratic_form(lag, flat)
    om, n, big_w = sp.symbols('omega n W', real=True)
    d = plane_wave_symbol(q, list(FIELDS), om, n)
    require((d - d.subs(om, -om)).applyfunc(sp.expand) == sp.zeros(4, 4),
            "D_n(omega) is even in omega (time-reversal invariance): a polynomial in omega^2")
    rd = (big_r * d).applyfunc(lambda e: sp.expand(sp.expand(e).subs(om, sp.sqrt(big_w) / big_r)))
    return c0, c1, rd, syms, (big_r, r0, lk, par, n, big_w)


def stated_blocks(sy):
    """R * D_n as note.md states it, entry by entry; ``part_c4`` requires it to equal the computed matrix."""
    big_r, r0, lk, (a_t, a_k, a_th, lam), n, big_w = sy
    e_dens = a_t + lam * (r0 ** 2 - 1) ** 2 / 4            # alpha_T plus the potential: the 'pot' of minimality.py is lam (r0^2-1)^2
    inertia = lk ** 2 * a_th * r0 ** 2 + big_r ** 2 * e_dens
    h_uu = (8 * lk ** 2 * a_th * r0 ** 2 - 4 * lk ** 2 * a_th * n ** 2 * r0 ** 2 + 4 * big_r ** 2 * e_dens * n ** 2
            + 8 * a_k * n ** 4 - 20 * a_k * n ** 2 + 8 * a_k) / 4
    h_ww = n ** 2 * (-4 * lk ** 2 * a_th * r0 ** 2 + 4 * big_r ** 2 * e_dens + 8 * a_k * n ** 2 - 12 * a_k + 8 * a_th * r0 ** 2) / 4
    h_rr = 2 * lk ** 2 * a_th + big_r ** 2 * lam * (3 * r0 ** 2 - 1) + 2 * a_th * n ** 2
    i = sp.I
    m = sp.zeros(4, 4)
    m[0, 0] = -h_uu + big_w * (inertia + a_k * (4 * n ** 2 - 1)) - 2 * a_k * big_w ** 2
    m[1, 1] = -h_ww + big_w * (inertia + a_k * (4 * n ** 2 + 1)) - 2 * a_k * big_w ** 2
    m[2, 2] = -h_rr + 2 * a_th * big_w
    m[3, 3] = -2 * a_th * r0 ** 2 * (n ** 2 - big_w)
    m[0, 1] = 2 * i * lk * a_th * n * r0 ** 2 * (n ** 2 - 2 - big_w)
    m[0, 2] = -r0 * (-2 * lk ** 2 * a_th + big_r ** 2 * lam * (r0 ** 2 - 1))
    m[0, 3] = 2 * i * lk * a_th * n * r0 ** 2
    m[1, 2] = -4 * i * lk * a_th * n * r0
    m[1, 3] = 2 * a_th * n ** 2 * r0 ** 2
    m[2, 3] = -4 * i * lk * a_th * n * r0
    for p in range(4):
        for r in range(p):
            m[p, r] = sp.conjugate(m[r, p])
    return m


class BallBlocks:
    """R * D_n(W) at one circle with coefficients enclosed in balls (python-flint), and its determinant as a polynomial.

    Each entry of the stated matrix is a polynomial in (n, W) whose coefficients are exact algebraic numbers (rational
    for Lk = 0, in Q(sqrt(370), r_0) for Lk = +-1, times 1 or i). Each coefficient is evaluated once by sympy to 150
    digits and enclosed in a ball of radius 1e-140; everything after that is ball arithmetic at 500 bits.
    """

    def __init__(self, stated_exact, n_sym, w_sym):
        import flint
        self.flint = flint
        flint.ctx.prec = 500
        self.entries = [[self._terms(stated_exact[i, j], n_sym, w_sym) for j in range(4)] for i in range(4)]

    def _terms(self, expr, n_sym, w_sym):
        """The entry as a list of (power of n, power of W, ball) terms."""
        poly = sp.Poly(sp.expand(expr), n_sym, w_sym)
        out = []
        for (pn, pw), cf in poly.terms():
            re, im = sp.re(cf), sp.im(cf)
            ball = self.flint.acb(self.flint.arb(str(sp.N(re, 150)), '1e-140'), self.flint.arb(str(sp.N(im, 150)), '1e-140'))
            out.append((pn, pw, ball))
        return out

    def matrix(self, n):
        """The 4 x 4 matrix of acb_poly entries in W at the integer n."""
        fl = self.flint
        mat = []
        for row in self.entries:
            new_row = []
            for terms in row:
                cfs = [fl.acb(0), fl.acb(0), fl.acb(0)]
                for pn, pw, ball in terms:
                    cfs[pw] = cfs[pw] + ball * (fl.acb(n) ** pn)
                new_row.append(fl.acb_poly(cfs))
            mat.append(new_row)
        return mat

    def det(self, n):
        """det(R D_n) as an acb_poly in W, by cofactor expansion in ball arithmetic."""
        m = self.matrix(n)

        def det3(rows, cols):
            """The 3 x 3 minor on the given rows and columns."""
            r0_, r1_, r2_ = rows
            c0_, c1_, c2_ = cols
            return (m[r0_][c0_] * (m[r1_][c1_] * m[r2_][c2_] - m[r1_][c2_] * m[r2_][c1_])
                    - m[r0_][c1_] * (m[r1_][c0_] * m[r2_][c2_] - m[r1_][c2_] * m[r2_][c0_])
                    + m[r0_][c2_] * (m[r1_][c0_] * m[r2_][c1_] - m[r1_][c1_] * m[r2_][c0_]))

        total = self.flint.acb_poly([0])
        for j in range(4):
            cols = [c for c in range(4) if c != j]
            term = m[0][j] * det3((1, 2, 3), cols)
            total = total + term if j % 2 == 0 else total - term
        return total


def approximate_roots(det_poly):
    """The roots W of the determinant from the midpoints of its real coefficients, by mpmath at 60 digits."""
    mp.mp.dps = 60
    coeffs = [mp.mpf(det_poly[k].real.mid().str(70, radius=False)) for k in range(det_poly.degree(), -1, -1)]
    scale = max(abs(c) for c in coeffs)
    while coeffs and abs(coeffs[0]) < scale * mp.mpf(10) ** (-100):
        coeffs = coeffs[1:]
    return list(mp.polyroots(coeffs, maxsteps=2000, extraprec=600))


def certified_non_real(det_poly):
    """How many root balls of the determinant certainly have a non-zero imaginary part; -1 if isolation fails.

    acb_poly.roots returns one ball for each root of a square-free polynomial and raises an error otherwise (for
    example at n = 0 and n = 1, where W = 0 is a multiple root because of the zero modes).
    """
    try:
        balls = det_poly.roots()
    except ValueError:
        return -1
    return sum(1 for z in balls if not z.imag.contains(0))


def exact_equilibrium(lk, par):
    """R_* and r_0 of Theorem 4.1 as exact algebraic numbers, for exact rational parameters."""
    a_t, a_k, a_th, lam = [sp.nsimplify(par[k]) for k in ('alpha_T', 'alpha_K', 'alpha_theta', 'lambda')]
    b = a_k + a_th * lk ** 2
    disc = b ** 2 - 12 * a_t * a_th ** 2 * lk ** 4 / lam
    r2 = (b + sp.sqrt(disc)) / (2 * a_t)
    return sp.sqrt(r2), sp.sqrt(1 - 2 * a_th * lk ** 2 / (lam * r2)), (a_t, a_k, a_th, lam)


def lk0_closed_forms(stated, sy):
    """Exact statements about the circle with Lk = 0, for all positive coefficients (symbolic)."""
    big_r, r0, lk_s, (a_t, a_k, a_th, lam), n, big_w = sy
    print("\n  Lk = 0, any alpha_T, alpha_K, alpha_theta, lambda > 0 (R_*^2 = alpha_K/alpha_T, r_0 = 1): exact factorisation")
    d0 = stated.subs({lk_s: 0, r0: 1, big_r: sp.sqrt(a_k / a_t)}).applyfunc(sp.expand)
    require(all(d0[i, j] == 0 for i, j in [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3)]),
            "the blocks decouple into u, rho and (w, theta)")
    require(sp.expand(d0[0, 0] + 2 * a_k * (big_w ** 2 - 2 * n ** 2 * big_w + (n ** 2 - 1) ** 2)) == 0,
            "u: R D_uu = -2 alpha_K [W^2 - 2 n^2 W + (n^2 - 1)^2], roots W = n^2 +- sqrt(2 n^2 - 1); at n = 0, W^2 = -1")
    print("      so the breathing mode obeys R_*^4 d^4u/dt^4 + u = 0, with the growing solution exp(t/(sqrt(2) R_*)) cos(t/(sqrt(2) R_*))")
    require(sp.expand(d0[2, 2] + (2 * a_k * lam / a_t + 2 * a_th * n ** 2 - 2 * a_th * big_w)) == 0,
            "rho: R D_rhorho = 2 alpha_theta W - 2 alpha_theta n^2 - 2 lambda R_*^2: one real positive root, positive energy")
    z = sp.Symbol('z')
    block = d0[1, 1] * d0[3, 3] - d0[1, 3] * d0[3, 1]
    cubic = a_k * z ** 3 - a_k * z ** 2 - (2 * a_k - a_th) * n ** 2 * z + a_th * n ** 4
    require(sp.expand(block.subs(big_w, n ** 2 + z) + 4 * a_th * cubic) == 0,
            "(w, theta): det = -4 alpha_theta [alpha_K z^3 - alpha_K z^2 - (2 alpha_K - alpha_theta) n^2 z + alpha_theta n^4], z = W - n^2")
    quartic = (27 * a_k * a_th ** 2 * n ** 4 + (-32 * a_k ** 3 + 12 * a_k ** 2 * a_th - 6 * a_k * a_th ** 2 + 4 * a_th ** 3) * n ** 2
               - 4 * a_k ** 3 - a_k * a_th ** 2)
    require(sp.expand(sp.discriminant(cubic, z) + a_k * n ** 4 * quartic) == 0,
            "discriminant of the cubic = -alpha_K n^4 P(n), P = 27 alpha_K alpha_theta^2 n^4 + (-32 alpha_K^3 + 12 alpha_K^2 alpha_theta "
            "- 6 alpha_K alpha_theta^2 + 4 alpha_theta^3) n^2 - 4 alpha_K^3 - alpha_K alpha_theta^2")
    print("      P(n) > 0 for all large n whatever the coefficients (its leading coefficient is positive), and a cubic with negative")
    print("      discriminant has one real root and two non-real roots: the (w, theta) block has non-real omega^2 for all large n")
    m, zeta = sp.symbols('m zeta', positive=True)
    scaled = sp.expand(cubic.subs({z: m ** 4 * zeta, n: m ** 3}) / m ** 12)
    require(sp.expand(scaled - (a_k * zeta ** 3 - a_k * zeta ** 2 / m ** 4 - (2 * a_k - a_th) * zeta / m ** 2 + a_th)) == 0,
            "with z = n^(4/3) zeta the cubic is n^4 [alpha_K zeta^3 + alpha_theta - alpha_K zeta^2 n^(-4/3) - (2 alpha_K - alpha_theta) zeta n^(-2/3)]: "
            "as n -> infinity its roots tend to those of alpha_K zeta^3 + alpha_theta = 0")
    print("      hence Im W ~ (sqrt(3)/2)(alpha_theta/alpha_K)^(1/3) n^(4/3) and Im omega ~ (sqrt(3)/4)(alpha_theta/alpha_K)^(1/3) n^(1/3)/R_*: unbounded in n")
    half = sp.Rational(1, 2)
    require(sp.expand(8 * quartic.subs({a_k: half, a_th: half}) - (n ** 2 - 1) * (27 * n ** 2 + 5)) == 0,
            "at alpha_K = alpha_theta = 1/2: P(n) = (n^2 - 1)(27 n^2 + 5)/8 > 0 for every n >= 2: a non-real pair of roots W for every n >= 2")


def part_c4(par):
    """C4: fluctuations of the covariant action about the three circles."""
    print("C4  covariant action about the circles of Theorem 4.1")
    check_frame_formula()
    c0, c1, rd, syms, sy = symbolic_blocks()
    big_r, r0, lk_s, par_s, n_s, big_w = sy
    a_t, a_k, a_th, lam = par_s
    e_dens = a_t + lam * (r0 ** 2 - 1) ** 2 / 4
    require(sp.simplify(c0 + (big_r * e_dens + (a_k + lk_s ** 2 * a_th * r0 ** 2) / big_r)) == 0,
            "background: L = -[R(alpha_T + (lambda/4)(r0^2-1)^2) + (alpha_K + alpha_theta Lk^2 r0^2)/R], so 2 pi L = -E_Lk of Theorem 4.1")
    undiff = [syms[f][0] for f in FIELDS]
    lin = sp.Poly(c1, *[x for f in FIELDS for x in syms[f]])
    require(lin.coeff_monomial(syms['w'][0]) == 0 and lin.coeff_monomial(syms['theta'][0]) == 0
            and all(lin.coeff_monomial(syms[f][1]) == 0 for f in FIELDS),
            "linear part: no term in w, theta or in any first time derivative; the terms in derivatives of higher order integrate to zero")
    stated = stated_blocks(sy)
    require((rd - stated).applyfunc(sp.expand) == sp.zeros(4, 4),
            "R D_n(omega) equals the closed form stated in note.md, Section C4, entry by entry, for symbolic R, r0, Lk, n and coefficients")
    print("      R D_n = -R H_n + W K_n - 2 alpha_K W^2 diag(1,1,0,0),  W = R^2 omega^2")
    lk0_closed_forms(stated, sy)
    coeff = circle.Coefficients(par['alpha_T'], par['alpha_K'], par['alpha_theta'])
    f_num = sp.lambdify([n_s, big_w, big_r, r0, lk_s, a_t, a_k, a_th, lam], stated, 'numpy')
    f_dnum = sp.lambdify([n_s, big_w, big_r, r0, lk_s, a_t, a_k, a_th, lam], stated.diff(big_w), 'numpy')
    for lk in (0, 1, -1):
        radius_x, r0_x, par_x = exact_equilibrium(lk, par)
        radius, r0f = circle.equilibrium(coeff, lk, par['lambda'])
        subs = {big_r: radius_x, r0: r0_x, lk_s: lk, a_t: par_x[0], a_k: par_x[1], a_th: par_x[2], lam: par_x[3]}
        num_args = (radius, r0f, lk, par['alpha_T'], par['alpha_K'], par['alpha_theta'], par['lambda'])
        print(f"\n  Lk = {lk:+d} at the paper's parameters: R_* = {radius:.10f}, r_0 = {r0f:.10f}")
        require(abs(float(radius_x) - radius) < 1e-12 and abs(float(r0_x) - r0f) < 1e-12, "exact R_*, r_0 agree with filament/circle.py")
        require(sp.simplify(lin.coeff_monomial(undiff[0]).subs(subs)) == 0 and sp.simplify(lin.coeff_monomial(undiff[2]).subs(subs)) == 0,
                "the linear terms in u and rho vanish exactly at (R_*, r_0): the circle solves the equations of the covariant action")
        base, grad, q = hessian_at_circle(radius, r0f, lk, par, 0.3)
        base2, grad2, q2 = hessian_at_circle(radius, r0f, lk, par, 2.1)
        require(np.abs(q - q2).max() < 1e-12 and np.abs(grad - grad2).max() < 1e-12 and abs(base - base2) < 1e-12,
                "value, gradient and Hessian of L in the jets are the same at phi = 0.3 and phi = 2.1 (finite differences, 40 digits)")
        balls = BallBlocks(stated.subs(subs), n_s, big_w)
        worst_h, worst_fd = 0.0, 0.0
        unstable, certified, ghosts_total, n_roots, not_isolated = [], [], 0, 0, []
        rows = []
        for n in range(N_MAX + 1):
            h_n = minimality.block(coeff, lk, par['lambda'], n)
            c0n = np.array(f_num(n, 0.0, *num_args), dtype=complex) / radius
            worst_h = max(worst_h, float(np.abs(c0n + h_n).max() / (1 + n ** 4)))
            if n <= 12:
                blocks = mode_blocks(q, n)
                for wv in (0.0, 0.7, 3.1):
                    om2 = wv / radius ** 2
                    d_fd = blocks[0] + om2 * blocks[2] + om2 ** 2 * blocks[4]
                    d_ex = np.array(f_num(n, wv, *num_args), dtype=complex) / radius
                    worst_fd = max(worst_fd, float(np.abs(d_ex - d_fd).max() / (1 + n ** 4)))
                if max(np.abs(blocks[1]).max(), np.abs(blocks[3]).max()) > 1e-12:
                    raise CheckFailed(f"odd powers of omega in the finite-difference D_{n}")
            det = balls.det(n)
            roots = sorted(approximate_roots(det), key=lambda zz: (float(zz.real), float(zz.imag)))
            n_roots += len(roots)
            tol = mp.mpf(10) ** (-15) * max(1, n * n)
            kinds = []
            bad = []
            for zz in roots:
                if abs(zz.imag) > tol:
                    kinds.append('c')
                    bad.append(zz)
                elif abs(zz.real) <= tol:
                    kinds.append('0')
                elif zz.real < 0:
                    kinds.append('n')
                    bad.append(zz)
                else:
                    mat = np.array(f_num(n, float(zz.real), *num_args), dtype=complex)
                    dmat = np.array(f_dnum(n, float(zz.real), *num_args), dtype=complex)
                    _, _, vh = np.linalg.svd(mat)
                    x = vh[-1].conj()
                    sg = float(np.real(x.conj() @ dmat @ x))
                    kinds.append('+' if sg > 0 else 'g')
                    ghosts_total += sg < 0
            if bad:
                unstable.append((n, max(abs(float(mp.sqrt(zz).imag)) for zz in bad) / radius))
                cert = certified_non_real(det)
                if cert > 0:
                    certified.append(n)
                else:
                    not_isolated.append(n)
            if n <= 8 or n in (12, 20, 50, 100, 200):
                rows.append((n, roots, ''.join(kinds), tol))
        require(worst_h < 1e-12, f"D_n(0) = -H_n of filament/minimality.py for n = 0..{N_MAX} (largest difference / (1 + n^4): {worst_h:.1e})")
        require(worst_fd < 1e-10, f"the exact blocks agree with the finite-difference Hessian of the Lagrangian for n = 0..12 ({worst_fd:.1e})")
        print("    n   roots W = R^2 omega^2 of det D_n = 0 (a complex pair is shown once, as re+-im i)")
        print("        kinds in the same order: + positive energy, g negative energy, c complex, 0 zero mode, n negative")
        for n, roots, kinds, tol in rows:
            txt = []
            for zz in roots:
                if abs(zz.imag) > tol:
                    if zz.imag > 0:
                        txt.append(f"{float(zz.real):.5f}+-{float(zz.imag):.5f}i")
                else:
                    txt.append(f"{float(zz.real):.5f}")
            print(f"  {n:4d}  " + '  '.join(txt) + f"     {kinds}")
        if unstable:
            worst = max(unstable, key=lambda r: r[1])
            ns = [r[0] for r in unstable]
            stable_ns = [n for n in range(N_MAX + 1) if n not in ns]
            print(f"    FINDING: omega^2 is not real and non-negative for {len(unstable)} of the modes n = 0..{N_MAX}; "
                  f"the modes without such a root: n = {stable_ns}")
            print(f"             a non-real root is certified in ball arithmetic for {len(certified)} of these modes; not isolated "
                  f"(multiple root W = 0 or failure) for n = {not_isolated}")
            print("             growth rate Im omega: " + ', '.join(f"n={n}: {g:.4f}" for n, g in unstable if n in (0, 2, 3, 5, 10, 20, 50, 100, 200))
                  + f"; largest over n <= {N_MAX}: {worst[1]:.4f} at n = {worst[0]}")
            big = [zz for zz in rows[-1][1] if zz.imag > rows[-1][3]]
            if big:
                print(f"             Im W / n^(4/3) at n = {rows[-1][0]}: {float(big[-1].imag) / rows[-1][0] ** (4 / 3):.4f}"
                      + (f"   (limit for Lk = 0: sqrt(3)/2 (alpha_theta/alpha_K)^(1/3) = "
                         f"{np.sqrt(3) / 2 * (par['alpha_theta'] / par['alpha_K']) ** (1 / 3):.4f})" if lk == 0 else ""))
        else:
            print(f"    FINDING: all {n_roots} roots for n = 0..{N_MAX} are real and non-negative to 15 digits")
        print(f"             modes of real positive omega^2 with negative energy, n = 0..{N_MAX}: {ghosts_total}")


def part_c5(par):
    """C5: model N, second order in time with constant inertia, about the circles."""
    print("\nC5  model N about the circles: (mu R^2 u_tt, mu R^2 w_tt, nu rho_tt, nu r0^2 theta_tt) R = -H_n (u, w, rho, theta)")
    print("    with mu = alpha_T and nu = 2 alpha_theta (the low-velocity inertia of the covariant action; an illustrative choice)")
    coeff = circle.Coefficients(par['alpha_T'], par['alpha_K'], par['alpha_theta'])
    mu, nu = par['alpha_T'], 2 * par['alpha_theta']
    for lk in (0, 1):
        radius, r0 = circle.equilibrium(coeff, lk, par['lambda'])
        print(f"  Lk = {lk:+d}:   n    omega^2 (ascending)                                   shape: omega R^2/(n^2 sqrt(2 alpha_K/mu))   field: omega R/(n sqrt(2 alpha_theta/nu))")
        for n in (2, 5, 20, 100, 400):
            h_n = minimality.block(coeff, lk, par['lambda'], n)
            mass = np.diag([mu * radius ** 2, mu * radius ** 2, nu, nu * r0 ** 2]) * radius
            lam = np.sort(sla.eigh(h_n, mass, eigvals_only=True))
            if lam.min() <= 0:
                raise CheckFailed(f"model N: a non-positive omega^2 at n = {n}, Lk = {lk}")
            shape = np.sqrt(lam[2:]) * radius ** 2 / (n ** 2 * np.sqrt(2 * par['alpha_K'] / mu))
            field = np.sqrt(lam[:2]) * radius / (n * np.sqrt(2 * par['alpha_theta'] / nu))
            print(f"          {n:4d}  " + ' '.join(f"{v:14.4f}" for v in lam) + "     " + ' '.join(f"{v:.5f}" for v in shape)
                  + "     " + ' '.join(f"{v:.5f}" for v in field))
        print("    the two largest omega grow like n^2 (shape, no finite speed); the two smallest like n (normal field, one speed)")


def part_c6():
    """C6: the Einstein tensor of an arbitrary two-dimensional metric is zero."""
    print("\nC6  the Einstein tensor of an arbitrary metric in two dimensions (symbolic)")
    t, s = sp.symbols('t s', real=True)
    co = (t, s)
    g = sp.Matrix(2, 2, [sp.Function('A')(t, s), sp.Function('B')(t, s), sp.Function('B')(t, s), sp.Function('C')(t, s)])
    gi = g.inv()
    gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], co[c]) + sp.diff(g[d, c], co[b]) - sp.diff(g[b, c], co[d])) for d in range(2)) / 2
             for c in range(2)] for b in range(2)] for a in range(2)]

    def riem(a, b, c, d):
        """R^a_{bcd} of the metric g."""
        return (sp.diff(gam[a][b][d], co[c]) - sp.diff(gam[a][b][c], co[d])
                + sum(gam[a][c][e] * gam[e][b][d] - gam[a][d][e] * gam[e][b][c] for e in range(2)))

    ric = sp.Matrix(2, 2, lambda b, d: sum(riem(a, b, a, d) for a in range(2)))
    scal = sum(gi[b, d] * ric[b, d] for b in range(2) for d in range(2))
    ein = (ric - scal * g / 2).applyfunc(lambda e: sp.cancel(sp.together(sp.expand(e))))
    require(ein == sp.zeros(2, 2), "R_ab - (R/2) g_ab = 0 identically for g = [[A, B], [B, C]] with arbitrary functions A, B, C")


if __name__ == '__main__':
    print("c_fluctuations.py: fluctuations under added dynamics (every equation of motion here is a modelling choice)")
    params = parameters()
    print(f"parameters read from params/model.json: {params}")
    part_c1()
    out = part_c2()
    part_c3(*out)
    part_c4(params)
    part_c5(params)
    part_c6()
    print("\nall checks of c_fluctuations.py passed")
