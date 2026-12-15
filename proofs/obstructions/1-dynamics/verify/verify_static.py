"""Independent verification of the static and linearised claims of ``../note.md`` (obstruction 1, dynamics).

What it is for: an adversarial re-derivation, in fresh code that imports nothing from ``../dynamics.py`` or
``../geometry.py``, of (A) Lemma 1, the first variation of G = F_C at alpha_ex = 0, in an arbitrary parametrisation
and for admissible variations with tangential parts, by a five-point finite difference in the variation parameter (not
the complex-step method the attempt used); (B) the sign convention of the chart's frame used in Lemma 4a; (C) the
linearisation of the geometric L2 gradient flow mu V = -A_perp, nu zeta = -B at the circles Lk = 0, +1, -1, obtained by
differencing the right-hand side of the flow itself (not from the Hessian blocks), compared entry by entry with
M^{-1} H_n, H_n being ``filament.minimality.block`` and M the mass matrix of Lemma 4a; (D) the table of generalised
eigenvalues printed in the note; (E) symbolic checks with sympy of the closed form at Lk = 0, of the bound that gives
sigma_* = 1, and of the large-n constants.

Reads: ``filament/minimality.py`` and ``filament/circle.py`` (for H_n, R_*, r_0 only). Writes: nothing (prints a log;
``run_verify.txt`` beside this file is that log, redirected). Run: ``python proofs/obstructions/1-dynamics/verify/verify_static.py``
from the repository root. It stops with an AssertionError naming the check when any check fails.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import scipy.linalg as sla
import sympy as sp

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))
from filament import circle, minimality  # noqa: E402

AT = AK = ATH = 0.5
LAM = 20.0
COEF = circle.Coefficients(AT, AK, ATH)


def check(ok: bool, what: str) -> None:
    """Stop with an error naming the failed check."""
    if not ok:
        raise AssertionError("CHECK FAILED: " + what)


def d(f: np.ndarray) -> np.ndarray:
    """Spectral derivative along axis 0 of a real 2 pi-periodic sample (N, ...)."""
    n = f.shape[0]
    k = np.fft.fftfreq(n, 1.0 / n)
    if n % 2 == 0:
        k[n // 2] = 0.0
    shape = (n,) + (1,) * (f.ndim - 1)
    return np.real(np.fft.ifft(1j * k.reshape(shape) * np.fft.fft(f, axis=0), axis=0))


def dot(a, b):
    return np.einsum("...i,...i->...", a, b)


class Geo:
    """Tangent, curvature and normal derivative of a sampled closed curve gam (N, 3) with normal field v (N, 3)."""

    def __init__(self, gam, v):
        self.gam, self.v = gam, v
        gu = d(gam)
        self.sp = np.linalg.norm(gu, axis=1)
        self.T = gu / self.sp[:, None]
        self.K = self.ds(self.T)

    def ds(self, f):
        return d(f) / (self.sp[:, None] if f.ndim == 2 else self.sp)

    def perp(self, f):
        return f - dot(f, self.T)[:, None] * self.T

    def nab(self, f):
        return self.perp(self.ds(f))

    def integ(self, f):
        return float(np.sum(f * self.sp) * 2 * np.pi / self.sp.size)

    def G(self):
        nv = self.nab(self.v)
        dens = AT + AK * dot(self.K, self.K) + ATH * dot(nv, nv) + 0.25 * LAM * (dot(self.v, self.v) - 1) ** 2
        return self.integ(dens)

    def AB(self):
        """A_perp and B as printed in Lemma 1 of the note."""
        T, K, v = self.T, self.K, self.v
        nv = self.nab(v)
        W = 0.25 * LAM * (dot(v, v) - 1) ** 2
        j = dot(np.cross(T, v), nv)
        A = (AK * (2 * self.nab(self.nab(K)) + dot(K, K)[:, None] * K)
             - (AT + W - ATH * dot(nv, nv))[:, None] * K
             - 2 * ATH * self.nab(j[:, None] * np.cross(T, K)))
        B = -2 * ATH * self.nab(nv) + LAM * (dot(v, v) - 1)[:, None] * v
        return A, B


def part_a() -> None:
    """Lemma 1 in an arbitrary parametrisation, variations with tangential parts, five-point difference in epsilon."""
    rng = np.random.default_rng(20261214)
    n = 256
    u = 2 * np.pi * np.arange(n) / n
    worst = 0.0
    for trial in range(4):
        # a non-uniform parametrisation of a non-planar closed curve
        s = u + 0.3 * np.sin(u + rng.uniform(0, 6)) + 0.1 * np.cos(2 * u)
        c = rng.normal(size=(3, 4)) * 0.12
        gam = np.stack([(1.3 + c[0, 0] * np.cos(2 * s) + c[0, 1] * np.sin(3 * s)) * np.cos(s),
                        (1.3 + c[1, 0] * np.cos(2 * s) + c[1, 1] * np.sin(3 * s)) * np.sin(s),
                        c[2, 0] * np.cos(s) + c[2, 1] * np.sin(2 * s) + c[2, 2] * np.cos(3 * s)], axis=1)
        w0 = np.stack([np.cos(s) * (0.9 + 0.2 * np.sin(2 * s)), np.sin(s) * (0.9 + 0.2 * np.sin(2 * s)),
                       0.6 * np.cos(s + 0.4) + 0.5], axis=1)
        xi = np.stack([0.5 * np.cos(2 * u + 1) + 0.3, 0.4 * np.sin(u), 0.6 * np.sin(3 * u) + 0.2 * np.cos(u)], axis=1)
        eta0 = np.stack([0.7 * np.sin(u + 2), 0.3 * np.cos(3 * u), 0.5 * np.cos(u) - 0.2], axis=1)

        def config(eps):
            g = gam + eps * xi
            geo = Geo(g, g)                     # only for T
            vv = (w0 + eps * eta0)
            vv = vv - dot(vv, geo.T)[:, None] * geo.T   # keep v normal to the varied curve
            return Geo(g, vv)

        g0 = config(0.0)
        h = 2e-3
        num = (-config(2 * h).G() + 8 * config(h).G() - 8 * config(-h).G() + config(-2 * h).G()) / (12 * h)
        # the variation of v actually made: eta = d/d eps of the projected field
        eta = (config(h).v - config(-h).v) / (2 * h)
        eta_exact = g0.perp(eta0) - dot(w0, g0.T)[:, None] * g0.perp(g0.ds(xi)) - dot(g0.v, g0.ds(xi))[:, None] * g0.T
        check(np.abs(eta - eta_exact).max() < 2e-4, "variation of v (central difference, error of order h^2)")
        check(np.abs(dot(eta_exact, g0.T) + dot(g0.v, g0.ds(xi))).max() < 1e-12, "admissibility of the variation")
        xi_perp = g0.perp(xi)
        eta_t = g0.perp(eta_exact) - dot(xi, g0.T)[:, None] * g0.nab(g0.v)
        A, B = g0.AB()
        check(np.abs(dot(A, g0.T)).max() < 1e-6 * np.abs(A).max() and np.abs(dot(B, g0.T)).max() < 1e-6 * np.abs(B).max(), "A_perp and B are normal (to rounding of the fourth derivative)")
        formula = g0.integ(dot(A, xi_perp) + dot(B, eta_t))
        rel = abs(num - formula) / abs(formula)
        worst = max(worst, rel)
        print(f"  trial {trial}: dG by 5-point difference = {num:+.12f}, Lemma 1 = {formula:+.12f}, relative difference {rel:.1e}; "
              f"tangential part of xi up to {np.abs(dot(xi, g0.T)).max():.2f}")
    check(worst < 1e-8, "Lemma 1 against the finite-difference derivative of G")
    print(f"A. Lemma 1 holds in arbitrary parametrisation with tangential variations: worst relative difference {worst:.1e}")


def chart(x: np.ndarray, radius: float, r0: float, lk: int):
    """gamma and v from samples x (N, 4) of (u, w, rho, theta) in the polar-angle chart of Proposition 4.5."""
    n = x.shape[0]
    phi = 2 * np.pi * np.arange(n) / n
    uu, ww, rho, th = x.T
    gam = radius * np.stack([(1 + uu) * np.cos(phi), (1 + uu) * np.sin(phi), ww], axis=1)
    gu = d(gam)
    T = gu / np.linalg.norm(gu, axis=1)[:, None]
    z = np.array([0.0, 0.0, 1.0])
    e2 = z[None, :] - T[:, 2:3] * T
    e2 /= np.linalg.norm(e2, axis=1)[:, None]
    e1 = np.cross(T, e2)
    ang = lk * phi + th
    v = (r0 + rho)[:, None] * (np.cos(ang)[:, None] * e1 + np.sin(ang)[:, None] * e2)
    return gam, v, T, e1, e2


def flow_rhs(x, radius, r0, lk, mu, nu):
    """Chart velocity (u_t, w_t, rho_t, theta_t) of the geometric L2 flow, read at the circle's frame.

    mu V = -A_perp with V = R (u_t e_r + w_t e_z); nu zeta = -B with zeta = rho_t n1 + r0 theta_t n_theta, where
    n1 = v/|v| and n_theta = d n1 / d theta at the circle. Exact to first order about the circle, where A_perp = B = 0.
    """
    n = x.shape[0]
    phi = 2 * np.pi * np.arange(n) / n
    gam, v, _, _, _ = chart(x, radius, r0, lk)
    A, B = Geo(gam, v).AB()
    er = np.stack([np.cos(phi), np.sin(phi), 0 * phi], axis=1)
    ez = np.array([0.0, 0.0, 1.0])[None, :] * np.ones((n, 1))
    n1 = np.cos(lk * phi)[:, None] * er + np.sin(lk * phi)[:, None] * ez
    nth = -np.sin(lk * phi)[:, None] * er + np.cos(lk * phi)[:, None] * ez
    return np.stack([-dot(A, er) / (mu * radius), -dot(A, ez) / (mu * radius),
                     -dot(B, n1) / nu, -dot(B, nth) / (nu * r0)], axis=1)


def part_b_c_d() -> None:
    """Frame orientation; linearised geometric flow against M^{-1} H_n; the note's table."""
    n_grid = 96
    phi = 2 * np.pi * np.arange(n_grid) / n_grid
    table = {
        0: [[0, 0, 1, 40], [0, 0, 2, 41], [2.788897, 9, 17.211103, 44], [7.892049, 49, 64, 82.107951],
            [14.938032, 56, 225, 257.061968]],
        1: [[0, 0, 0.499638, 38.993929], [0, 0, 0.962398, 39.544034], [0.649994, 2.999438, 4.931051, 41.200679],
            [3.482624, 13.782876, 24.699234, 44.061423], [7.088445, 45.096472, 50.635982, 77.601187]],
    }
    for lk in (0, 1, -1):
        radius, r0 = circle.equilibrium(COEF, lk, LAM)
        x0 = np.zeros((n_grid, 4))
        gam, v, T, e1, e2 = chart(x0, radius, r0, lk)
        # B: orientation of the chart's frame, and that the circle is a rest point
        handed = dot(np.cross(e1, e2), T)
        check(np.allclose(handed, -1.0), "e1 x e2 = -T in the chart (e1 = T x e2)")
        hth = 1e-6
        x1 = x0.copy(); x1[:, 3] = hth
        dv = (chart(x1, radius, r0, lk)[1] - v) / hth
        n1 = v / r0
        check(np.abs(dv + r0 * np.cross(T, n1)).max() < 1e-5, "d v / d theta = - r0 T x n1")
        geo = Geo(gam, v)
        jj = dot(np.cross(geo.T, v), geo.nab(v))
        check(np.abs(jj + lk * r0 ** 2 / radius).max() < 1e-12, "j = - Lk r0^2 / R at the circle (chart orientation)")
        A, B = geo.AB()
        check(np.abs(A).max() < 1e-9 and np.abs(B).max() < 1e-9, f"the circle Lk = {lk} is a rest point")
        for (mu, nu) in ((1.0, 1.0), (1.7, 0.6)):
            M = radius * np.diag([mu * radius ** 2, mu * radius ** 2, nu, nu * r0 ** 2])
            worst = 0.0
            for n in range(0, 7):
                Aop = np.zeros((4, 4), dtype=complex)
                h = 1e-4
                for k in range(4):
                    resp = np.zeros((n_grid, 4), dtype=complex)
                    for trig, fac in ((np.cos(n * phi), 1.0), (np.sin(n * phi), 1j)):
                        if n == 0 and fac != 1.0:
                            continue
                        xp = np.zeros((n_grid, 4)); xp[:, k] = h * trig
                        r = (flow_rhs(xp, radius, r0, lk, mu, nu) - flow_rhs(-xp, radius, r0, lk, mu, nu)) / (2 * h)
                        resp += fac * r
                    Aop[:, k] = (resp * np.exp(-1j * n * phi)[:, None]).mean(axis=0)
                H = minimality.block(COEF, lk, LAM, n)
                target = -np.linalg.solve(M, H)
                err = np.abs(Aop - target).max() / max(1.0, np.abs(target).max())
                worst = max(worst, err)
            check(worst < 1e-6, f"linearised geometric flow = -M^-1 H_n, Lk = {lk}, mu = {mu}, nu = {nu} (error {worst:.1e})")
            print(f"  Lk = {lk:+d}, (mu, nu) = ({mu}, {nu}): Jacobian of the flow's right-hand side against -M^-1 H_n, n = 0..6: "
                  f"largest relative entry difference {worst:.1e}")
        # D: the table
        M = radius * np.diag([radius ** 2, radius ** 2, 1.0, r0 ** 2])
        for n in range(5):
            ev = sla.eigh(minimality.block(COEF, lk, LAM, n), M, eigvals_only=True)
            check(np.abs(ev - np.array(table[abs(lk)][n])).max() < 6e-7, f"table row Lk = {lk}, n = {n}: {ev}")
        allmin = []
        for n in range(0, 3001):
            ev = sla.eigh(minimality.block(COEF, lk, LAM, n), M, eigvals_only=True)
            scale = ev.max()
            check(ev.min() > -1e-12 * scale, f"negative eigenvalue at n = {n}")
            allmin += [(e, n) for e in ev if e > 1e-9 * scale]
        smin, nmin = min(allmin)
        print(f"  Lk = {lk:+d}: least positive sigma over n <= 3000 = {smin:.9f} at n = {nmin}; sqrt = {np.sqrt(smin):.9f}")
        check(abs(smin - (1.0 if lk == 0 else 0.499638135)) < 2e-9 and nmin == 0, "sigma_*")
        check(abs(np.sqrt(smin) - (1.0 if lk == 0 else 0.706850858)) < 2e-9, "least omega")
        # energy-space weights
        best = []
        for n in range(0, 3001):
            Wn = np.diag([1 + n ** 4, 1 + n ** 4, 1 + n ** 2, 1 + n ** 2]).astype(float)
            ev = sla.eigh(minimality.block(COEF, lk, LAM, n), Wn, eigvals_only=True)
            best += [(e, n) for e in ev if e > 1e-9 * ev.max()]
        best.sort()
        print(f"  Lk = {lk:+d}: energy-space weights: least positive = {best[0][0]:.9f} at n = {best[0][1]}, next = {best[1][0]:.6f} at n = {best[1][1]}")
        check(abs(best[0][0] - (0.431022548 if lk == 0 else 0.133107425)) < 2e-9 and best[0][1] == 2, "energy-space rate")
    # dependence table
    dep = {(1, 1): (1.0, 0, 0.499638, 0), (10, 1): (0.1, 0, 0.049979, 0), (1, 10): (0.298101, 2, 0.098055, 2),
           (0.1, 1): (2.981015, 2, 0.980553, 2), (1, 0.1): (1.0, 0, 0.499793, 0)}
    for (mu, nu), (s0, n0, s1, n1_) in dep.items():
        for lk, s_ref, n_ref in ((0, s0, n0), (1, s1, n1_)):
            radius, r0 = circle.equilibrium(COEF, lk, LAM)
            M = radius * np.diag([mu * radius ** 2, mu * radius ** 2, nu, nu * r0 ** 2])
            pos = []
            for n in range(0, 400):
                ev = sla.eigh(minimality.block(COEF, lk, LAM, n), M, eigvals_only=True)
                pos += [(e, n) for e in ev if e > 1e-9 * ev.max()]
            s, nn = min(pos)
            check(abs(s - s_ref) < 6e-7 and nn == n_ref, f"dependence table ({mu}, {nu}), Lk = {lk}: {s} at {nn}")
    print("B, C, D. Frame orientation, linearised flow, eigenvalue table, sigma_*, energy-space rates and the (mu, nu) table reproduce.")


def part_e() -> None:
    """Symbolic: closed form at Lk = 0 for every n; the bound behind sigma_* = 1; the large-n constants for general Lk."""
    n, mu, nu, s = sp.symbols("n mu nu s", positive=True)
    lam = sp.Integer(20)
    half = sp.Rational(1, 2)

    def sym_block(lk, radius, r0):
        a_t = a_k = a_th = half
        R2 = radius ** 2
        pot = lam * (r0 ** 2 - 1) ** 2
        h = sp.zeros(4, 4)
        h[0, 0] = (8 * lk ** 2 * a_th * r0 ** 2 - 4 * lk ** 2 * a_th * n ** 2 * r0 ** 2 + R2 * n ** 2 * (4 * a_t + pot)
                   + 8 * a_k * n ** 4 - 20 * a_k * n ** 2 + 8 * a_k) / (4 * radius)
        h[0, 1] = -2 * sp.I * lk * a_th * n * r0 ** 2 * (n ** 2 - 2) / radius
        h[0, 2] = r0 * (-2 * lk ** 2 * a_th + R2 * lam * (r0 ** 2 - 1)) / radius
        h[0, 3] = -2 * sp.I * lk * a_th * n * r0 ** 2 / radius
        h[1, 1] = n ** 2 * (-4 * lk ** 2 * a_th * r0 ** 2 + R2 * (4 * a_t + pot) + 8 * a_k * n ** 2 - 12 * a_k
                            + 8 * a_th * r0 ** 2) / (4 * radius)
        h[1, 2] = 4 * sp.I * lk * a_th * n * r0 / radius
        h[1, 3] = -2 * a_th * n ** 2 * r0 ** 2 / radius
        h[2, 2] = (2 * lk ** 2 * a_th + R2 * lam * (3 * r0 ** 2 - 1) + 2 * a_th * n ** 2) / radius
        h[2, 3] = 4 * sp.I * lk * a_th * n * r0 / radius
        h[3, 3] = 2 * a_th * n ** 2 * r0 ** 2 / radius
        for i in range(4):
            for j in range(i):
                h[i, j] = sp.conjugate(h[j, i])
        return h

    # the symbolic transcription equals the repository's numeric block
    for lk, R_, r_ in ((0, 1.0, 1.0),) :
        for nn in (0, 1, 2, 5, 11):
            hs = np.array(sym_block(0, sp.Integer(1), sp.Integer(1)).subs(n, nn)).astype(complex)
            check(np.abs(hs - minimality.block(COEF, 0, LAM, nn)).max() < 1e-12, "transcription of block(), Lk = 0")
    H0 = sym_block(0, sp.Integer(1), sp.Integer(1))
    M = sp.diag(mu, mu, nu, nu)
    charpoly = sp.factor((H0 - s * M).det())
    closed = (mu * s - (n ** 2 - 1) ** 2) * (nu * s - (2 * lam + n ** 2)) * (mu * nu * s ** 2 - (nu * n ** 4 + mu * n ** 2) * s
                                                                           + n ** 4 * (n ** 2 - 1))
    check(sp.expand(charpoly - closed) == 0, "closed form of det(H_n - s M) at Lk = 0")
    print("E. det(H_n - s M) at Lk = 0 =", charpoly, " (symbolic in n, mu, nu): the closed form of the note holds for every n.")
    # smaller root >= product / sum, and at mu = nu = 1 that is n^2 (n^2-1)/(n^2+1), increasing, 12/5 at n = 2
    low = n ** 2 * (n ** 2 - 1) / (nu * n ** 2 + mu)
    check(sp.simplify(low - (n ** 4 * (n ** 2 - 1) / (mu * nu)) / (n ** 4 / mu + n ** 2 / nu)) == 0, "product over sum")
    f = low.subs({mu: 1, nu: 1})
    check(sp.simplify(sp.diff(f, n) - 2 * n * (n ** 4 + 2 * n ** 2 - 1) / (n ** 2 + 1) ** 2) == 0, "derivative of the bound")
    check(f.subs(n, 2) == sp.Rational(12, 5), "12/5 at n = 2")
    print("   smaller root of the (w, theta) quadratic >= n^2 (n^2-1)/(nu n^2 + mu); at mu = nu = 1 this is increasing in n >= 1 and"
          " equals 12/5 at n = 2; the other branches are (n^2-1)^2 >= 9 and 40 + n^2 for n >= 2; n = 0: {0, 0, 1, 40}; n = 1: {0, 0, 2, 41}."
          " Hence sigma_* = 1 exactly at Lk = 0, mu = nu = 1.")
    # large-n constants, symbolic R, r0, Lk = 1: leading coefficient of det(H_n - s M) in the two scalings
    R, r0 = sp.symbols("R r0", positive=True)
    H1 = sym_block(1, R, r0)
    Mg = R * sp.diag(mu * R ** 2, mu * R ** 2, nu, nu * r0 ** 2)
    t, c4, c2 = sp.symbols("t c4 c2", positive=True)
    D = sp.diag(t ** 2, t ** 2, t, t)
    S0 = (D * H1.subs(n, 1 / t) * D).applyfunc(sp.expand).subs(t, 0)
    print("   principal part S(0) for Lk = 1, symbolic R, r0:", S0.tolist())
    check(S0 == sp.diag(1 / R, 1 / R, 1 / R, r0 ** 2 / R), "S(0) is diagonal diag(2 aK, 2 aK, 2 ath, 2 ath r0^2)/R")
    print("   so the large-n generalised eigenvalues are 2 alpha_K n^4/(mu R^4) (twice) and 2 alpha_theta n^2/(nu R^2) (twice) to leading order"
          " [exact leading symbols; the size of the correction is not bounded here].")


if __name__ == "__main__":
    part_a()
    part_b_c_d()
    part_e()
    print("verify_static.py: all checks passed.")
