"""Numerical checks and computed numbers for ``note.md``: time-evolution laws built on G = F_C at alpha_ex = 0.

What it is for: obstruction 1 of Section 6 of the paper (dynamics). The note defines a dissipative law (gradient flow
of G in a chosen metric) and a conservative law (Lagrangian T - G with a chosen kinetic energy T); both the metric and
T are ADDED STRUCTURE, modelling choices that F_C does not supply. This script checks the note's formulas and computes
its numbers. Everything here is floating point: its results are "computed", none is a proof.

Steps, each printed to the log:
1. The geometric energy routine agrees with the integrand L of ``proofs/local-minimality/local_minimality.py``
   (imported from there), and the first-variation fields A_perp, B of Lemma 1 reproduce the derivative of G (taken by
   the complex-step method) and of the integral of L (central differences) along random directions in the chart.
2. The reparametrisation-invariant kinetic form at the circles Lk = 0, +1, -1 is
   2 pi h0^T M h0 + pi sum h_n^* M h_n with M = R diag(mu R^2, mu R^2, nu, nu r0^2) in (u, w, rho, theta).
3. The generalised eigenvalues sigma of (H_n, M), with H_n from ``filament.minimality.block``: decay rates of the
   linearised L2 gradient flow and squared frequencies omega^2 of the linearised conservative law; zero modes, least
   positive value, large-n behaviour, closed forms for Lk = 0, dependence on (mu, nu); the same for the weights of
   the energy-space (Sobolev) gradient flow.
4. Off-shell checks on a space-time torus of the equations of motion (E_gamma, E_v) of the Lagrangian T - G and of
   the balance laws of energy, linear momentum, angular momentum and U(1) charge (Lemmas 6 and 7 of the note), and of
   dG/dt = int (<A_perp, V> + <B, zeta>) ds (the dissipation identity before the flow is inserted).
5. A Galerkin truncation (Fourier modes n <= 5) of the L2 gradient flow and of the energy-space gradient flow in
   the chart, from a random start near each circle: monotone decay of G, the late decay rate against 2 sigma_min,
   and the end state (a critical point with the circle's energy, displaced along the symmetry orbit).

Nothing is drawn from a cited work. What it reads: the package ``filament`` and the proof script named above.
What it writes: ``run.txt`` beside it. How it is run, from the root of the repository:
``python proofs/obstructions/1-dynamics/dynamics.py`` (numpy, scipy, sympy, python-flint; about one minute).

Guards: it stops with ``GuardError`` and writes no log when any comparison exceeds its tolerance, when a block is not
positive semidefinite with the expected kernel, when G increases along a computed flow, or when a flow does not end
at a critical point with the circle's energy.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))
from filament import minimality  # noqa: E402
from filament.circle import Coefficients, equilibrium  # noqa: E402
from filament.paths import GuardError  # noqa: E402
import geometry as g  # noqa: E402

COEF = Coefficients(0.5, 0.5, 0.5)
LAM = 20.0
P = {"aT": 0.5, "aK": 0.5, "ath": 0.5, "lam": LAM}
MU, NU = 1.0, 1.0        # authored: the two constants of the added metric / kinetic energy, set to one for the tables
LOG: list[str] = []


def say(text: str) -> None:
    """Print a line and keep it for the log."""
    print(text, flush=True)
    LOG.append(text)


def guard(ok: bool, message: str) -> None:
    """Stop without a log when a check fails."""
    if not ok:
        raise GuardError(message)


def random_coef(rng: np.random.Generator, m: int, amp: float) -> np.ndarray:
    """Random chart coefficients of (u, w, rho, theta) up to mode m, decaying with the mode number."""
    c = rng.normal(size=(4, 2 * m + 1)) * amp
    for k in range(1, m + 1):
        c[:, 2 * k - 1:2 * k + 1] /= k ** 2
    return c


# ---------------------------------------------------------------------------------------------------------------- 1
def step1() -> None:
    """The energy against the integrand of the proof script, and Lemma 1 against derivatives of the energy."""
    spec = importlib.util.spec_from_file_location("local_minimality", ROOT / "proofs/local-minimality/local_minimality.py")
    lm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lm)
    lag0 = lm.integrand().subs(lm.PHI, 0)
    args = list(lm.JET) + [lm.R, lm.AT, lm.AK, lm.ATH, lm.LAM]
    lfun = sp.lambdify(args, lag0, "numpy")
    rng = np.random.default_rng(20261214)
    n_grid, m = 128, 3
    phi = 2 * np.pi * np.arange(n_grid) / n_grid
    worst_e = worst_d = worst_l = 0.0
    for lk in (0, 1, -1):
        radius, r0 = equilibrium(COEF, lk, LAM)

        def chart_integral(c: np.ndarray) -> float:
            """The integral of L over phi for chart coefficients c, by the trapezoid rule."""
            gam, _ = g.chart_fields(c, radius, r0, lk, n_grid)
            basis = [np.ones(n_grid)] + [f(k * phi) for k in range(1, m + 1) for f in (np.cos, np.sin)]
            f = c @ np.array(basis)
            d = [g.deriv(f, -1).real, g.deriv(g.deriv(f, -1), -1).real]
            vals = lfun(f[0], d[0][0], d[1][0], f[1], d[0][1], d[1][1], r0 + f[2], d[0][2], lk + d[0][3],
                        radius, P["aT"], P["aK"], P["ath"], P["lam"])
            return float(np.sum(vals) * 2 * np.pi / n_grid)

        for _ in range(3):
            c = random_coef(rng, m, 0.08)
            dc = random_coef(rng, m, 1.0)
            gam, v = g.chart_fields(c, radius, r0, lk, n_grid)
            fil = g.Filament(gam, v)
            e_geo = float(g.energy(fil, P).real)
            worst_e = max(worst_e, abs(e_geo - chart_integral(c)) / abs(e_geo))
            h = 1e-30
            gam_c, v_c = g.chart_fields(c + 1j * h * dc, radius, r0, lk, n_grid)
            d_cs = float(g.energy(g.Filament(gam_c, v_c), P).imag / h)
            xi, eta = gam_c.imag / h, v_c.imag / h
            a_perp, b = g.first_variation_fields(fil, P)
            nv = fil.nab(v)
            eta_t = fil.perp(eta) - g.dot(xi, fil.T)[..., None] * nv
            d_formula = float((np.sum((g.dot(a_perp, fil.perp(xi)) + g.dot(b, eta_t)) * fil.speed) * 2 * np.pi / n_grid).real)
            eps = 1e-5
            d_fd = (chart_integral(c + eps * dc) - chart_integral(c - eps * dc)) / (2 * eps)
            worst_d = max(worst_d, abs(d_cs - d_formula) / abs(d_cs))
            worst_l = max(worst_l, abs(d_fd - d_formula) / abs(d_fd))
            guard(float(np.abs(g.dot(v, fil.T)).max()) < 1e-12, "the chart field v is not normal to the curve")
    guard(worst_e < 1e-10, f"the geometric energy and the integral of L differ by {worst_e:.2e}")
    guard(worst_d < 1e-8, f"Lemma 1 and the complex-step derivative of G differ by {worst_d:.2e}")
    guard(worst_l < 1e-6, f"Lemma 1 and the finite-difference derivative of the integral of L differ by {worst_l:.2e}")
    say("Step 1. Nine random chart configurations (three for each of Lk = 0, 1, -1; modes <= 3, grid 128).")
    say(f"  geometric G against the integral of the proof script's integrand L: largest relative difference {worst_e:.2e}")
    say(f"  Lemma 1, int(<A_perp, xi_perp> + <B, eta_tilde>) ds, against the complex-step derivative of G: {worst_d:.2e}")
    say(f"  Lemma 1 against the central-difference derivative of the integral of L: {worst_l:.2e}")


# ---------------------------------------------------------------------------------------------------------------- 2
def kinetic_form(gam, v, gam_t, v_t, mu: float, nu: float):
    """int (mu <V, V'> + nu <zeta, zeta'>) ds for lists of velocities; returns the Gram matrix (invariant kinetic form)."""
    fil = g.Filament(gam, v)
    nv = fil.nab(v)
    vel = np.array([fil.perp(x) for x in gam_t]).real
    zeta = np.array([fil.perp(y) - g.dot(x, fil.T)[..., None] * nv for x, y in zip(gam_t, v_t)]).real
    weight = fil.speed.real * (2 * np.pi / gam.shape[-2])
    return (mu * np.einsum("anc,bnc,n->ab", vel, vel, weight, optimize=True)
            + nu * np.einsum("anc,bnc,n->ab", zeta, zeta, weight, optimize=True))


def chart_jacobian(c: np.ndarray, radius, r0, lk: int, n_grid: int):
    """gamma, v and their derivatives with respect to every chart coefficient, by the complex-step method."""
    h = 1e-30
    flat = c.reshape(-1)
    pert = (flat[None, :] + 1j * h * np.eye(flat.size)).reshape((flat.size,) + c.shape)
    gam_c, v_c = g.chart_fields(pert, radius, r0, lk, n_grid)
    gam, v = g.chart_fields(c, radius, r0, lk, n_grid)
    return gam, v, gam_c.imag / h, v_c.imag / h


def mass_matrix(c: np.ndarray, radius, r0, lk: int, n_grid: int, mu: float, nu: float) -> np.ndarray:
    """The Gram matrix of the invariant kinetic form on the chart coefficients at the configuration c."""
    gam, v, dgam, dv = chart_jacobian(c, radius, r0, lk, n_grid)
    return kinetic_form(gam, v, list(dgam), list(dv), mu, nu)


def step2() -> None:
    """The kinetic form at the circles is diagonal in Fourier modes with M = R diag(mu R^2, mu R^2, nu, nu r0^2)."""
    m, n_grid, mu, nu = 4, 64, 1.7, 0.6
    worst = 0.0
    for lk in (0, 1, -1):
        radius, r0 = equilibrium(COEF, lk, LAM)
        gram = mass_matrix(np.zeros((4, 2 * m + 1)), radius, r0, lk, n_grid, mu, nu)
        diag = radius * np.array([mu * radius ** 2, mu * radius ** 2, nu, nu * r0 ** 2])
        expect = np.zeros_like(gram)
        for comp in range(4):
            for k in range(2 * m + 1):
                expect[comp * (2 * m + 1) + k, comp * (2 * m + 1) + k] = diag[comp] * (2 * np.pi if k == 0 else np.pi)
        worst = max(worst, float(np.abs(gram - expect).max()))
    guard(worst < 1e-11, f"the kinetic form at the circle differs from the stated mass matrix by {worst:.2e}")
    say("Step 2. Invariant kinetic form int (mu |V|^2 + nu |zeta|^2) ds at the circles, on chart modes n <= 4, with "
        f"mu = {mu}, nu = {nu}: largest entry of (Gram matrix - stated form) = {worst:.2e}. "
        "So M = R diag(mu R^2, mu R^2, nu, nu r0^2), the same for every n.")


# ---------------------------------------------------------------------------------------------------------------- 3
def mass(lk: int, mu: float, nu: float) -> np.ndarray:
    """M = R diag(mu R^2, mu R^2, nu, nu r0^2) at the circle of linking number lk."""
    radius, r0 = equilibrium(COEF, lk, LAM)
    return np.diag(radius * np.array([mu * radius ** 2, mu * radius ** 2, nu, nu * r0 ** 2]))


def sobolev_weight(n: int) -> np.ndarray:
    """W_n = diag(1+n^4, 1+n^4, 1+n^2, 1+n^2): the norm of X = H^2 x H^2 x H^1 x H^1 on mode n."""
    return np.diag([1.0 + n ** 4, 1.0 + n ** 4, 1.0 + n ** 2, 1.0 + n ** 2])


def spectrum(lk: int, n: int, weight: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Generalised eigenvalues and eigenvectors of H_n x = sigma weight x."""
    return eigh(minimality.block(COEF, lk, LAM, n), weight.astype(complex))


def step3() -> dict:
    """Decay rates / squared frequencies of every mode, zero modes, least positive value, asymptotics."""
    out = {}
    n_max = 3000
    say("Step 3. Generalised eigenvalues sigma of H_n x = sigma M x (mu = nu = 1). They are the decay rates of the "
        "linearised L2 gradient flow and the squared frequencies omega^2 of the linearised conservative law.")
    for lk in (0, 1, -1):
        radius, r0 = equilibrium(COEF, lk, LAM)
        mm = mass(lk, MU, NU)
        zero_count, least, least_at, most_negative = {}, np.inf, None, 0.0
        rows = []
        for n in range(n_max + 1):
            ev, _ = spectrum(lk, n, mm)
            scale = np.abs(ev).max()
            most_negative = min(most_negative, float(ev.min() / scale))
            zeros = int(np.sum(np.abs(ev) < 1e-9 * scale))
            if zeros:
                zero_count[n] = zeros
            pos = ev[np.abs(ev) >= 1e-9 * scale]
            guard(bool(np.all(pos > 0)), f"a negative eigenvalue at Lk = {lk}, n = {n}: {ev}")
            if pos.min() < least:
                least, least_at = float(pos.min()), n
            if n <= 6:
                rows.append((n, ev))
        guard(zero_count == {0: 2, 1: 2}, f"unexpected zero modes at Lk = {lk}: {zero_count}")
        ev_big, _ = spectrum(lk, n_max, mm)
        bend = 2 * COEF.alpha_K * n_max ** 4 / (MU * radius ** 4)
        wave = 2 * COEF.alpha_theta * n_max ** 2 / (NU * radius ** 2)
        asym = float(max(abs(ev_big[3] / bend - 1), abs(ev_big[2] / bend - 1), abs(ev_big[1] / wave - 1), abs(ev_big[0] / wave - 1)))
        guard(asym < 1e-2, f"large-n behaviour not as stated at Lk = {lk}: {asym}")
        say(f"  Lk = {lk:+d}: R_* = {radius:.12f}, r_0 = {r0:.12f}")
        for n, ev in rows:
            say(f"    n = {n}: sigma = " + ", ".join(f"{x:.6f}" for x in ev)
                + "   omega = " + ", ".join(f"{np.sqrt(max(x, 0.0)):.6f}" for x in ev))
        say(f"    zero eigenvalues: two at n = 0 (real modes w_0, theta_0) and two at n = 1 (complex; four real modes): "
            f"six real zero modes; none for 2 <= n <= {n_max}. Smallest eigenvalue / largest in a block, over all n: "
            f"{most_negative:.1e}.")
        say(f"    least positive sigma over n <= {n_max}: {least:.9f} at n = {least_at}"
            f"  (least positive omega = {np.sqrt(least):.9f})")
        say(f"    n = {n_max}: sigma / (2 alpha_K n^4 / (mu R^4)) and sigma / (2 alpha_theta n^2 / (nu R^2)) are within "
            f"{asym:.1e} of 1 (two eigenvalues each).")
        out[lk] = least
    guard(abs(out[1] - out[-1]) < 1e-12, "the spectra of Lk = +1 and -1 differ")

    # closed forms at Lk = 0 (R = r0 = 1): u: (n^2-1)^2/mu; rho: (40+n^2)/nu; (w, theta): roots of a quadratic
    worst = 0.0
    for mu, nu in ((1.0, 1.0), (2.5, 0.3)):
        for n in range(0, 40):
            ev, _ = spectrum(0, n, mass(0, mu, nu))
            tr, det = n ** 4 / mu + n ** 2 / nu, n ** 4 * (n ** 2 - 1) / (mu * nu)
            root = np.sqrt(tr ** 2 - 4 * det)
            closed = np.sort([(n ** 2 - 1) ** 2 / mu, (2 * LAM + n ** 2) / nu, (tr - root) / 2, (tr + root) / 2])
            worst = max(worst, float(np.abs(np.sort(ev) - closed).max() / max(1.0, closed.max())))
    guard(worst < 1e-12, f"the closed forms at Lk = 0 fail by {worst:.2e}")
    say(f"  Lk = 0 closed forms, sigma in {{(n^2-1)^2/mu, (2 lambda + n^2)/nu, roots of s^2 - (n^4/mu + n^2/nu) s + "
        f"n^4 (n^2-1)/(mu nu)}}: agree with the blocks to {worst:.1e} for n < 40 at (mu, nu) = (1, 1) and (2.5, 0.3).")

    say("  Dependence on the added constants (least positive sigma, mode):")
    for mu, nu in ((1.0, 1.0), (10.0, 1.0), (1.0, 10.0), (0.1, 1.0), (1.0, 0.1)):
        parts = []
        for lk in (0, 1):
            best = min((float(ev[np.abs(ev) > 1e-9 * np.abs(ev).max()].min()), n)
                       for n in range(0, 200) for ev in [spectrum(lk, n, mass(lk, mu, nu))[0]])
            parts.append(f"Lk = {lk}: {best[0]:.6f} at n = {best[1]}")
        say(f"    mu = {mu}, nu = {nu}: " + "; ".join(parts))
    sig = [int(np.sum(np.linalg.eigvalsh(minimality.block(COEF, 1, LAM, n)) > 1e-9)) for n in range(0, 8)]
    say(f"  Number of positive eigenvalues of H_n itself, Lk = 1, n = 0..7: {sig} (this count does not depend on M: "
        "Sylvester's law of inertia).")

    say("  Energy-space (Sobolev) gradient flow: generalised eigenvalues of H_n x = sigma W_n x, "
        "W_n = diag(1+n^4, 1+n^4, 1+n^2, 1+n^2).")
    for lk in (0, 1, -1):
        best, limit = (np.inf, None), None
        for n in range(n_max + 1):
            ev = spectrum(lk, n, sobolev_weight(n))[0]
            pos = ev[np.abs(ev) > 1e-9 * np.abs(ev).max()]
            if pos.min() < best[0]:
                best = (float(pos.min()), n)
            limit = ev
        say(f"    Lk = {lk:+d}: least positive sigma = {best[0]:.9f} at n = {best[1]}; at n = {n_max}: "
            + ", ".join(f"{x:.6f}" for x in limit))
        out[("sob", lk)] = best[0]
    return out


# ---------------------------------------------------------------------------------------------------------------- 4
def step4(nt: int = 160, nu_: int = 160) -> None:
    """Off-shell checks of the Lagrangian equations and balance laws on a torus (u, t) of smooth test fields."""
    mu, nu = 1.3, 0.7
    t = (2 * np.pi * np.arange(nt) / nt)[:, None]
    u = (2 * np.pi * np.arange(nu_) / nu_)[None, :]

    def vec(a, b, c):
        """Stack three scalar fields on the torus into a vector field."""
        return np.stack([a + 0 * t + 0 * u, b + 0 * t + 0 * u, c + 0 * t + 0 * u], axis=-1)

    ang = u + 0.2 * np.sin(t + u)
    rad = 1.2 + 0.15 * np.cos(2 * u + t) + 0.1 * np.sin(u - 2 * t)
    gam0 = vec(rad * np.cos(ang), rad * np.sin(ang), 0.2 * np.sin(3 * u - t) + 0.1 * np.cos(u + t))
    w0 = vec(0.3 * np.sin(t + 2 * u) + 0.8 * np.cos(u), 0.4 * np.cos(u + t) + 0.8 * np.sin(u), 0.9 + 0.3 * np.cos(u - 2 * t))
    xi = vec(0.3 * np.cos(u - t) + 0.1, 0.2 * np.sin(2 * u + t), 0.25 * np.cos(u + 2 * t) - 0.1 * np.sin(3 * u))
    chi = vec(0.2 * np.sin(u + t), 0.3 * np.cos(2 * u - t) + 0.1, 0.15 * np.sin(u - t))
    cell = (2 * np.pi / nt) * (2 * np.pi / nu_)
    du = 2 * np.pi / nu_

    def build(eps):
        """gamma + eps xi and the normal projection of w + eps chi, with the fields that enter the Lagrangian."""
        gam = gam0 + eps * xi
        fil = g.Filament(gam, gam)           # v is set below; T is needed first
        fil.v = fil.perp(w0 + eps * chi)
        gt, vt = g.deriv(gam, 0), g.deriv(fil.v, 0)
        a = g.dot(gt, fil.T)
        nv = fil.nab(fil.v)
        vel = fil.perp(gt)
        zeta = fil.perp(vt) - a[..., None] * nv
        return fil, a, nv, vel, zeta

    def action(eps):
        """The action: the integral over the torus of (mu/2 |V|^2 + nu/2 |zeta|^2 - density of G) ds dt."""
        fil, _, _, vel, zeta = build(eps)
        dens = 0.5 * mu * g.dot(vel, vel) + 0.5 * nu * g.dot(zeta, zeta) - g.energy_density(fil, P)
        return np.sum(dens * fil.speed) * cell

    h = 1e-30
    ds_action = float(action(1j * h).imag / h)
    fil, a, nv, vel, zeta = build(0.0)
    fil_c = build(1j * h)[0]
    eta = fil_c.v.imag / h
    T, K, v = fil.T, fil.K, fil.v

    def dnt(y):
        """Derivative of a normal field along the normal trajectories: P(d_t y) - (gamma_t . T) nabla_s y."""
        return fil.perp(g.deriv(y, 0)) - a[..., None] * fil.nab(y)

    a_perp, b = g.first_variation_fields(fil, P)
    p_dens = g.dot(g.cross(T, v), zeta)
    m_dens = g.dot(zeta, nv)
    vk = g.dot(vel, K)
    e_v = nu * (dnt(zeta) - vk[..., None] * zeta) + b
    e_gam = (mu * (dnt(vel) - vk[..., None] * vel + 0.5 * g.dot(vel, vel)[..., None] * K)
             + nu * (fil.nab(p_dens[..., None] * g.cross(T, fil.nab(vel))) - fil.nab(m_dens[..., None] * vel)
                     - m_dens[..., None] * fil.nab(vel) + 0.5 * g.dot(zeta, zeta)[..., None] * K)
             + a_perp)
    xi_perp = fil.perp(xi)
    eta_t = fil.perp(eta) - g.dot(xi, T)[..., None] * nv
    formula = float((-np.sum((g.dot(e_gam, xi_perp) + g.dot(e_v, eta_t)) * fil.speed) * cell).real)
    err = abs(ds_action - formula) / abs(ds_action)
    guard(err < 1e-7, f"the equations of motion do not reproduce the variation of the action: {ds_action} vs {formula}")
    say(f"Step 4. Space-time torus {nt} x {nu_}, test fields that solve nothing, arbitrary parametrisation, mu = {mu}, nu = {nu}.")
    say(f"  dS/d eps by complex step = {ds_action:.12f}; -int int (<E_gamma, xi_perp> + <E_v, eta_tilde>) ds dt = "
        f"{formula:.12f}; relative difference {err:.2e}")

    def line(f):
        """Integral over the curve at each time."""
        return (np.sum(f * fil.speed, axis=-1) * du)

    def ddt(q):
        """Time derivative of a quantity given at each time (scalar or vector valued)."""
        return g.deriv(q, 0)

    res_work = line(g.dot(e_gam, vel) + g.dot(e_v, zeta))
    kin = line(0.5 * mu * g.dot(vel, vel) + 0.5 * nu * g.dot(zeta, zeta))
    pot = line(g.energy_density(fil, P))
    checks = {}
    checks["energy: d(T+G)/dt = int(<E_gamma,V> + <E_v,zeta>) ds"] = (ddt(kin + pot), res_work)
    checks["dissipation identity: dG/dt = int(<A_perp,V> + <B,zeta>) ds"] = (ddt(pot), line(g.dot(a_perp, vel) + g.dot(b, zeta)))
    mom_dens = mu * vel - nu * m_dens[..., None] * T
    lin = np.stack([line(mom_dens[..., i]) for i in range(3)], axis=-1)
    e_tot = e_gam - g.dot(e_v, nv)[..., None] * T
    checks["linear momentum: dP/dt = int(E_gamma - <E_v, nabla_s v> T) ds"] = (
        ddt(lin), np.stack([line(e_tot[..., i]) for i in range(3)], axis=-1))
    ang_dens = g.cross(fil.gam, mom_dens) + nu * p_dens[..., None] * T
    ang_res = g.cross(fil.gam, e_tot) + g.dot(e_v, g.cross(T, v))[..., None] * T
    checks["angular momentum: dJ/dt = int(gamma x (...) + <E_v, T x v> T) ds"] = (
        ddt(np.stack([line(ang_dens[..., i]) for i in range(3)], axis=-1)),
        np.stack([line(ang_res[..., i]) for i in range(3)], axis=-1))
    checks["U(1) charge: dQ/dt = int <E_v, T x v> ds, Q = nu int <T x v, zeta> ds"] = (
        ddt(nu * line(p_dens)), line(g.dot(e_v, g.cross(T, v))))
    for name, (lhs, rhs) in checks.items():
        scale = float(np.abs(lhs).max())
        diff = float(np.abs(lhs - rhs).max())
        guard(scale > 1e-3 and diff < 1e-7 * max(scale, 1.0), f"balance law fails: {name}: {diff:.2e} (scale {scale:.2e})")
        say(f"  {name}: largest |lhs - rhs| over time = {diff:.2e} (largest |lhs| = {scale:.3f})")
    say("  On a solution E_gamma = 0 and E_v = 0, so T + G, P, J and Q are constant in time.")


# ---------------------------------------------------------------------------------------------------------------- 5
def step5(rates: dict) -> None:
    """Galerkin gradient flows in the chart: L2 (invariant metric) and energy-space (Sobolev) metric."""
    m, n_grid = 5, 64
    size = 4 * (2 * m + 1)
    weights = np.zeros(size)
    for comp in range(4):
        for k in range(2 * m + 1):
            n = (k + 1) // 2
            weights[comp * (2 * m + 1) + k] = (2 * np.pi if k == 0 else np.pi) * (1 + n ** (4 if comp < 2 else 2))
    rng = np.random.default_rng(1)
    say(f"Step 5. Galerkin truncation (modes n <= {m}, grid {n_grid}, {size} real coefficients) of two gradient flows "
        "of G in the chart, mu = nu = 1; start = circle + random perturbation (all modes, symmetry directions included).")
    for lk in (0, 1, -1):
        radius, r0 = equilibrium(COEF, lk, LAM)
        g0 = float(g.energy(g.Filament(*g.chart_fields(np.zeros((4, 2 * m + 1)), radius, r0, lk, n_grid)), P).real)
        start = random_coef(rng, m, 0.02).reshape(-1)

        def grad_and_mass(flat: np.ndarray, want_mass: bool):
            """Gradient of G with respect to the coefficients (complex step) and, if wanted, the kinetic Gram matrix."""
            h = 1e-30
            c = flat.reshape(4, 2 * m + 1)
            pert = (flat[None, :] + 1j * h * np.eye(size)).reshape(size, 4, 2 * m + 1)
            gam_c, v_c = g.chart_fields(pert, radius, r0, lk, n_grid)
            grad = g.energy(g.Filament(gam_c, v_c), P).imag / h
            if not want_mass:
                return grad, None
            gam, v = g.chart_fields(c, radius, r0, lk, n_grid)
            return grad, kinetic_form(gam, v, list(gam_c.imag / h), list(v_c.imag / h), MU, NU)

        def energy_of(flat: np.ndarray) -> float:
            """G at chart coefficients."""
            return float(g.energy(g.Filament(*g.chart_fields(flat.reshape(4, 2 * m + 1), radius, r0, lk, n_grid)), P).real)

        def rhs_l2(_t, flat):
            """L2 gradient flow: Gram(c) c' = - grad G(c)."""
            grad, gram = grad_and_mass(flat, True)
            return -np.linalg.solve(gram, grad)

        def rhs_sob(_t, flat):
            """Energy-space gradient flow: c' = - W^{-1} grad G(c)."""
            return -grad_and_mass(flat, False)[0] / weights

        for name, rhs, method, rtol, sigma in (("L2 (invariant) metric", rhs_l2, "BDF", 1e-7, rates[lk]),
                                               ("energy-space (Sobolev) metric", rhs_sob, "DOP853", 1e-9, rates[("sob", lk)])):
            t_end = 12.0 / sigma
            times = np.linspace(0, t_end, 121)

            def jac(t_now, flat, rhs=rhs):
                """Jacobian of the right-hand side by central differences with a fixed step (for the implicit solver)."""
                step = 1e-6
                cols = [(rhs(t_now, flat + step * e) - rhs(t_now, flat - step * e)) / (2 * step) for e in np.eye(size)]
                return np.array(cols).T

            extra = {"jac": jac} if method == "BDF" else {}
            sol = solve_ivp(rhs, (0, t_end), start, method=method, t_eval=times, rtol=rtol, atol=1e-12, **extra)
            guard(sol.success, f"the integrator failed for {name}, Lk = {lk}")
            excess = np.array([energy_of(y) - g0 for y in sol.y.T])
            guard(bool(np.all(np.diff(excess) < 1e-11)), f"G increased along the {name} flow, Lk = {lk}")
            guard(excess.min() > -1e-11, f"G fell below the circle's value along the {name} flow, Lk = {lk}")
            i0, i1 = np.searchsorted(times, 6.0 / sigma), np.searchsorted(times, 10.0 / sigma)
            slope = -np.polyfit(times[i0:i1 + 1], np.log(excess[i0:i1 + 1]), 1)[0]
            guard(abs(slope / (2 * sigma) - 1) < 0.05, f"late decay rate {slope} is not 2 sigma_min = {2 * sigma} ({name}, Lk = {lk})")
            end = sol.y[:, -1]
            grad_end = float(np.abs(grad_and_mass(end, False)[0]).max())
            guard(grad_end < 1e-4 and excess[-1] < 1e-8, f"the {name} flow did not reach a critical point at the circle's energy")
            c_end = end.reshape(4, 2 * m + 1)
            say(f"  Lk = {lk:+d}, {name}: G - G(circle) from {excess[0]:.6e} to {excess[-1]:.2e} at t = {t_end:.3f}, "
                f"non-increasing at all 121 sampled times; fitted decay rate of the excess on [6/sigma, 10/sigma] = {slope:.6f} "
                f"against 2 sigma_min = {2 * sigma:.6f}; |grad G| at the end = {grad_end:.1e}; the end state is not "
                f"the starting circle but a displaced copy: w_0 = {c_end[1, 0]:+.5f}, theta_0 = {c_end[3, 0]:+.5f}, "
                f"u_1 = ({c_end[0, 1]:+.5f}, {c_end[0, 2]:+.5f}), w_1 = ({c_end[1, 1]:+.5f}, {c_end[1, 2]:+.5f}).")


def main() -> None:
    """Run the five steps and write run.txt."""
    step1()
    step2()
    rates = step3()
    step4()
    step5(rates)
    say("All guards passed.")
    (HERE / "run.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
