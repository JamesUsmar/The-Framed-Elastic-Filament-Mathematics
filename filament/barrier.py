"""The lower bound of Theorem 4.4 and the circular phase-slip saddle that bounds the barrier above.

What it is for: the proof of Theorem 4.4 and the barrier rows of Table 2, and Figures 13, 14 and 15.

Part 1, the lower bound, is the arithmetic of the proof at alpha_T = alpha_K = alpha_theta = alpha and lambda: the
geometric excess Delta_geom(L) = alpha_T L + 4 pi^2 alpha_K / L - 2 pi (alpha_T + alpha_K), which is
(L - 2 pi)^2 / (2L) when alpha_T = alpha_K = 0.5; the Bogomol'nyi bound
2 sqrt(alpha_theta lambda) (r - r^3/3); the uniform potential bound lambda L (1 - r^2)^2 / 4; the three cases at the
cutoff L_c; and the bound minimised over L. Case 3 is solved exactly: on [0, 1] the Bogomol'nyi bound rises and the
potential bound falls, so the least of their maximum is where they cross, found by Brent's method.

Part 2 looks for the circular phase-slip saddle: on a planar circle of free radius R the normal field is a complex
function psi in the parallel frame, the energy is 2 pi (alpha_T R + alpha_K / R) + int [alpha_theta |psi'|^2 / R +
lambda R (|psi|^2 - 1)^2 / 4] dphi on N points; with psi(0) held at m, for m falling from 0.6 to 0, the energy is
lowered from the state before, starting at the Lk = 1 state, so the path follows the states that wind once until the
phase slips (they are not in general the states of least energy with psi(0) = m: at m = 0.6 a state that does not
wind has less); Newton's method from the highest of them finds the saddle, whose Hessian is then counted. The saddle and its index belong to that circular family only (Theorem 4.4 says so).
This part was first written by Claude for the review of 10 December 2026 kept in the repository of Principles of
Archematrix Mechanics (review/2026-12-10-abelian-higgs-filament-paper/scripts/barrier_and_saddle.py), without the
author's own audit script.

Part 3, ``descent``, joins the saddle to the two circles by a continuous path within the same family: the two
curves of steepest descent that leave the saddle along its one unstable direction. Steepest descent needs a way of
measuring the size of a change of state, and the one used is dR^2 + int |d psi|^2 dphi, which does not depend on
the number of points. Along each curve the energy only falls, so the highest energy on the whole path, from the
circle with Lk = 1 over the saddle to the circle with Lk = 0, is the saddle's. The winding of psi is 1 at the
saddle, where |psi| is small on one side and nowhere zero; psi passes through zero at one point on the way down to
the circle with Lk = 0, and it is there that the winding changes. This part was written by Claude on 17 December
2026 for Figure 13.

What it reads: nothing; the coefficients are passed in. What it writes: nothing.

Guards: ``saddle`` stops with a ``GuardError`` if Newton's method does not bring the gradient below 1e-10, or if the
critical point found does not have exactly one negative eigenvalue in the circular family. ``descent`` stops if the
state it is given has no single unstable direction, if the energy rises anywhere along either curve, if the
curves do not end at the circles with Lk = 1 and Lk = 0 of the closed form, or if psi does not pass through zero
exactly once, on the way to Lk = 0.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize, minimize_scalar

from .circle import Coefficients, energy as circle_energy, equilibrium
from .paths import GuardError


def geometric_excess(c: Coefficients, length: float) -> float:
    """Delta_geom(L) = alpha_T L + 4 pi^2 alpha_K / L - 2 pi (alpha_T + alpha_K), as in the proof of Theorem 4.4.

    The proof bounds the tension and bending of a closed curve of length L by Fenchel's inequality and
    Cauchy-Schwarz, alpha_T L + alpha_K (2 pi)^2 / L, and subtracts the energy 2 pi (alpha_T + alpha_K) of the unit
    circle with Lk = 0 at alpha_ex = 0. With alpha_T = alpha_K = 1/2 this is L/2 + 2 pi^2 / L - 2 pi = (L - 2 pi)^2 / (2L).
    """
    return c.alpha_T * length + c.alpha_K * 4 * math.pi ** 2 / length - 2 * math.pi * (c.alpha_T + c.alpha_K)


def bogomolnyi(c: Coefficients, lam: float, r: float) -> float:
    """The two-arc Bogomol'nyi bound 2 sqrt(alpha_theta lambda) int_0^r (1 - tau^2) d tau, for r in [0, 1]."""
    return 2 * math.sqrt(c.alpha_theta * lam) * (r - r ** 3 / 3)


def potential(lam: float, length: float, r: float) -> float:
    """The uniform potential bound lambda L (1 - r^2)^2 / 4 when |v| <= r everywhere on a curve of length L."""
    return lam * length / 4 * (1 - r * r) ** 2


def case3(c: Coefficients, lam: float, length: float) -> tuple[float, float]:
    """The least over r in [0, 1] of the larger of the two bounds at length L, and the r where it is reached."""
    r = brentq(lambda x: bogomolnyi(c, lam, x) - potential(lam, length, x), 0.0, 1.0, xtol=1e-15, maxiter=500)
    return bogomolnyi(c, lam, r), r


def lower_bound(c: Coefficients, lam: float, cutoff: float) -> dict[str, float]:
    """The three cases of the proof at the cutoff L_c, and the bound minimised over L > 0."""
    e0 = 2 * math.pi * (c.alpha_T + c.alpha_K)
    gap = circle_energy(c, 1, lam) - e0
    first = geometric_excess(c, cutoff)
    second = bogomolnyi(c, lam, 1.0)
    third, r_star = case3(c, lam, cutoff)
    at_cutoff = min(first, second, third)

    def total(length: float) -> float:
        """The bound at length L: the geometric excess plus the least phase-modulus energy."""
        return geometric_excess(c, length) + min(case3(c, lam, length)[0], second)

    best = minimize_scalar(total, bounds=(0.05, 40.0), method="bounded", options={"xatol": 1e-12, "maxiter": 500})
    return {"E0": e0, "E1": circle_energy(c, 1, lam), "gap": gap, "case1": first, "case2": second,
            "case3": third, "case3_r": r_star, "at_cutoff": at_cutoff, "barrier_cutoff": at_cutoff - gap,
            "optimum": float(best.fun), "optimum_L": float(best.x), "barrier_optimum": float(best.fun) - gap,
            "sqrt_alpha_theta_lambda_squared": c.alpha_theta * lam, "lambda_over_4": lam / 4}


class Ring:
    """The circular family of Part 2 on N points: the state is z = (R, Re psi, Im psi)."""

    def __init__(self, c: Coefficients, lam: float, n_points: int):
        """Set up the family at the given coefficients, lambda and number of points."""
        self.c, self.lam, self.n = c, lam, n_points
        self.phi = 2 * np.pi * np.arange(n_points) / n_points
        wave = np.fft.fftfreq(n_points, 1 / n_points)
        d = np.real(np.fft.ifft(1j * wave[:, None] * np.fft.fft(np.eye(n_points), axis=0), axis=0))
        self.dtd = d.T @ d
        self.weight = 2 * np.pi / n_points

    def energy(self, z: np.ndarray) -> float:
        """The energy of the circular state z."""
        c, n = self.c, self.n
        radius, x, y = z[0], z[1:n + 1], z[n + 1:]
        q = x * x + y * y
        return float(2 * np.pi * (c.alpha_T * radius + c.alpha_K / radius)
                     + self.weight * (c.alpha_theta * (x @ self.dtd @ x + y @ self.dtd @ y) / radius
                                      + self.lam * radius / 4 * ((q - 1) ** 2).sum()))

    def gradient(self, z: np.ndarray) -> np.ndarray:
        """The gradient of the energy at z."""
        c, n = self.c, self.n
        radius, x, y = z[0], z[1:n + 1], z[n + 1:]
        q = x * x + y * y
        g_r = (2 * np.pi * (c.alpha_T - c.alpha_K / radius ** 2)
               + self.weight * (-c.alpha_theta * (x @ self.dtd @ x + y @ self.dtd @ y) / radius ** 2
                                + self.lam / 4 * ((q - 1) ** 2).sum()))
        g_x = self.weight * (2 * c.alpha_theta * self.dtd @ x / radius + self.lam * radius * (q - 1) * x)
        g_y = self.weight * (2 * c.alpha_theta * self.dtd @ y / radius + self.lam * radius * (q - 1) * y)
        return np.concatenate([[g_r], g_x, g_y])

    def second(self, z: np.ndarray) -> np.ndarray:
        """The Hessian at z in closed form (the derivative of ``gradient``), used where it is needed many times."""
        c, n, w, d = self.c, self.n, self.weight, self.dtd
        radius, x, y = z[0], z[1:n + 1], z[n + 1:]
        q = x * x + y * y
        out = np.zeros((2 * n + 1, 2 * n + 1))
        out[0, 0] = 4 * np.pi * c.alpha_K / radius ** 3 + 2 * w * c.alpha_theta * (x @ d @ x + y @ d @ y) / radius ** 3
        out[0, 1:n + 1] = out[1:n + 1, 0] = w * (-2 * c.alpha_theta * (d @ x) / radius ** 2 + self.lam * (q - 1) * x)
        out[0, n + 1:] = out[n + 1:, 0] = w * (-2 * c.alpha_theta * (d @ y) / radius ** 2 + self.lam * (q - 1) * y)
        out[1:n + 1, 1:n + 1] = w * (2 * c.alpha_theta * d / radius + self.lam * radius * np.diag(q - 1 + 2 * x * x))
        out[n + 1:, n + 1:] = w * (2 * c.alpha_theta * d / radius + self.lam * radius * np.diag(q - 1 + 2 * y * y))
        out[1:n + 1, n + 1:] = out[n + 1:, 1:n + 1] = w * self.lam * radius * np.diag(2 * x * y)
        return out

    def modulus(self, z: np.ndarray) -> np.ndarray:
        """|psi| at each point of the state z."""
        return np.sqrt(z[1:self.n + 1] ** 2 + z[self.n + 1:] ** 2)

    def winding(self, z: np.ndarray) -> int:
        """The number of times psi winds about zero in one turn of the circle (psi must not vanish at a point)."""
        psi = z[1:self.n + 1] + 1j * z[self.n + 1:]
        return int(round(float(np.angle(np.roll(psi, -1) / psi).sum()) / (2 * np.pi)))

    def hessian(self, z: np.ndarray, h: float = 1e-6) -> np.ndarray:
        """The symmetrised Hessian at z by central differences of the gradient."""
        out = np.zeros((len(z), len(z)))
        for j in range(len(z)):
            e = np.zeros(len(z))
            e[j] = h
            out[:, j] = (self.gradient(z + e) - self.gradient(z - e)) / (2 * h)
        return (out + out.T) / 2


def saddle(c: Coefficients, lam: float, n_points: int) -> dict:
    """The circular phase-slip path from Lk = 1, the saddle on it, and the count of its Hessian's eigenvalues."""
    ring = Ring(c, lam, n_points)
    n = n_points
    e0 = 2 * math.pi * (c.alpha_T + c.alpha_K)
    bounds = [(0.2, 5.0)] + [(None, None)] * 2 * n
    start = np.concatenate([[1.4], np.cos(ring.phi), np.sin(ring.phi)])
    low = minimize(ring.energy, start, jac=ring.gradient, method="L-BFGS-B", bounds=bounds,
                   options={"maxiter": 5000, "gtol": 1e-12})
    z = low.x.copy()
    path = []
    for m in np.linspace(0.6, 0.0, 61):
        b = list(bounds)
        b[1] = (m, m)
        b[n + 1] = (0.0, 0.0)
        z[1], z[n + 1] = m, 0.0
        z = minimize(ring.energy, z, jac=ring.gradient, method="L-BFGS-B", bounds=b,
                     options={"maxiter": 20000, "gtol": 1e-11, "ftol": 1e-15}).x
        path.append((float(m), ring.energy(z) - e0, z.copy()))
    m_top, _, z = max(path, key=lambda item: item[1])
    for _ in range(30):
        g = ring.gradient(z)
        if np.abs(g).max() < 1e-13:
            break
        values, vectors = np.linalg.eigh(ring.hessian(z))
        inverse = np.array([0.0 if abs(v) < 1e-8 else 1 / v for v in values])
        z = z - vectors @ (inverse * (vectors.T @ g))
    residual = float(np.abs(ring.gradient(z)).max())
    if residual > 1e-10:
        raise GuardError(f"Newton's method did not reach a critical point (gradient {residual:.1e})")
    values = np.linalg.eigvalsh(ring.hessian(z))
    negative = values[values < -1e-8]
    if len(negative) != 1:
        raise GuardError(f"the critical point found has {len(negative)} negative eigenvalues, not one")
    modulus = np.sqrt(z[1:n + 1] ** 2 + z[n + 1:] ** 2)
    gap = circle_energy(c, 1, lam) - e0
    return {"lk1_minimum": float(low.fun) - e0, "lk1_radius": float(low.x[0]),
            "path_m": [p[0] for p in path], "path_excess": [p[1] for p in path], "path_top_m": m_top,
            "excess": ring.energy(z) - e0, "barrier": ring.energy(z) - e0 - gap, "radius": float(z[0]),
            "min_modulus": float(modulus.min()), "gradient_residual": residual,
            "negative_eigenvalue": float(negative[0]), "count_negative": int(len(negative)),
            "count_zero": int(np.sum(np.abs(values) < 1e-8)), "count_positive": int(np.sum(values > 1e-8)),
            "coordinates": int(len(z)), "winding": ring.winding(z), "state": _state(ring, z)}


def _state(ring: Ring, z: np.ndarray) -> dict:
    """A circular state as it is stored: its radius and the real and imaginary parts of psi at the N points."""
    n = ring.n
    return {"radius": float(z[0]), "re": [float(v) for v in z[1:n + 1]], "im": [float(v) for v in z[n + 1:]]}


OFFSET = 1e-4          # how far from the saddle, in the measure of ``descent``, each curve of descent starts
SAMPLES = 60           # the intervals of arc length at which each curve is recorded


def descent(c: Coefficients, lam: float, n_points: int, state: dict, every: bool = False) -> dict:
    """The two curves of steepest descent from the saddle, to the circles with Lk = 1 and Lk = 0 (Part 3 above).

    ``state`` is the saddle as ``saddle`` returns it. Each curve is recorded at equal steps of its arc length s from
    the saddle, in the measure dR^2 + int |d psi|^2 dphi: the energy above E_0, the radius, the least |psi| and the
    winding. ``vanishing`` is the state on the way to Lk = 0 at which psi is zero at one point, and ``states`` are
    the six states that Figure 13 shows, in order from the circle with Lk = 1 to the circle with Lk = 0. With
    ``every``, each curve also carries the full ``states`` at its recorded steps, and so does ``vanishing``; the
    website's route (``filament/website.py``) asks for them, and the paper's results do not hold them.
    """
    ring = Ring(c, lam, n_points)
    n = n_points
    e0 = 2 * math.pi * (c.alpha_T + c.alpha_K)
    gap = circle_energy(c, 1, lam) - e0
    top = np.concatenate([[state["radius"]], state["re"], state["im"]])
    inverse = np.concatenate([[1.0], np.full(2 * n, 1 / ring.weight)])       # the inverse of the measure, on gradients
    root = np.sqrt(inverse)
    values, vectors = np.linalg.eigh(root[:, None] * ring.second(top) * root[None, :])
    if not (values[0] < -1e-6 and values[1] > -1e-6):
        raise GuardError("the state given to descent does not have exactly one unstable direction")
    lowest = int(np.argmin(ring.modulus(top)))
    unstable = root * vectors[:, 0]
    unstable /= math.sqrt(float((unstable ** 2 / inverse).sum()))
    if unstable[1 + lowest] * top[1 + lowest] + unstable[n + 1 + lowest] * top[n + 1 + lowest] < 0:
        unstable = -unstable                              # +unstable lengthens psi where it is shortest

    def slope(_, y):
        """Steepest descent, with the arc length carried as a last coordinate."""
        g = ring.gradient(y[:-1])
        return np.concatenate([-inverse * g, [math.sqrt(float(g @ (inverse * g)))]])

    def jacobian(_, y):
        """The derivative of the descent in the state; the arc length feeds nothing back."""
        out = np.zeros((len(y), len(y)))
        out[:-1, :-1] = -inverse[:, None] * ring.second(y[:-1])
        return out

    def settled(_, y):
        """Zero when the gradient has fallen to 1e-10: the curve has reached a minimum."""
        return float(np.abs(ring.gradient(y[:-1])).max()) - 1e-10

    settled.terminal = True
    out: dict = {"unstable_rate": float(values[0]), "offset": OFFSET, "samples": SAMPLES}
    curves = {}
    for name, sign, end_lk in (("to_lk1", 1.0, 1), ("to_lk0", -1.0, 0)):
        start = np.concatenate([top + sign * OFFSET * unstable, [OFFSET]])
        run = solve_ivp(slope, (0.0, 1000.0), start, method="BDF", jac=jacobian, rtol=1e-11, atol=1e-13,
                        dense_output=True, events=settled)
        if run.status != 1:
            raise GuardError(f"the descent {name} did not settle at a minimum")
        energies = np.array([ring.energy(run.y[:-1, k]) for k in range(run.t.size)])
        if np.diff(energies).max() > 1e-10 or energies[0] > ring.energy(top) + 1e-12:
            raise GuardError(f"the energy rises along the descent {name}")
        last = run.y[:-1, -1]
        radius, r0 = equilibrium(c, end_lk, lam)
        wanted = gap if end_lk == 1 else 0.0
        if (ring.winding(last) != end_lk or abs(ring.energy(last) - e0 - wanted) > 1e-8 or abs(last[0] - radius) > 1e-6
                or np.abs(ring.modulus(last) - r0).max() > 1e-6):
            raise GuardError(f"the descent {name} does not end at the circle with Lk = {end_lk}")
        length = float(run.y[-1, -1])
        marks = [OFFSET] + [length * k / SAMPLES for k in range(1, SAMPLES + 1)]
        times = [0.0] + [brentq(lambda t, s=s: float(run.sol(t)[-1]) - s, 0.0, float(run.t[-1]), xtol=1e-13)
                         for s in marks[1:-1]] + [float(run.t[-1])]
        states = [run.sol(t)[:-1] for t in times]
        curves[name] = (run, marks, times, states)
        out[name] = {"length": length, "arc": [float(s) for s in marks],
                     "excess": [ring.energy(z) - e0 for z in states], "radius": [float(z[0]) for z in states],
                     "min_modulus": [float(ring.modulus(z).min()) for z in states],
                     "winding": [ring.winding(z) for z in states]}
        if every:
            out[name]["states"] = [_state(ring, z) for z in states]
    run, marks, times, states = curves["to_lk0"]
    here = np.array([run.sol(t)[1 + lowest] for t in run.t])
    changes = np.nonzero(np.sign(here[:-1]) * np.sign(here[1:]) < 0)[0]
    if len(changes) != 1 or set(out["to_lk1"]["winding"]) != {1}:
        raise GuardError("psi does not pass through zero exactly once, on the way to Lk = 0")
    moment = brentq(lambda t: float(run.sol(t)[1 + lowest]), float(run.t[changes[0]]), float(run.t[changes[0] + 1]),
                    xtol=1e-14)
    zero = run.sol(moment)
    if ring.modulus(zero[:-1])[lowest] > 1e-6 or ring.winding(run.sol(moment - 1e-3)[:-1]) != 1 \
            or ring.winding(run.sol(moment + 1e-3)[:-1]) != 0:
        raise GuardError("the winding does not change from 1 to 0 where psi vanishes")
    out["vanishing"] = {"arc": float(zero[-1]), "excess": ring.energy(zero[:-1]) - e0, "radius": float(zero[0]),
                        "point": lowest, "least_modulus": float(ring.modulus(zero[:-1])[lowest]),
                        "second_least_modulus": float(np.sort(ring.modulus(zero[:-1]))[1])}
    if every:
        out["vanishing"]["state"] = _state(ring, zero[:-1])

    def at_excess(name: str, excess: float) -> np.ndarray:
        """The state on a curve at which the energy above E_0 is the one given."""
        solution = curves[name][0]
        t = brentq(lambda t: ring.energy(solution.sol(t)[:-1]) - e0 - excess, 0.0, float(solution.t[-1]), xtol=1e-13)
        return solution.sol(t)[:-1]

    peak = ring.energy(top) - e0
    shown = [("the circle with Lk = 1", curves["to_lk1"][3][-1]),
             ("half way up", at_excess("to_lk1", gap + 0.5 * (peak - gap))),
             ("the saddle", top),
             ("where the field vanishes at a point", zero[:-1]),
             ("half way down", at_excess("to_lk0", 0.5 * peak)),
             ("the circle with Lk = 0", curves["to_lk0"][3][-1])]
    out["states"] = [dict(_state(ring, z), name=name, excess=ring.energy(z) - e0,
                          min_modulus=float(ring.modulus(z).min())) for name, z in shown]
    return out
