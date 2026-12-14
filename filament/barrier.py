"""The lower bound of Theorem 4.4 and the circular phase-slip saddle that bounds the barrier above.

What it is for: the proof of Theorem 4.4 and the barrier rows of Table 2, and Figure 2.

Part 1, the lower bound, is the arithmetic of the proof at alpha_T = alpha_K = alpha_theta = alpha and lambda: the
geometric excess Delta_geom(L) = alpha_T L + 4 pi^2 alpha_K / L - 2 pi (alpha_T + alpha_K), which is
(L - 2 pi)^2 / (2L) when alpha_T = alpha_K = 0.5; the Bogomol'nyi bound
2 sqrt(alpha_theta lambda) (r - r^3/3); the uniform potential bound lambda L (1 - r^2)^2 / 4; the three cases at the
cutoff L_c; and the bound minimised over L. Case 3 is solved exactly: on [0, 1] the Bogomol'nyi bound rises and the
potential bound falls, so the least of their maximum is where they cross, found by Brent's method.

Part 2 looks for the circular phase-slip saddle: on a planar circle of free radius R the normal field is a complex
function psi in the parallel frame, the energy is 2 pi (alpha_T R + alpha_K / R) + int [alpha_theta |psi'|^2 / R +
lambda R (|psi|^2 - 1)^2 / 4] dphi on N points; minima with psi(0) held at m, for m falling from 0.6 to 0, trace a
path from the Lk = 1 state, and Newton's method from the highest of them finds the saddle, whose Hessian is then
counted. The saddle and its index belong to that circular family only (Theorem 4.4 says so). This part was first
written by Claude for the review of 10 December 2026 kept in the repository of Principles of Archematrix Mechanics
(review/2026-12-10-abelian-higgs-filament-paper/scripts/barrier_and_saddle.py), without the author's own audit
script.

What it reads: nothing; the coefficients are passed in. What it writes: nothing.

Guards: ``saddle`` stops with a ``GuardError`` if Newton's method does not bring the gradient below 1e-10, or if the
critical point found does not have exactly one negative eigenvalue in the circular family.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar

from .circle import Coefficients, energy as circle_energy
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
            "coordinates": int(len(z))}
