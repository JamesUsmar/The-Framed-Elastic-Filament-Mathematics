"""The discretised functional F_C and the Fourier-block Hessians at the circular equilibria.

What it is for: the column "Min n = 2 Schur eigenvalue" of Table 1, and the checks that stand behind Theorem 4.1 (the
four rigid-motion zero modes at n = 1, the decoupling of the radial and geometric blocks once the phase is
eliminated, equation (17) for det H0, and the edges of the Lk = 2 window read off the full Hessian). It also
gives the least ratio of the second variation to the norm of Proposition 4.3 with real Fourier coefficients, which
is half of equation (24) and is why the convention of the norm matters (decision F15: the norm uses halved coefficients).

The method: F_C with alpha_ex = 0 is evaluated on N points of the circle with spectral derivatives, for the curve
R((1 + u) cos phi, (1 + u) sin phi, w) and the normal field v = r (cos theta e1 + sin theta e2), e2 being the vertical
projected onto the normal plane and e1 = e2 x T, so that (e1, e2, T) is right-handed, e1 points to the centre of the
circle, and the signs of the Hessian are those of the vectors v_c and v_s printed in the proof of Theorem 4.1 (the
author's choice of 17 December 2026; ``tests/test_numerics.py`` holds the signs); a perturbation in one Fourier mode n gives an 8 x 8 Hessian in the cosine and sine
coefficients of (u, w, delta r, delta theta), built by central differences and improved by one Richardson step; the
phase is eliminated by Schur complement. It was first written by Claude for the review of 10 December 2026 kept in
the repository of Principles of Archematrix Mechanics (review/2026-12-10-abelian-higgs-filament-paper/scripts/
circle_hessian.py), without the author's own audit script, and is adapted here with the Richardson step.

What it reads: nothing; the coefficients are passed in. What it writes: nothing.

Guards: ``circle_is_critical`` stops with a ``GuardError`` when the closed-form circle is not a critical point of the
discretised functional, so that no Hessian is reported about a point that is not an equilibrium.
"""
from __future__ import annotations

import numpy as np

from .circle import Coefficients, equilibrium
from .paths import GuardError


class Grid:
    """N equally spaced points of the circle, with the spectral derivative on them."""

    def __init__(self, n_points: int):
        """Set up the grid of n_points points."""
        self.n = n_points
        self.phi = 2 * np.pi * np.arange(n_points) / n_points
        self.wave = np.fft.fftfreq(n_points, 1 / n_points)

    def deriv(self, f: np.ndarray) -> np.ndarray:
        """Spectral derivative in phi of a periodic array sampled on the grid (last axis)."""
        return np.real(np.fft.ifft(1j * self.wave * np.fft.fft(f, axis=-1), axis=-1))


def energy(grid: Grid, c: Coefficients, u, w, dr, dth, radius: float, r0: float, lk: int, lam: float) -> float:
    """F_C of equation (4) with alpha_ex = 0, discretised, for the perturbed circle and normal field."""
    g = radius * np.array([(1 + u) * np.cos(grid.phi), (1 + u) * np.sin(grid.phi), w])
    gp = grid.deriv(g)
    speed = np.linalg.norm(gp, axis=0)
    tangent = gp / speed
    curvature = grid.deriv(tangent) / speed
    vertical = np.array([0.0, 0.0, 1.0])[:, None] * np.ones(grid.n)
    e2 = vertical - (tangent * vertical).sum(0) * tangent
    e2 /= np.linalg.norm(e2, axis=0)
    e1 = np.cross(e2.T, tangent.T).T          # e1 = e2 x T: (e1, e2, T) is right-handed, e1 points to the centre
    r = r0 + dr
    theta = lk * grid.phi + dth
    v = r * (np.cos(theta) * e1 + np.sin(theta) * e2)
    vs = grid.deriv(v) / speed
    covariant = vs - (vs * tangent).sum(0) * tangent
    ds = speed * 2 * np.pi / grid.n
    return float(c.alpha_T * ds.sum() + c.alpha_K * ((curvature ** 2).sum(0) * ds).sum()
                 + c.alpha_theta * ((covariant ** 2).sum(0) * ds).sum() + lam / 4 * (((r * r - 1) ** 2) * ds).sum())


def circle_is_critical(grid: Grid, c: Coefficients, lk: int, lam: float, tolerance: float = 1e-6) -> float:
    """The radial slope of the discretised F_C at the closed-form circle; stops if it exceeds the tolerance."""
    radius, r0 = equilibrium(c, lk, lam)
    zero = 0 * grid.phi
    h = 1e-6
    slope = (energy(grid, c, zero + h, zero, zero, zero, radius, r0, lk, lam)
             - energy(grid, c, zero - h, zero, zero, zero, radius, r0, lk, lam)) / (2 * h)
    if abs(slope) > tolerance:
        raise GuardError(f"the circle of equation (16) is not critical for Lk = {lk} at lambda = {lam} "
                         f"(radial slope {slope:.2e})")
    return slope


def _second_differences(f, size: int, h: float) -> np.ndarray:
    """The symmetric matrix of second derivatives of f at 0 by the four-point central formula with step h."""
    step = np.eye(size) * h
    out = np.zeros((size, size))
    for i in range(size):
        for j in range(i, size):
            out[i, j] = out[j, i] = (f(step[i] + step[j]) - f(step[i] - step[j]) - f(step[j] - step[i])
                                     + f(-step[i] - step[j])) / (4 * h * h)
    return out


def richardson(f, size: int, h: float = 2e-3) -> np.ndarray:
    """Second derivatives with steps h and h/2 combined by one Richardson step, which removes the error of order h^2."""
    return (4 * _second_differences(f, size, h / 2) - _second_differences(f, size, h)) / 3


def mode_hessian(grid: Grid, c: Coefficients, n: int, lk: int, lam: float) -> np.ndarray:
    """The 8 x 8 Hessian in the coefficients (a1, a2, b1, b2, c1, c2, d1, d2) of Fourier mode n at the circle."""
    radius, r0 = equilibrium(c, lk, lam)
    cos = np.cos(n * grid.phi)
    sin = np.sin(n * grid.phi) if n > 0 else 0 * grid.phi

    def f(x):
        """F_C at the coefficient vector x."""
        a1, a2, b1, b2, c1, c2, d1, d2 = x
        return energy(grid, c, a1 * cos + a2 * sin, b1 * cos + b2 * sin, c1 * cos + c2 * sin, d1 * cos + d2 * sin,
                      radius, r0, lk, lam)

    return richardson(f, 8)


def schur(h: np.ndarray, keep: int = 6) -> np.ndarray:
    """The Schur complement of a Hessian with respect to its last coordinates (the phase), keeping the first ``keep``."""
    a, b, d = h[:keep, :keep], h[:keep, keep:], h[keep:, keep:]
    return a - b @ np.linalg.solve(d, b.T)


def fixed_modulus_ratio(grid: Grid, c: Coefficients, n: int, lk: int) -> float:
    """Least eigenvalue of the geometric Schur block over n^4 in the fixed-modulus limit, with real coefficients.

    The modulus is held at r = 1 and the potential dropped; the circle has R_*^2 = (alpha_K + alpha_theta Lk^2)/alpha_T.
    The coordinates are the cosine and sine coefficients (a1, a2, b1, b2, d1, d2) of mode n.
    """
    radius = float(np.sqrt((c.alpha_K + c.alpha_theta * lk ** 2) / c.alpha_T))
    cos, sin = np.cos(n * grid.phi), np.sin(n * grid.phi)
    zero = 0 * grid.phi

    def f(x):
        """The fixed-modulus energy at the coefficient vector x."""
        a1, a2, b1, b2, d1, d2 = x
        return energy(grid, c, a1 * cos + a2 * sin, b1 * cos + b2 * sin, zero, d1 * cos + d2 * sin, radius, 1.0, lk, 0.0)

    return float(np.linalg.eigvalsh(schur(richardson(f, 6), 4)).min() / n ** 4)
