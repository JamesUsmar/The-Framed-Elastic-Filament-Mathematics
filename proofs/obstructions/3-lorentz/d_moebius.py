"""The Moebius energy on a time slice is not boost invariant: numbers for note.md, Section B (floating point).

What it is for: note.md, Proposition B1, proves that the term -alpha_ex int dt E_M[gamma(t, .)], with E_M evaluated on
the slices t = const of one inertial frame, is not invariant under boosts: for a circle at rest, invariance would
need E_M of the moving loop's slice to be 4 sqrt(1 - beta^2), while every closed curve has E_M >= 4. This script
gives the numbers beside that proof. The slice t = const of a circle of radius R moving with speed beta in its own
plane is the ellipse (R sqrt(1 - beta^2) cos x, R sin x, 0); moving at right angles to its plane it is the same circle.

  D1  E_M of the round circle by the quadrature used here, which must be 4 (the paper's normalisation);
  D2  E_M of the contracted ellipse for several beta, against the value 4 sqrt(1 - beta^2) that invariance would need.

E_M[gamma] = double integral of ( 1/|gamma(x) - gamma(y)|^2 - 1/d(x, y)^2 ) ds_x ds_y, d the shorter arc length
between the two points. The quadrature puts x on a uniform grid and y on the grid shifted by half a step, so the
diagonal is never met; the integrand is bounded but has a kink where d changes branch, so the error falls like
1/N^2, and the value is taken from two grids by Richardson extrapolation.

What it reads: nothing. What it writes: nothing; it prints its report (kept in run.txt).
How it is run: python proofs/obstructions/3-lorentz/d_moebius.py      (under a minute)
It stops with an error if the circle does not give 4 to 1e-6, if the two grids disagree by more than 1e-3, or if
an ellipse comes out below 4. Nothing is drawn from a cited work; the bound E_M >= 4 is used by the paper itself
(reference Freedman1994 of its register) and was not checked against the source in this session.
"""
from __future__ import annotations

import math

import numpy as np


class CheckFailed(RuntimeError):
    """Raised when a number of this script does not come out as note.md states."""


def moebius_energy(ax: float, ay: float, n: int) -> float:
    """E_M of the ellipse (ax cos x, ay sin x, 0) by the staggered-grid quadrature with n points each way."""
    fine = 64 * n
    xf = 2 * np.pi * np.arange(fine) / fine
    speed_f = np.hypot(ax * np.sin(xf), ay * np.cos(xf))
    length = speed_f.sum() * 2 * np.pi / fine                    # spectrally accurate for a periodic integrand

    def arc(x):
        """Arc length from 0 to x by Gauss-Legendre quadrature on [0, x] (the speed is analytic)."""
        nodes, weights = np.polynomial.legendre.leggauss(80)
        xs = 0.5 * x[:, None] * (nodes[None, :] + 1)
        return (0.5 * x[:, None] * weights[None, :] * np.hypot(ax * np.sin(xs), ay * np.cos(xs))).sum(1)

    x = 2 * np.pi * np.arange(n) / n
    y = x + np.pi / n
    sx, sy = arc(x), arc(y)
    px = np.stack([ax * np.cos(x), ay * np.sin(x)], 1)
    py = np.stack([ax * np.cos(y), ay * np.sin(y)], 1)
    chord2 = ((px[:, None, :] - py[None, :, :]) ** 2).sum(2)
    ds = np.abs(sx[:, None] - sy[None, :])
    ds = np.minimum(ds, length - ds)
    wx = np.hypot(ax * np.sin(x), ay * np.cos(x))
    wy = np.hypot(ax * np.sin(y), ay * np.cos(y))
    integrand = (1 / chord2 - 1 / ds ** 2) * wx[:, None] * wy[None, :]
    return float(integrand.sum() * (2 * np.pi / n) ** 2)


def extrapolated(ax: float, ay: float, n: int = 1500) -> tuple[float, float]:
    """The Richardson value from grids n and 2n, and the difference between the two grids."""
    e1, e2 = moebius_energy(ax, ay, n), moebius_energy(ax, ay, 2 * n)
    return (4 * e2 - e1) / 3, abs(e2 - e1)


def main() -> None:
    """Run D1 and D2."""
    print("d_moebius.py: the Moebius energy of the time slice of a moving circle (floating point)")
    val, gap = extrapolated(1.0, 1.0)
    print(f"D1  round circle: E_M = {val:.8f} (grids differ by {gap:.1e}); the paper's normalisation is 4")
    if abs(val - 4) > 1e-6:
        raise CheckFailed(f"the quadrature gives {val} for the circle, not 4")
    val2, _ = extrapolated(1.7, 1.7)
    if abs(val2 - 4) > 1e-6:
        raise CheckFailed("E_M of the circle depends on its radius in this quadrature")
    print(f"    circle of radius 1.7: E_M = {val2:.8f} (scale invariance)")
    print("D2  slice of a circle moving in its plane with speed beta: the ellipse with axes sqrt(1 - beta^2) and 1")
    print("    beta     E_M[slice]     needed for boost invariance, 4 sqrt(1-beta^2)     E_M[slice] - 4")
    for beta in (0.1, 0.3, 0.6, 0.8, 0.9):
        contraction = math.sqrt(1 - beta ** 2)
        val, gap = extrapolated(contraction, 1.0)
        if gap > 1e-3:
            raise CheckFailed(f"the two grids differ by {gap} at beta = {beta}")
        if val < 4 - 1e-6:
            raise CheckFailed(f"E_M = {val} < 4 at beta = {beta}, against the lower bound the paper uses")
        print(f"    {beta:4.2f}   {val:12.6f}   {4 * contraction:12.6f}                                   {val - 4:+.6f}")
    print("    moving at right angles to its plane the slice is the circle itself: E_M = 4 against the needed 4 sqrt(1-beta^2)")
    print("all checks of d_moebius.py passed")


if __name__ == '__main__':
    main()
