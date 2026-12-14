"""The circular equilibria of Theorem 4.1 in closed form, their stability criteria and the windows of Remark 4.2.

What it is for: Table 1 (radius, modulus and energy), Table 2 (the stability windows), the proof of Theorem 4.4
(R_*, r_0 and E_{+-1} at lambda = 20) and the coercivity constant lambda_sur of Proposition 4.3. Every formula is
the paper's own and is named by its equation; nothing here is drawn from a cited work.

What it reads: nothing; the coefficients are passed in. What it writes: nothing.

Guards: ``equilibrium`` stops with a ``GuardError`` where the branch of equation (16) does not exist (disc <= 0 or
r_0^2 <= 0), instead of returning a complex or negative value.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from scipy.optimize import brentq

from .paths import GuardError


@dataclass(frozen=True)
class Coefficients:
    """The dimensionless coefficients alpha_T, alpha_K, alpha_theta of the functional F_C, equation (4)."""

    alpha_T: float
    alpha_K: float
    alpha_theta: float


def disc(c: Coefficients, lk: int, lam: float) -> float:
    """The discriminant of Theorem 4.1: B^2 - 12 alpha_T alpha_theta^2 Lk^4 / lambda, with B = alpha_K + alpha_theta Lk^2."""
    b = c.alpha_K + c.alpha_theta * lk ** 2
    return b * b - 12 * c.alpha_T * c.alpha_theta ** 2 * lk ** 4 / lam


def exists(c: Coefficients, lk: int, lam: float) -> bool:
    """Whether the upper branch of equation (16) exists: disc > 0 and r_0^2 > 0."""
    if disc(c, lk, lam) <= 0:
        return False
    b = c.alpha_K + c.alpha_theta * lk ** 2
    r2 = (b + math.sqrt(disc(c, lk, lam))) / (2 * c.alpha_T)
    return 1 - 2 * c.alpha_theta * lk ** 2 / (lam * r2) > 0


def equilibrium(c: Coefficients, lk: int, lam: float) -> tuple[float, float]:
    """The radius R_* and modulus r_0 of the upper-branch circle, equation (16). Stops where the branch does not exist."""
    if not exists(c, lk, lam):
        raise GuardError(f"no upper-branch circle for Lk = {lk} at lambda = {lam}")
    b = c.alpha_K + c.alpha_theta * lk ** 2
    r2 = (b + math.sqrt(disc(c, lk, lam))) / (2 * c.alpha_T)
    return math.sqrt(r2), math.sqrt(1 - 2 * c.alpha_theta * lk ** 2 / (lam * r2))


def energy(c: Coefficients, lk: int, lam: float, alpha_ex: float = 0.0) -> float:
    """E_Lk of Theorem 4.1: 2 pi [alpha_T R + (alpha_K + alpha_theta Lk^2 r0^2)/R + lambda R (r0^2 - 1)^2 / 4] + 4 alpha_ex."""
    radius, r0 = equilibrium(c, lk, lam)
    return 2 * math.pi * (c.alpha_T * radius + (c.alpha_K + c.alpha_theta * lk ** 2 * r0 ** 2) / radius
                          + lam * radius / 4 * (r0 ** 2 - 1) ** 2) + 4 * alpha_ex


def eckhaus_margin(c: Coefficients, lk: int, lam: float) -> float:
    """lambda R_*^2 - alpha_theta (6 Lk^2 - 1): positive exactly when the Eckhaus criterion, equation (18), holds."""
    radius, _ = equilibrium(c, lk, lam)
    return lam * radius ** 2 - c.alpha_theta * (6 * lk ** 2 - 1)


def michell_margin(c: Coefficients, lk: int, lam: float) -> float:
    """sqrt(3) alpha_K - alpha_theta r_0^2 |Lk|: positive exactly when the Michell criterion, equation (19), holds."""
    _, r0 = equilibrium(c, lk, lam)
    return math.sqrt(3) * c.alpha_K - c.alpha_theta * r0 ** 2 * abs(lk)


def stable(c: Coefficients, lk: int, lam: float) -> bool:
    """Whether both criteria (18) and (19) hold strictly on the existing branch."""
    return exists(c, lk, lam) and eckhaus_margin(c, lk, lam) > 0 and michell_margin(c, lk, lam) > 0


def existence_threshold(c: Coefficients, lk: int) -> float:
    """The least lambda at which disc = 0, 12 alpha_T alpha_theta^2 Lk^4 / B^2; the branch exists above it."""
    b = c.alpha_K + c.alpha_theta * lk ** 2
    return 12 * c.alpha_T * c.alpha_theta ** 2 * lk ** 4 / b ** 2


def _root(f, lo: float, hi: float) -> float:
    """A root of f between lo and hi to the precision of the floating point (Brent's method)."""
    return brentq(f, lo, hi, xtol=1e-14, rtol=4 * 2.220446049250313e-16, maxiter=500)


def eckhaus_edge(c: Coefficients, lk: int, lo: float, hi: float) -> float:
    """The lambda in [lo, hi] at which the Eckhaus margin, equation (18), changes sign."""
    return _root(lambda lam: eckhaus_margin(c, lk, lam), lo, hi)


def michell_edge(c: Coefficients, lk: int, lo: float, hi: float) -> float:
    """The lambda in [lo, hi] at which the Michell margin, equation (19), changes sign."""
    return _root(lambda lam: michell_margin(c, lk, lam), lo, hi)


def detH0(c: Coefficients, lk: int, lam: float) -> float:
    """The closed form of equation (17): 16 pi^2 lambda r_0^2 sqrt(disc)."""
    _, r0 = equilibrium(c, lk, lam)
    return 16 * math.pi ** 2 * lam * r0 ** 2 * math.sqrt(disc(c, lk, lam))


def lambda_sur(c: Coefficients, lk: int) -> float:
    """The coercivity constant of Proposition 4.3 in the fixed-modulus limit, equation (24), with R_*^2 = B / alpha_T."""
    radius = math.sqrt((c.alpha_K + c.alpha_theta * lk ** 2) / c.alpha_T)
    return 3 * math.pi / (8 * radius) * (7 * c.alpha_K - math.sqrt(c.alpha_K ** 2 + 16 * c.alpha_theta ** 2 * lk ** 2))
