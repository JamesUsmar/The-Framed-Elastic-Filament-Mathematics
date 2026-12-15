"""Shared numerical geometry for ``scaling_check.py`` and ``strands.py``: the terms of F_C on closed curves.

What it is for: obstruction 4 of Section 6 of the paper. It evaluates, in floating point, the five terms of F_C
(equation (4) of the paper) on a smooth closed curve gamma with a normal field v, both sampled at n equally spaced
parameter values, and the Moebius energies: the self-energy E_M of one curve (round circle = 4) and the mutual energy
of two disjoint curves, the double integral of |x - y|^-2 over ORDERED pairs of points (so a pair of strands
contributes it twice to the energy of their union). Derivatives are spectral (FFT), integrals are the periodic
trapezium rule; the diagonal of the self-energy takes the limit value kappa^2 / 12 of its integrand.

Nothing is drawn from a cited work beyond the definition of E_M that the paper itself uses. It reads nothing, writes
nothing, and is not run on its own: ``scaling_check.py`` and ``strands.py`` import it and test it (circle = 4,
closed form for two coaxial circles, convergence in n).
"""
from __future__ import annotations

import numpy as np


class GuardError(RuntimeError):
    """A check that the note relies on has failed."""


def need(cond, text):
    """Stop unless a condition holds; print the line otherwise."""
    if not cond:
        raise GuardError(text)
    print("  ok   " + text)


def ddu(f):
    """Spectral derivative with respect to u of a periodic array sampled on u = 2 pi k / n (axis 0)."""
    n = f.shape[0]
    k = np.fft.fftfreq(n, 1.0 / n)
    if n % 2 == 0:
        k[n // 2] = 0.0
    shape = (n,) + (1,) * (f.ndim - 1)
    return np.real(np.fft.ifft(1j * k.reshape(shape) * np.fft.fft(f, axis=0), axis=0))


def frame(gamma):
    """Speed, unit tangent, curvature vector K = d_s T and the weights ds of a sampled closed curve."""
    n = gamma.shape[0]
    g1 = ddu(gamma)
    speed = np.linalg.norm(g1, axis=1)
    tangent = g1 / speed[:, None]
    kvec = ddu(tangent) / speed[:, None]
    return speed, tangent, kvec, speed * (2 * np.pi / n)


def local_terms(gamma, v):
    """(L, int |K|^2 ds, int |nabla_s^perp v|^2 ds, int (|v|^2 - 1)^2 ds) and j = (v x nabla^perp v) . T at the nodes."""
    speed, tangent, kvec, ds = frame(gamma)
    dv = ddu(v) / speed[:, None]
    cov = dv + np.sum(v * kvec, axis=1)[:, None] * tangent
    r2 = np.sum(v * v, axis=1)
    j = np.sum(np.cross(v, cov) * tangent, axis=1)
    return (ds.sum(), np.sum(np.sum(kvec ** 2, axis=1) * ds), np.sum(np.sum(cov ** 2, axis=1) * ds),
            np.sum((r2 - 1) ** 2 * ds), j)


def mobius_self(gamma):
    """E_M of one closed curve: double integral of |x-y|^-2 - d(x,y)^-2, d the shorter arc length; circle = 4.

    Computed as 4 + the double integral of |x-y|^-2 - (pi/L)^2 / sin^2(pi (s-t)/L), where s, t are arc lengths and L
    the length: the subtracted function is |x-y|^-2 for the round circle of length L, whose E_M is exactly 4, and the
    difference is smooth and periodic, so the trapezium rule converges fast. Its value on the diagonal is the limit
    kappa^2/12 - pi^2/(3 L^2).
    """
    n = gamma.shape[0]
    speed, _, kvec, ds = frame(gamma)
    length = ds.sum()
    mean = speed.mean()
    k = np.fft.fftfreq(n, 1.0 / n)
    sh = np.fft.fft(speed - mean)
    with np.errstate(divide="ignore", invalid="ignore"):
        anti = np.where(k != 0, sh / (1j * np.where(k != 0, k, 1.0)), 0.0)
    arc = mean * 2 * np.pi * np.arange(n) / n + np.real(np.fft.ifft(anti))
    d2 = np.sum((gamma[:, None, :] - gamma[None, :, :]) ** 2, axis=2)
    da = arc[:, None] - arc[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        integrand = 1.0 / d2 - (np.pi / length) ** 2 / np.sin(np.pi * da / length) ** 2
    np.fill_diagonal(integrand, np.sum(kvec ** 2, axis=1) / 12.0 - np.pi ** 2 / (3 * length ** 2))
    return 4.0 + float(ds @ integrand @ ds)


def mobius_mutual(gamma1, gamma2):
    """The mutual energy of two disjoint closed curves: the double integral of |x-y|^-2 ds dt (one ordered pair)."""
    ds1, ds2 = frame(gamma1)[3], frame(gamma2)[3]
    d2 = np.sum((gamma1[:, None, :] - gamma2[None, :, :]) ** 2, axis=2)
    return float(ds1 @ (1.0 / d2) @ ds2)


def coaxial_mutual(r1, z1, r2, z2):
    """Closed form of the mutual energy (one ordered pair) of two coaxial circles of radii r1, r2 at heights z1, z2.

    int int r1 r2 dphi dpsi / (r1^2 + r2^2 + h^2 - 2 r1 r2 cos(phi - psi)) with h = z1 - z2, and
    int_0^2pi dphi / (A - B cos phi) = 2 pi / sqrt(A^2 - B^2), give 4 pi^2 r1 r2 / sqrt(((r1-r2)^2 + h^2)((r1+r2)^2 + h^2)).
    """
    h2 = (z1 - z2) ** 2
    return 4 * np.pi ** 2 * r1 * r2 / np.sqrt(((r1 - r2) ** 2 + h2) * ((r1 + r2) ** 2 + h2))
