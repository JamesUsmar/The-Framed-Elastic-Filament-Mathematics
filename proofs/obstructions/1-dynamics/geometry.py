"""Shared numerical geometry for the note ``note.md`` on obstruction 1 (dynamics): fields on a periodic grid.

What it is for: ``dynamics.py`` beside this file. It holds the spectral derivative, the geometric quantities of a
framed filament (gamma, v) sampled on a uniform periodic grid (unit tangent T, curvature vector K, the normal-bundle
derivative nabla_s), the density of G = F_C at alpha_ex = 0 (equation (4) of the paper), the first-variation fields
A_perp and B of the note (Lemma 1), and the polar-angle chart of Proposition 4.5.

Every routine is written so that it stays analytic in its inputs (no abs, no conj, no .real inside), so that a
derivative may be taken by the complex-step method: f'(x) = Im f(x + i h) / h with h = 1e-30, exact to rounding.

Arrays have shape (..., N, 3) with the curve parameter on axis -2. Nothing is drawn from a cited work; the formulas
are the paper's own (equation (4)) and the note's. What it reads: nothing. What it writes: nothing. It is not run
on its own; ``python proofs/obstructions/1-dynamics/dynamics.py`` uses it.
"""
from __future__ import annotations

import numpy as np


def _deriv_real(f: np.ndarray, axis: int) -> np.ndarray:
    """Spectral derivative of a real 2 pi-periodic array along ``axis``; the result is real."""
    n = f.shape[axis]
    k = np.fft.rfftfreq(n, 1.0 / n)
    if n % 2 == 0:
        k[-1] = 0.0
    shape = [1] * f.ndim
    shape[axis] = k.size
    return np.fft.irfft(1j * k.reshape(shape) * np.fft.rfft(f, axis=axis), n=n, axis=axis)


def deriv(f: np.ndarray, axis: int) -> np.ndarray:
    """Spectral derivative of a 2 pi-periodic array along ``axis``.

    Real and imaginary parts are differentiated separately, so that rounding in the real part (about 1e-16) never
    leaks into an imaginary part of size 1e-30: this keeps the complex-step method exact.
    """
    if np.iscomplexobj(f):
        return _deriv_real(f.real, axis) + 1j * _deriv_real(f.imag, axis)
    return _deriv_real(f, axis)


def dot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Bilinear (not Hermitian) dot product on the last axis."""
    return np.sum(a * b, axis=-1)


def cross(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Cross product on the last axis, bilinear."""
    return np.stack([a[..., 1] * b[..., 2] - a[..., 2] * b[..., 1],
                     a[..., 2] * b[..., 0] - a[..., 0] * b[..., 2],
                     a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]], axis=-1)


class Filament:
    """The geometric fields of a sampled pair (gamma, v); ``uaxis`` is the axis of the curve parameter."""

    def __init__(self, gam: np.ndarray, v: np.ndarray, uaxis: int = -2):
        """Compute speed, unit tangent and curvature vector of gamma, and keep v (assumed normal to gamma)."""
        self.uaxis = uaxis
        self.gam, self.v = gam, v
        gu = deriv(gam, uaxis)
        self.speed = np.sqrt(dot(gu, gu))
        self.T = gu / self.speed[..., None]
        self.K = self.ds(self.T)

    def ds(self, f: np.ndarray) -> np.ndarray:
        """Arc-length derivative of a vector field along the curve."""
        return deriv(f, self.uaxis) / self.speed[..., None]

    def ds_scalar(self, f: np.ndarray) -> np.ndarray:
        """Arc-length derivative of a scalar field along the curve."""
        return deriv(f, self.uaxis + 1) / self.speed

    def perp(self, f: np.ndarray) -> np.ndarray:
        """Projection of a vector field onto the normal planes."""
        return f - dot(f, self.T)[..., None] * self.T

    def nab(self, f: np.ndarray) -> np.ndarray:
        """Normal-bundle derivative nabla_s of a normal field: the normal part of its arc-length derivative."""
        return self.perp(self.ds(f))


def energy_density(fil: Filament, p: dict) -> np.ndarray:
    """Density of G with respect to ds: alpha_T + alpha_K |K|^2 + alpha_theta |nabla_s v|^2 + lambda/4 (|v|^2-1)^2."""
    nv = fil.nab(fil.v)
    return (p["aT"] + p["aK"] * dot(fil.K, fil.K) + p["ath"] * dot(nv, nv)
            + 0.25 * p["lam"] * (dot(fil.v, fil.v) - 1.0) ** 2)


def energy(fil: Filament, p: dict) -> np.ndarray:
    """G as the periodic trapezoid sum of the density over the curve parameter (one value per leading index)."""
    n = fil.gam.shape[fil.uaxis]
    ax = fil.uaxis + 1 if fil.uaxis < 0 else fil.uaxis
    return np.sum(energy_density(fil, p) * fil.speed, axis=ax) * (2 * np.pi / n)


def first_variation_fields(fil: Filament, p: dict) -> tuple[np.ndarray, np.ndarray]:
    """A_perp and B of Lemma 1 of the note: dG = int (<A_perp, xi_perp> + <B, eta_tilde>) ds."""
    T, K, v = fil.T, fil.K, fil.v
    nv = fil.nab(v)
    w_pot = 0.25 * p["lam"] * (dot(v, v) - 1.0) ** 2
    j = dot(cross(T, v), nv)
    a_perp = (p["aK"] * (2 * fil.nab(fil.nab(K)) + dot(K, K)[..., None] * K)
              - (p["aT"] + w_pot - p["ath"] * dot(nv, nv))[..., None] * K
              - 2 * p["ath"] * fil.nab(j[..., None] * cross(T, K)))
    b = -2 * p["ath"] * fil.nab(nv) + p["lam"] * (dot(v, v) - 1.0)[..., None] * v
    return a_perp, b


def chart_fields(coef: np.ndarray, radius, r0, lk: int, n_grid: int) -> tuple[np.ndarray, np.ndarray]:
    """gamma and v on the grid from Fourier coefficients of (u, w, rho, theta) in the polar-angle chart.

    ``coef`` has shape (..., 4, 2 m + 1): for each of u, w, rho, theta the coefficients (a_0, a_1c, a_1s, ...).
    gamma = R((1+u) cos phi, (1+u) sin phi, w), v = (r0+rho)(cos(Lk phi+theta) e1 + sin(Lk phi+theta) e2), with e2 the
    vertical projected onto the normal plane and e1 = T x e2 (the chart of Proposition 4.5).
    """
    phi = 2 * np.pi * np.arange(n_grid) / n_grid
    m = (coef.shape[-1] - 1) // 2
    basis = [np.ones(n_grid)]
    for k in range(1, m + 1):
        basis += [np.cos(k * phi), np.sin(k * phi)]
    f = coef @ np.array(basis)                      # (..., 4, N)
    u, w, rho, th = f[..., 0, :], f[..., 1, :], f[..., 2, :], f[..., 3, :]
    gam = np.stack([radius * (1 + u) * np.cos(phi), radius * (1 + u) * np.sin(phi), radius * w], axis=-1)
    gu = deriv(gam, -2)
    T = gu / np.sqrt(dot(gu, gu))[..., None]
    z = np.zeros_like(T)
    z[..., 2] = 1.0
    e2 = (z - T[..., 2:3] * T) / np.sqrt(1 - T[..., 2] ** 2)[..., None]
    e1 = cross(T, e2)
    ang = lk * phi + th
    v = (r0 + rho)[..., None] * (np.cos(ang)[..., None] * e1 + np.sin(ang)[..., None] * e2)
    return gam, v
