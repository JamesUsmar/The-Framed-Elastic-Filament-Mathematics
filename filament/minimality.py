"""The Fourier blocks of the second variation at the circles in closed form, for Proposition 4.5 and Figure 16.

What it is for: Proposition 4.5 says that the circles X*(0), X*(+1), X*(-1) at the declared parameters are strict local
minimisers of F_C. Its proof has two parts. The exact, rigorous part is carried out by
``proofs/local-minimality/local_minimality.py``, in sympy and ball arithmetic. This module gives the floating-point
numbers the paper prints beside that proof: the coercivity ratio of every Fourier mode on the slice Sigma, its least
value and the mode at which it is reached, its limit as n -> infinity, the zero modes at n = 1, and the agreement of
the closed form with the finite-difference Hessian of ``hessian.py``.

The closed form: in the polar-angle chart gamma = R((1 + u) cos phi, (1 + u) sin phi, w),
v = (r0 + rho)(cos(Lk phi + theta) e1 + sin(Lk phi + theta) e2), where e2 is the vertical projected onto the normal
plane and e1 = e2 x T, the second variation of G = F_C at alpha_ex = 0 is
D^2G[h, h] = 2 pi h0^T H_0 h0 + pi sum_{n >= 1} h_n^* H_n h_n for h = h0 + sum Re(h_n exp(i n phi)). Here H_n is the
Hermitian 4 x 4 matrix in the amplitudes (u, w, rho, theta) of ``block``. Its entries were obtained by symbolic
differentiation of the integrand of equation (4) in the proof script, and are transcribed here; ``fd_agreement``
checks their eigenvalues against the independent finite differences of ``hessian.mode_hessian``, and ``real_form``
gives the block in the real coordinates of that Hessian, so that the two can be compared entry by entry, signs
included (``tests/test_numerics.py``). Nothing is drawn from a cited
work.

What it reads: nothing; the coefficients are passed in. What it writes: nothing.

Guards: ``fd_agreement`` stops with a ``GuardError`` when the closed form and the finite differences disagree by more
than 1e-4 in any eigenvalue; ``summary`` stops when a block on the slice is not positive definite, or when H_1 does
not have exactly two zero eigenvalues.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from . import circle, hessian
from .paths import GuardError

N_MODES = 60          # the modes reported one by one, n = 0 to 60
N_SEARCH = 3000       # the modes searched for the least ratio


def block(c: circle.Coefficients, lk: int, lam: float, n: int) -> np.ndarray:
    """H_n, the Hermitian 4 x 4 block of the second variation in the amplitudes (u, w, rho, theta) of mode n."""
    radius, r0 = circle.equilibrium(c, lk, lam)
    a_t, a_k, a_th = c.alpha_T, c.alpha_K, c.alpha_theta
    big_r2 = radius ** 2
    pot = lam * (r0 ** 2 - 1) ** 2
    h = np.zeros((4, 4), dtype=complex)
    h[0, 0] = (8 * lk ** 2 * a_th * r0 ** 2 - 4 * lk ** 2 * a_th * n ** 2 * r0 ** 2 + big_r2 * n ** 2 * (4 * a_t + pot)
               + 8 * a_k * n ** 4 - 20 * a_k * n ** 2 + 8 * a_k) / (4 * radius)
    h[0, 1] = 2j * lk * a_th * n * r0 ** 2 * (n ** 2 - 2) / radius
    h[0, 2] = r0 * (-2 * lk ** 2 * a_th + big_r2 * lam * (r0 ** 2 - 1)) / radius
    h[0, 3] = -2j * lk * a_th * n * r0 ** 2 / radius
    h[1, 1] = n ** 2 * (-4 * lk ** 2 * a_th * r0 ** 2 + big_r2 * (4 * a_t + pot) + 8 * a_k * n ** 2 - 12 * a_k
                        + 8 * a_th * r0 ** 2) / (4 * radius)
    h[1, 2] = -4j * lk * a_th * n * r0 / radius
    h[1, 3] = 2 * a_th * n ** 2 * r0 ** 2 / radius
    h[2, 2] = (2 * lk ** 2 * a_th + big_r2 * lam * (3 * r0 ** 2 - 1) + 2 * a_th * n ** 2) / radius
    h[2, 3] = 4j * lk * a_th * n * r0 / radius
    h[3, 3] = 2 * a_th * n ** 2 * r0 ** 2 / radius
    return h + np.conj(np.triu(h, 1)).T


def real_form(h: np.ndarray) -> np.ndarray:
    """The block H_n, n >= 1, as the 8 x 8 matrix of second derivatives in the real coordinates of ``hessian.mode_hessian``.

    The coordinates are the cosine and sine coefficients (a1, a2, b1, b2, c1, c2, d1, d2) of (u, w, rho, theta). For
    h = Re(h_n exp(i n phi)) the cosine coefficients are Re h_n and the sine coefficients -Im h_n, so with
    H_n = A + i B the form pi h_n^* H_n h_n is pi (p^T A p + q^T A q + 2 p^T B q): the entry between two cosines or
    two sines is pi A, and between the cosine of one amplitude and the sine of another pi B.
    """
    a, b = np.real(h), np.imag(h)
    out = np.zeros((8, 8))
    for i in range(4):
        for j in range(4):
            out[2 * i, 2 * j] = out[2 * i + 1, 2 * j + 1] = np.pi * a[i, j]
            out[2 * i, 2 * j + 1] = np.pi * b[i, j]
            out[2 * i + 1, 2 * j] = -np.pi * b[i, j]
    return out


def slice_ratio(c: circle.Coefficients, lk: int, lam: float, n: int) -> float:
    """The least eigenvalue of H_n over the weights of the norm of X, on the coordinates the slice leaves free."""
    weights = np.array([1 + n ** 4, 1 + n ** 4, 1 + n ** 2, 1 + n ** 2], dtype=float)
    free = [0, 2] if n == 0 else ([2, 3] if n == 1 else [0, 1, 2, 3])
    h = block(c, lk, lam, n)[np.ix_(free, free)] / np.sqrt(np.outer(weights[free], weights[free]))
    return float(np.linalg.eigvalsh(h).min())


def limit_ratio(c: circle.Coefficients, lk: int, lam: float) -> float:
    """The limit of the ratio as n -> infinity: min(2 alpha_K, 2 alpha_theta, 2 alpha_theta r0^2) / R_*."""
    radius, r0 = circle.equilibrium(c, lk, lam)
    return min(2 * c.alpha_K, 2 * c.alpha_theta, 2 * c.alpha_theta * r0 ** 2) / radius


def fd_agreement(grid: hessian.Grid, c: circle.Coefficients, lk: int, lam: float, modes=(0, 1, 2, 3, 5)) -> float:
    """The largest difference between the eigenvalues of the closed form and of the finite-difference Hessian."""
    worst = 0.0
    for n in modes:
        ev = np.linalg.eigvalsh(block(c, lk, lam, n)) * np.pi * (2 if n == 0 else 1)
        exact = np.sort(np.concatenate([ev, np.zeros(4)] if n == 0 else [ev, ev]))
        fd = np.sort(np.linalg.eigvalsh(hessian.mode_hessian(grid, c, n, lk, lam)))
        worst = max(worst, float(np.abs(exact - fd).max()))
    if worst > 1e-4:
        raise GuardError(f"the closed-form blocks and the finite-difference Hessian differ by {worst:.2e} for Lk = {lk}")
    return worst


def summary(grid: hessian.Grid, c: circle.Coefficients, lk: int, lam: float) -> dict[str, Any]:
    """What the paper prints about the circle with linking number lk: ratios, least ratio, limit, zero modes, agreement."""
    ratios = [slice_ratio(c, lk, lam, n) for n in range(N_SEARCH + 1)]
    if min(ratios) <= 0:
        raise GuardError(f"a block on the slice is not positive definite for Lk = {lk}")
    ev1 = np.linalg.eigvalsh(block(c, lk, lam, 1))
    zeros = int(np.sum(np.abs(ev1) < 1e-9 * np.abs(ev1).max()))
    if zeros != 2:
        raise GuardError(f"H_1 has {zeros} zero eigenvalues for Lk = {lk}, not the two of the rigid motions")
    least = int(np.argmin(ratios))
    return {"ratios": ratios[:N_MODES + 1], "least_ratio": ratios[least], "least_mode": least,
            "limit_ratio": limit_ratio(c, lk, lam), "zero_modes_n1": zeros,
            "fd_agreement": fd_agreement(grid, c, lk, lam)}
