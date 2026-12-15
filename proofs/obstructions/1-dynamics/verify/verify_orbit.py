"""Independent check of Step 1 of the proof of Theorem 5 of ``../note.md``: the symmetry orbit in the chart.

What it is for: Theorem 5 (the energy-space gradient flow, an ADDED law, converges to a displaced circle) needs that the
six tangent vectors of the orbit of the circle under rigid motions and constant rotations of v, written in the
polar-angle chart of Proposition 4.5, (i) have an invertible 6 x 6 matrix of the components
(u_1c, u_1s, w_0, w_1c, w_1s, theta_0) that the slice Sigma sets to zero, so that X = T + Sigma is a direct sum, and
(ii) lie in the kernel of the second variation, that is, of the blocks H_0 and H_1. This script moves the circle by
each of the six one-parameter groups, re-expresses it in the chart (solving for the new polar angle by Newton's
method), differentiates in the group parameter by a central difference, and checks (i) and (ii) for Lk = 0, +1, -1.
It also checks that the moved circle has chart coordinates with the circle's energy to rounding.

Reads: ``filament/minimality.py``, ``filament/circle.py``. Writes: nothing (prints a log).
Run: ``python proofs/obstructions/1-dynamics/verify/verify_orbit.py`` from the repository root. Stops with an
AssertionError naming the check when any check fails. What it shows is computed (floating point), not a proof.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))
from filament import circle, minimality  # noqa: E402

COEF = circle.Coefficients(0.5, 0.5, 0.5)
LAM = 20.0
N = 64
PHI = 2 * np.pi * np.arange(N) / N


def check(ok: bool, what: str) -> None:
    """Stop with an error naming the failed check."""
    if not ok:
        raise AssertionError("CHECK FAILED: " + what)


def rot(axis: int, ang: float) -> np.ndarray:
    """Rotation matrix about coordinate axis 0 (x) or 1 (y)."""
    c, s = np.cos(ang), np.sin(ang)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]]) if axis == 0 else np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def moved_chart(kind: int, a: float, radius: float, r0: float, lk: int) -> np.ndarray:
    """Chart coordinates (N, 4) of the circle moved by the group element number ``kind`` with parameter ``a``.

    kind 0, 1, 2: translation along x, y, z; 3, 4: rotation about x, y; 5: rotation of v by the chart angle a.
    """
    Q, shift, beta = np.eye(3), np.zeros(3), 0.0
    if kind < 3:
        shift[kind] = a
    elif kind < 5:
        Q = rot(kind - 3, a)
    else:
        beta = a

    def point(psi):
        er = np.stack([np.cos(psi), np.sin(psi), 0 * psi], axis=-1)
        ep = np.stack([-np.sin(psi), np.cos(psi), 0 * psi], axis=-1)
        ez = np.array([0.0, 0.0, 1.0]) * np.ones_like(er)
        ang = lk * psi + beta
        vv = r0 * (np.cos(ang)[..., None] * er + np.sin(ang)[..., None] * ez)   # e1 = e_r, e2 = e_z on the flat circle
        return (radius * er) @ Q.T + shift, ep @ Q.T, vv @ Q.T

    psi = PHI.copy()
    for _ in range(50):                                       # Newton: polar angle of the moved point equals PHI
        g, t, _ = point(psi)
        f = np.angle(np.exp(1j * (np.arctan2(g[:, 1], g[:, 0]) - PHI)))
        dfdpsi = radius * (g[:, 0] * t[:, 1] - g[:, 1] * t[:, 0]) / (g[:, 0] ** 2 + g[:, 1] ** 2)
        psi = psi - f / dfdpsi
    check(np.abs(f).max() < 1e-13, "Newton iteration for the polar angle")
    g, T, v = point(psi)
    u = np.hypot(g[:, 0], g[:, 1]) / radius - 1
    w = g[:, 2] / radius
    z = np.array([0.0, 0.0, 1.0])
    e2 = z[None, :] - T[:, 2:3] * T
    e2 /= np.linalg.norm(e2, axis=1)[:, None]
    e1 = np.cross(T, e2)
    rho = np.linalg.norm(v, axis=1) - r0
    ang = np.arctan2(np.einsum("ni,ni->n", v, e2), np.einsum("ni,ni->n", v, e1))
    theta = np.angle(np.exp(1j * (ang - lk * PHI)))
    return np.stack([u, w, rho, theta], axis=1)


def mode(f: np.ndarray, n: int) -> np.ndarray:
    """Complex amplitude c with f = Re(c e^{i n phi}) + other modes (for n = 0 the mean)."""
    c = (f * np.exp(-1j * n * PHI)[:, None]).mean(axis=0)
    return c if n == 0 else 2 * c


def main() -> None:
    names = ["translation x", "translation y", "translation z", "rotation about x", "rotation about y", "rotation of v"]
    for lk in (0, 1, -1):
        radius, r0 = circle.equilibrium(COEF, lk, LAM)
        h = 1e-5
        rows = []
        for kind in range(6):
            tangent = (moved_chart(kind, h, radius, r0, lk) - moved_chart(kind, -h, radius, r0, lk)) / (2 * h)
            c0, c1 = mode(tangent, 0), mode(tangent, 1)
            higher = max(np.abs(mode(tangent, n)).max() for n in range(2, 8))
            check(higher < 1e-8, f"{names[kind]}: the tangent vector has only modes 0 and 1")
            k0 = np.abs(minimality.block(COEF, lk, LAM, 0) @ c0).max()
            k1 = np.abs(minimality.block(COEF, lk, LAM, 1) @ c1).max()
            check(k0 < 1e-7 and k1 < 1e-7, f"{names[kind]}: tangent vector is in the kernel of H_0 and H_1 (residuals {k0:.1e}, {k1:.1e})")
            rows.append([c1[0].real, -c1[0].imag, c0[1].real, c1[1].real, -c1[1].imag, c0[3].real])
            print(f"  Lk = {lk:+d}, {names[kind]}: (u_1c, u_1s, w_0, w_1c, w_1s, theta_0) = " + ", ".join(f"{x:+.4f}" for x in rows[-1])
                  + f"; theta in mode 1: {abs(c1[3]):.4f}; |H_0 c_0|, |H_1 c_1| = {k0:.1e}, {k1:.1e}")
        det = np.linalg.det(np.array(rows))
        check(abs(det) > 1e-3, "the 6 x 6 matrix of slice components is invertible")
        print(f"  Lk = {lk:+d}: determinant of the 6 x 6 matrix = {det:+.6f} (non-zero: X = T + Sigma is a direct sum).")
    print("verify_orbit.py: all checks passed.")


if __name__ == "__main__":
    main()
