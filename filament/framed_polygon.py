"""A closed polygon with a normal field on its edges, in numpy alone: its frames, twist and exact writhe.

What it is for: the parts of ``filament/buckled.py`` that a reader of its results needs without JAX, so that the
paper's build (``filament/buckled_shape.py``) and the render script of the exploration can check a computed shape
against its record. ``filament/buckled.py`` takes ``polygon_writhe`` from here.

The frame. On edge j of the closed polygon x_0, ..., x_{N-1}, (u_j, w_j, t_j) is the right-handed orthonormal frame
carried from edge to edge by discrete parallel transport (the rotation about t_{j-1} x t_j that takes t_{j-1} to
t_j), starting from u_0, the vertical projected onto the normal plane of edge 0; going once round, it comes back
turned through the holonomy angle Phi. The field on edge j is v_j = Re(psi_j) u_j + Im(psi_j) w_j.

What it reads and writes: nothing. Written by Claude on 21 December 2026; nothing in it is drawn from a cited work.
"""
from __future__ import annotations

import math

import numpy as np


def _transport(v: np.ndarray, t_from: np.ndarray, t_to: np.ndarray) -> np.ndarray:
    """Discrete parallel transport of v from the normal plane of t_from to that of t_to."""
    c = float(t_from @ t_to)
    b = np.cross(t_from, t_to)
    return v * c + np.cross(b, v) + b * float(b @ v) / (1.0 + c)


def frames(x) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Unit tangents t_j, transported frames u_j and w_j on the edges of the closed polygon x, and the holonomy Phi."""
    x = np.asarray(x, dtype=float)
    e = np.roll(x, -1, axis=0) - x
    t = e / np.linalg.norm(e, axis=1)[:, None]
    up = np.array([0.0, 0.0, 1.0])
    u = np.empty_like(t)
    u[0] = up - (up @ t[0]) * t[0]
    u[0] /= np.linalg.norm(u[0])
    for j in range(1, len(t)):
        a = _transport(u[j - 1], t[j - 1], t[j])
        a -= (a @ t[j]) * t[j]
        u[j] = a / np.linalg.norm(a)
    w = np.cross(t, u)
    back = _transport(u[-1], t[-1], t[0])
    return t, u, w, math.atan2(float(back @ w[0]), float(back @ u[0]))


def field(x, psi) -> np.ndarray:
    """The field on the edges as 3-vectors, v_j = Re(psi_j) u_j + Im(psi_j) w_j."""
    _, u, w, _ = frames(x)
    psi = np.asarray(psi)
    return psi.real[:, None] * u + psi.imag[:, None] * w


def twist(x, psi) -> float:
    """Tw: the turning of psi relative to parallel transport round the loop, divided by 2 pi."""
    _, _, _, phi = frames(x)
    psi = np.asarray(psi, dtype=complex)
    before = np.roll(psi, 1)
    before[0] = np.exp(1j * phi) * psi[-1]
    return float(np.sum(np.angle(psi * np.conj(before))) / (2 * math.pi))


def polygon_writhe(x) -> float:
    """The writhe of a closed polygon, exactly: the Gauss double integral done segment by segment.

    For two straight segments the Gauss integral is the signed solid angle that one subtends as seen along the other,
    divided by 4 pi; the solid angle is the area of the spherical quadrilateral whose corners are the unit normals
    n1 = r13 x r14, n2 = r14 x r24, n3 = r24 x r23, n4 = r23 x r13 (normalised), r_ab being the vector from end a
    to end b (ends 1, 2 of the first segment, 3, 4 of the second), which is the sum of the arcsines of n1.n2, n2.n3,
    n3.n4 and n4.n1, with the sign of (r34 x r12).r13. Neighbouring segments and a segment with itself give nothing.
    Unlike a midpoint sum it stays exact when two strands come closer than the spacing of the vertices;
    ``tests/test_buckled.py`` compares it with a fine Gauss sum.
    """
    p1 = np.asarray(x, dtype=float)
    p2 = np.roll(p1, -1, axis=0)
    n = len(p1)
    a1, a2 = p1[:, None, :], p2[:, None, :]
    b1, b2 = p1[None, :, :], p2[None, :, :]
    r13, r14, r23, r24 = b1 - a1, b2 - a1, b1 - a2, b2 - a2

    def unit(v):
        """v divided by its length (zero where it has none)."""
        norm = np.linalg.norm(v, axis=-1, keepdims=True)
        return np.divide(v, norm, out=np.zeros_like(v), where=norm > 1e-300)

    n1, n2 = unit(np.cross(r13, r14)), unit(np.cross(r14, r24))
    n3, n4 = unit(np.cross(r24, r23)), unit(np.cross(r23, r13))
    asin = lambda u, v: np.arcsin(np.clip(np.sum(u * v, axis=-1), -1.0, 1.0))  # noqa: E731
    omega = asin(n1, n2) + asin(n2, n3) + asin(n3, n4) + asin(n4, n1)
    r12 = (p2 - p1)[:, None, :]
    r34 = (p2 - p1)[None, :, :]
    sign = np.sign(np.sum(np.cross(r34, r12) * r13, axis=-1))
    idx = np.arange(n)
    sep = np.abs(idx[:, None] - idx[None, :])
    sep = np.minimum(sep, n - sep)
    return float(np.sum(np.where(sep > 1, omega * sign, 0.0)) / (4 * math.pi))
