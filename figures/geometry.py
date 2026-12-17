"""The geometry the rendered figures share: closed curves, the paper's normal frame, and linking, writhe and twist.

What it is for: the figures that are rendered as three-dimensional models draw framed filaments, that is, a closed
curve gamma with a field v of vectors normal to it. This module builds such curves and fields from the paper's own
formulas (the frame of Theorem 4.1 and the chart of equation (31)), measures them (curvature, the density of the
Moebius energy, the linking number, the writhe and the twist) and guards what a figure may assert about them. It
uses numpy alone and draws nothing, so that it can be tested without Blender.

Conventions. A closed curve is an array of shape (N, 3): N points equally spaced in the parameter phi on
[0, 2 pi), the first point not repeated. Derivatives in phi are spectral, which is exact for the trigonometric
curves drawn here. The normal field is v = r (cos(theta) e1 + sin(theta) e2) in the frame of Theorem 4.1, in which
e2 is the vertical projected onto the normal plane.

The orientation of the frame is the one setting of this module, ``FRAME``. With ``"e2 x T"`` the first vector is
e1 = e2 x T, so that (e1, e2, T) is right-handed: on a circle run through anticlockwise e1 points to the centre,
and a field that turns as theta = Lk phi has the usual linking number Lk with its curve (the Gauss integral of the
curve and its push-off along v). With ``"T x e2"`` the frame is the mirror image, e1 points outwards, and the same
turning has the usual linking number -Lk. ``linking_number``, ``writhe`` and ``twist`` count in the sense of the
frame, so that under either setting the circle of equation (16) with theta = Lk phi has linking number Lk and the
identity Lk = Wr + Tw of Section 2 holds between them. Every rendered figure takes the orientation from here.

Sources: the identity Lk = Wr + Tw is that of Calugareanu (doi:10.21136/CMJ.1961.100486), White
(doi:10.2307/2373348) and Fuller (doi:10.1073/pnas.68.4.815), the entries Calugareanu1961, White1969 and
Fuller1971 of the paper; the Moebius energy is that of Freedman, He and Wang (doi:10.2307/2946626, their
equation for E(gamma) as a double integral), the entry Freedman1994.

What it reads and writes: nothing.

Guards (each raises ``GeometryError``): a curve must be an (N, 3) array of finite numbers with N >= 16 and nowhere
zero speed (``require_curve``); the frame is refused where the tangent is nearly vertical (``paper_frame``); a
field said to be normal must be normal (``require_normal``); a linking number said to be an integer must be one
(``require_linking``).
"""
from __future__ import annotations

import numpy as np


FRAME = "e2 x T"                       # the orientation of the normal frame: "e2 x T" or its mirror image "T x e2"


class GeometryError(RuntimeError):
    """A guard of the geometry has stopped a figure: a curve or a field is not what the figure says it is."""


def hand() -> int:
    """+1 when the frame (e1, e2, T) is right-handed, -1 when it is the mirror image. Stops on any other setting."""
    if FRAME not in ("e2 x T", "T x e2"):
        raise GeometryError(f"the frame is 'e2 x T' or 'T x e2', not {FRAME!r}")
    return 1 if FRAME == "e2 x T" else -1


def angles(n: int) -> np.ndarray:
    """The n parameter values phi = 2 pi k / n of a closed curve."""
    return 2 * np.pi * np.arange(n) / n


def deriv(f: np.ndarray) -> np.ndarray:
    """The spectral derivative in phi of a periodic array sampled at ``angles(len(f))`` (along the first axis)."""
    f = np.asarray(f, dtype=float)
    wave = np.fft.fftfreq(len(f), 1 / len(f))
    shape = (len(f),) + (1,) * (f.ndim - 1)
    return np.real(np.fft.ifft(1j * wave.reshape(shape) * np.fft.fft(f, axis=0), axis=0))


def require_curve(points: np.ndarray) -> np.ndarray:
    """The curve as a float array, after checking its shape, that it is finite and that its speed is nowhere zero."""
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or len(points) < 16:
        raise GeometryError(f"a closed curve is an (N, 3) array with N >= 16, not {points.shape}")
    if not np.isfinite(points).all():
        raise GeometryError("a curve has a point that is not finite")
    if np.linalg.norm(deriv(points), axis=1).min() < 1e-9:
        raise GeometryError("a curve has zero speed somewhere, so it has no tangent there")
    return points


def tangent(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The unit tangent T and the speed |d gamma / d phi| at each point of a closed curve."""
    velocity = deriv(require_curve(points))
    speed = np.linalg.norm(velocity, axis=1)
    return velocity / speed[:, None], speed


def length(points: np.ndarray) -> float:
    """The length of a closed curve."""
    return float(tangent(points)[1].sum() * 2 * np.pi / len(points))


def curvature(points: np.ndarray) -> np.ndarray:
    """The curvature vector K = dT/ds at each point of a closed curve."""
    unit, speed = tangent(points)
    return deriv(unit) / speed[:, None]


def paper_frame(points: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The tangent and the normal frame (T, e1, e2) of Theorem 4.1: e2 the vertical projected onto the normal plane.

    The first vector is e2 x T or T x e2 as ``FRAME`` says. Stops where the tangent is within about ten degrees of
    the vertical, where that frame is not defined.
    """
    unit, _ = tangent(points)
    if np.abs(unit[:, 2]).max() > 0.985:
        raise GeometryError("the frame of Theorem 4.1 is not defined where the tangent is vertical")
    vertical = np.array([0.0, 0.0, 1.0])
    e2 = vertical - unit[:, 2:3] * unit
    e2 /= np.linalg.norm(e2, axis=1)[:, None]
    return unit, hand() * np.cross(e2, unit), e2


def normal_field(points: np.ndarray, modulus, angle) -> np.ndarray:
    """The normal field v = r (cos(theta) e1 + sin(theta) e2) of equation (31), for arrays or constants r and theta."""
    _, e1, e2 = paper_frame(points)
    modulus = np.broadcast_to(np.asarray(modulus, dtype=float), (len(points),))
    angle = np.broadcast_to(np.asarray(angle, dtype=float), (len(points),))
    return modulus[:, None] * (np.cos(angle)[:, None] * e1 + np.sin(angle)[:, None] * e2)


def covariant_derivative(points: np.ndarray, field: np.ndarray) -> np.ndarray:
    """The normal-bundle covariant derivative of equation (2): the part of dv/ds that lies in the normal plane."""
    unit, speed = tangent(points)
    rate = deriv(np.asarray(field, dtype=float)) / speed[:, None]
    return rate - (rate * unit).sum(1)[:, None] * unit


def require_normal(points: np.ndarray, field: np.ndarray, tolerance: float = 1e-9) -> None:
    """Stop unless the field is normal to the curve at every point (v . T = 0, the constraint of Definition 2.1)."""
    unit, _ = tangent(points)
    worst = float(np.abs((np.asarray(field, dtype=float) * unit).sum(1)).max())
    if worst > tolerance:
        raise GeometryError(f"the field is not normal to the curve: v . T reaches {worst:.2e}")


def circle(radius: float, n: int = 512) -> np.ndarray:
    """The circle of the given radius in the plane z = 0, centred at the origin, run through anticlockwise."""
    phi = angles(n)
    return radius * np.stack([np.cos(phi), np.sin(phi), np.zeros(n)], axis=1)


def chart(radius: float, u, w, n: int = 512) -> np.ndarray:
    """The curve R ((1 + u) cos phi, (1 + u) sin phi, w) of equation (31), for arrays or constants u and w."""
    phi = angles(n)
    u = np.broadcast_to(np.asarray(u, dtype=float), (n,))
    w = np.broadcast_to(np.asarray(w, dtype=float), (n,))
    return radius * np.stack([(1 + u) * np.cos(phi), (1 + u) * np.sin(phi), w], axis=1)


def gauss_linking(first: np.ndarray, second: np.ndarray) -> float:
    """The Gauss linking integral of two disjoint closed curves, with the usual right-handed sign."""
    a, b = require_curve(first), require_curve(second)
    da, db = deriv(a) * (2 * np.pi / len(a)), deriv(b) * (2 * np.pi / len(b))
    total = 0.0
    for i in range(len(a)):
        gap = a[i] - b
        total += float((np.cross(da[i], db) * gap).sum(1) @ (np.linalg.norm(gap, axis=1) ** -3))
    return total / (4 * np.pi)


def linking_number(points: np.ndarray, field: np.ndarray, offset: float = 0.05) -> float:
    """The linking number of a curve and its push-off along a nowhere-zero normal field, counted in the frame's sense.

    The push-off is gamma + offset * v / |v|; the value is the Gauss linking integral, with its sign changed when
    the frame is the mirror image (see the head of this module). It is computed numerically, so it is close to an
    integer and not exactly one.
    """
    field = np.asarray(field, dtype=float)
    size = np.linalg.norm(field, axis=1)
    if size.min() < 1e-9:
        raise GeometryError("the linking number is not defined where the field vanishes")
    return hand() * gauss_linking(points, require_curve(points) + offset * field / size[:, None])


def require_linking(points: np.ndarray, field: np.ndarray, expected: int, tolerance: float = 0.02) -> float:
    """Stop unless the linking number of the framed curve is the integer the figure says it is; returns the value."""
    value = linking_number(points, field)
    if abs(value - expected) > tolerance:
        raise GeometryError(f"the figure says the linking number is {expected}, and it is {value:.4f}")
    return value


def writhe(points: np.ndarray) -> float:
    """The writhe of a closed curve, the Gauss integral of the curve with itself, counted in the frame's sense."""
    a = require_curve(points)
    da = deriv(a) * (2 * np.pi / len(a))
    total = 0.0
    for i in range(len(a)):
        gap = a[i] - a
        distance = np.linalg.norm(gap, axis=1)
        distance[i] = np.inf
        total += float((np.cross(da[i], da) * gap).sum(1) @ distance ** -3)
    return hand() * total / (4 * np.pi)


def twist(points: np.ndarray, field: np.ndarray) -> float:
    """The total twist of a nowhere-zero normal field about its curve, in turns, counted in the frame's sense."""
    unit, _ = tangent(points)
    field = np.asarray(field, dtype=float)
    hat = field / np.linalg.norm(field, axis=1)[:, None]
    rate = (np.cross(unit, hat) * deriv(hat)).sum(1)
    return hand() * float(rate.sum() * 2 * np.pi / len(points)) / (2 * np.pi)


def mobius_density(points: np.ndarray) -> np.ndarray:
    """The density of the Moebius energy along a closed curve: its integral over arc length is E_M.

    At the point gamma(u) it is the integral over the rest of the curve of 1 / |gamma(u) - gamma(v)|^2 less
    1 / d(u, v)^2, d being the distance along the curve (Freedman, He and Wang). As v tends to u the integrand
    tends to a twelfth of the squared curvature, which is the value used there. On a round circle the density is
    the same at every point and integrates to 4, the least value of E_M; where two strands of a curve come close
    it is large.
    """
    a = require_curve(points)
    _, speed = tangent(a)
    bend = (curvature(a) ** 2).sum(1)
    step = speed * 2 * np.pi / len(a)
    arc = np.concatenate([[0.0], np.cumsum((step[:-1] + step[1:]) / 2)])
    total = float(step.sum())
    density = np.zeros(len(a))
    for i in range(len(a)):
        along = np.abs(arc - arc[i])
        along = np.minimum(along, total - along)
        chord = np.linalg.norm(a - a[i], axis=1)
        chord[i], along[i] = 1.0, 1.0
        term = chord ** -2 - along ** -2
        term[i] = bend[i] / 12
        density[i] = float(term @ step)
    return density


def mobius_energy(points: np.ndarray) -> float:
    """The Moebius energy E_M of a closed curve, the integral of ``mobius_density`` over its arc length."""
    _, speed = tangent(points)
    return float(mobius_density(points) @ (speed * 2 * np.pi / len(points)))


def transport_frames(points: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """A frame (T, a, b) carried along a closed curve without twisting, closed up by spreading its holonomy evenly.

    It is used to sweep a round tube about the curve; because the tube is round, the frame's own turning does not
    show, and it serves only to keep the mesh from shearing where the curve closes.
    """
    unit, _ = tangent(points)
    n = len(unit)
    start = np.cross(unit[0], [0.0, 0.0, 1.0])
    if np.linalg.norm(start) < 1e-6:
        start = np.cross(unit[0], [1.0, 0.0, 0.0])
    first = np.zeros((n + 1, 3))
    first[0] = start / np.linalg.norm(start)
    for i in range(n):
        nxt = unit[(i + 1) % n]
        carried = first[i] - (first[i] @ nxt) * nxt
        first[i + 1] = carried / np.linalg.norm(carried)
    second0 = np.cross(unit[0], first[0])
    holonomy = np.arctan2(first[n] @ second0, first[n] @ first[0])
    turn = -holonomy * np.arange(n) / n
    second = np.cross(unit, first[:n])
    a = np.cos(turn)[:, None] * first[:n] + np.sin(turn)[:, None] * second
    return unit, a, np.cross(unit, a)
