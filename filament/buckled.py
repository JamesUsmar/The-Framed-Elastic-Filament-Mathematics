"""A discretised F_C on a closed polygon, and the families of buckled shapes that leave the circles of Theorem 4.1.

What it is for: a numerical exploration, asked for by the author on 20 December 2026, of the question that Remark 4.2
leaves open: when a circle of Theorem 4.1 fails the Michell test, what critical points of F_C does the loss of
stability lead to? Remark 4.2 names the exploration, but the paper's build does not run it. Its record is
``docs/reviews/2026-12-20-buckled-shapes.md``, and its numbers are written by ``explorations/buckled_shapes.py`` into
``explorations/2026-12-20-buckled-shapes/``.

The discretisation. The curve is a closed polygon of N vertices x_0, ..., x_{N-1} in R^3, edges e_j = x_{j+1} - x_j
of length l_j and unit tangent t_j. The normal field lives on the edges: v_j = Re(psi_j) u_j + Im(psi_j) w_j, where
(u_j, w_j, t_j) is a right-handed orthonormal frame carried from edge to edge by discrete parallel transport (the
rotation about t_{j-1} x t_j that takes t_{j-1} to t_j), starting from u_0, the vertical projected onto the normal
plane of edge 0. Going once round the loop the transported frame comes back turned through the holonomy angle Phi,
which is how the writhe of the curve enters. The five terms of equation (4) are

* alpha_T L, with L = sum l_j;
* alpha_K int |K|^2 ds, as sum |kb_i|^2 / lbar_i, with the discrete curvature binormal
  kb_i = 2 t_{i-1} x t_i / (1 + t_{i-1}.t_i) and lbar_i = (l_{i-1} + l_i) / 2;
* alpha_theta int |nabla^perp_s v|^2 ds, as a sum over vertices of the squared change of psi divided by lbar_i
  (below), psi_{N-1} being carried to edge 0 as exp(i Phi) psi_{N-1};
* (lambda / 4) int (|v|^2 - 1)^2 ds, as sum (|psi_j|^2 - 1)^2 l_j;
* alpha_ex E_M, with E_M measured on the curve made of circular arcs through the edge midpoints, each tangent to
  the two edges it joins. It is written as 4 plus the double sum of |m_i - m_j|^-2 - c_ij^-2, c_ij being the chord of
  the arclength between the midpoints on the round circle of the same length; that differs from the paper's
  integrand, with the shorter arclength d_ij, by a constant fixed so that every round circle gives 4, and it has no
  kink at antipodal points. The cells next to the diagonal take the integrand's limit there. Measured on the
  polygon itself the sum would be wrong by an amount of order 1/N, because the polygon's corners spoil the
  difference of the two singular terms; on the arcs a regular polygon gives the inscribed circle exactly.
* The twist term uses, between neighbouring edges, (|psi_i| - |psi_{i-1}|)^2 + |psi_i| |psi_{i-1}| dtheta_i^2,
  dtheta_i being the angle from the transported psi_{i-1} to psi_i, in place of |psi_i - psi_{i-1}|^2; the two agree
  to second order in dtheta, and the first is exact for a field that turns at a steady rate.

A penalty mu sum (l_j - L/N)^2 keeps the vertices evenly spaced. It vanishes on evenly spaced polygons and the
continuum functional does not depend on the parametrisation, so it adds no critical point of its own; it removes
the near-free sliding of vertices along the curve, and since it only adds positive directions it does not change
the number of downhill directions that is counted.

Symmetries. F_C is unchanged by translations, rotations and a constant turn of the field in the normal planes. The
seven vectors that span these at a state are added to the Hessian (H + s Q Q^T) for Newton's method, and the number
of downhill directions is counted for the Hessian restricted to the orthogonal complement of their span.

Continuation. Critical points are followed in one parameter (lambda or alpha_ex) by pseudo-arclength continuation,
Newton's method with the Hessian from automatic differentiation (JAX). A family is started at a parameter value
where a circle's Hessian has a zero eigenvalue outside the symmetries, by stepping along that eigenvector.

Linking number. Tw is the field's turning relative to parallel transport, summed round the loop and divided by
2 pi; Wr is the Gauss double integral of the polygon, done exactly segment by segment. Their sum should stay at the integer Lk while psi is
nowhere zero; the guards check it.

What it reads: nothing; the coefficients come in a ``Settings`` from the caller (``explorations/buckled_shapes.py``
reads them from params/model.json), and the closed form of the circles from ``filament.circle``. What it writes:
nothing.

Guards: every family stops with a ``GuardError`` if Newton's method fails to bring the gradient below its tolerance,
if Wr + Tw leaves its integer by more than 0.05, or if the field's modulus falls below 0.05 (where the linking number
would no longer be defined). ``discrete_circle`` stops if the polygon circle's radius is not within (2 pi / N)^2 / 2, relatively,
of the closed form of equation (16). This module was written by Claude on 20 December 2026; nothing in it is drawn from a cited work.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

try:
    import jax
    import jax.numpy as jnp
except ImportError as _error:  # pragma: no cover - the exploration needs JAX, the paper's build does not
    raise ImportError("filament.buckled needs JAX: pip install -r requirements-explore.txt") from _error

from .circle import Coefficients, equilibrium
from .paths import GuardError

jax.config.update("jax_enable_x64", True)


@dataclass(frozen=True)
class Settings:
    """The coefficients of F_C, the number of vertices, the spacing penalty mu and the symmetry shift s."""

    coeffs: Coefficients
    n: int = 128
    mu: float = 1.0
    shift: float = 10.0


# --------------------------------------------------------------------------------------------------- the energy

def _transport(v, t_from, t_to):
    """Discrete parallel transport of the vector v from the normal plane of t_from to that of t_to."""
    c = jnp.dot(t_from, t_to)
    b = jnp.cross(t_from, t_to)
    return v * c + jnp.cross(b, v) + b * jnp.dot(b, v) / (1.0 + c)


def _frames(t):
    """The parallel-transported frames u_j, w_j on the edges, and the holonomy angle Phi."""
    up = jnp.array([0.0, 0.0, 1.0])
    u0 = up - jnp.dot(up, t[0]) * t[0]
    u0 = u0 / jnp.linalg.norm(u0)

    def step(u_prev, pair):
        """Carry u from one edge to the next."""
        t_prev, t_next = pair
        u = _transport(u_prev, t_prev, t_next)
        u = u - jnp.dot(u, t_next) * t_next
        u = u / jnp.linalg.norm(u)
        return u, u

    _, rest = jax.lax.scan(step, u0, (t[:-1], t[1:]))
    u = jnp.concatenate([u0[None, :], rest], axis=0)
    w = jnp.cross(t, u)
    u_back = _transport(u[-1], t[-1], t[0])
    phi = jnp.arctan2(jnp.dot(u_back, w[0]), jnp.dot(u_back, u[0]))
    return u, w, phi


def _geometry(x):
    """Edges, lengths, unit tangents, vertex lengths, midpoints and the discrete curvature binormals."""
    e = jnp.roll(x, -1, axis=0) - x
    length = jnp.linalg.norm(e, axis=1)
    t = e / length[:, None]
    t_prev = jnp.roll(t, 1, axis=0)
    kb = 2.0 * jnp.cross(t_prev, t) / (1.0 + jnp.sum(t_prev * t, axis=1))[:, None]
    lbar = 0.5 * (jnp.roll(length, 1) + length)
    mid = x + 0.5 * e
    return e, length, t, kb, lbar, mid


def _midpoint_arcs(x):
    """Arcs a_k joining midpoints m_{k-1} and m_k: the circular arc tangent to both edges, and its curvature.

    The arc that leaves m_{k-1} along t_{k-1} and reaches m_k along t_k turns through the angle phi_k at vertex k;
    its length is c_k (phi_k / 2) / sin(phi_k / 2), c_k being the chord |m_k - m_{k-1}|. For a regular polygon these
    arcs make up the inscribed circle exactly, which is why E_M is measured on them.
    """
    _, _, _, kb, _, mid = _geometry(x)
    kb_norm = jnp.sqrt(jnp.sum(kb ** 2, axis=1) + 1e-30)
    phi = 2.0 * jnp.arctan(0.5 * kb_norm)
    chord = jnp.linalg.norm(mid - jnp.roll(mid, 1, axis=0), axis=1)
    arc = chord / jnp.sinc(phi / (2.0 * math.pi))
    return arc, phi / arc, mid


def moebius(x, near: int = 1):
    """E_M measured on the curve of tangent arcs through the edge midpoints (see ``_midpoint_arcs``).

    E_M = 4 + the ordered double sum over midpoints of (|m_i - m_j|^-2 - c_ij^-2) w_i w_j, where
    c_ij = (L / pi) sin(pi s_ij / L) is the chord, on the round circle of the same length L, of the arclength s_ij
    between the midpoints, and w_i is the arclength each midpoint stands for. Replacing d_ij^-2 by c_ij^-2 changes the
    integral by a constant that does not depend on the curve, the one that makes every round circle give 4, and it
    removes the kink of the shorter arclength d_ij at antipodal points. On the cells within ``near`` of the diagonal
    the integrand is replaced by its limit there, kappa^2 / 12 - pi^2 / (3 L^2).
    """
    arc, kappa, mid = _midpoint_arcs(x)
    n = x.shape[0]
    weight = 0.5 * (arc + jnp.roll(arc, -1))
    kappa2 = 0.5 * (kappa ** 2 + jnp.roll(kappa, -1) ** 2)
    s = jnp.cumsum(arc)
    total = s[-1]
    idx = jnp.arange(n)
    sep = jnp.abs(idx[:, None] - idx[None, :])
    sep = jnp.minimum(sep, n - sep)
    far = sep > near
    diff = mid[:, None, :] - mid[None, :, :]
    chord2 = jnp.where(far, jnp.sum(diff ** 2, axis=2), 1.0)
    circ = total / math.pi * jnp.sin(math.pi * (s[:, None] - s[None, :]) / total)
    circ2 = jnp.where(far, circ ** 2, 1.0)
    limit = (kappa2[:, None] + kappa2[None, :]) / 24.0 - math.pi ** 2 / (3.0 * total ** 2)
    cells = jnp.where(far, 1.0 / chord2 - 1.0 / circ2, limit)
    return 4.0 + jnp.sum(cells * weight[:, None] * weight[None, :])


def unpack(z, n):
    """Split the state vector into vertices x (N x 3) and the complex field psi (N)."""
    x = z[: 3 * n].reshape(n, 3)
    psi = z[3 * n: 4 * n] + 1j * z[4 * n:]
    return x, psi


def pack(x, psi):
    """Join vertices and field into one real state vector."""
    return jnp.concatenate([jnp.ravel(x), jnp.real(psi), jnp.imag(psi)])


def energy(z, lam, alpha_ex, st: Settings):
    """The discretised F_C of equation (4) plus the spacing penalty, at the state z."""
    n = st.n
    c = st.coeffs
    x, psi = unpack(z, n)
    _, length, t, kb, lbar, _ = _geometry(x)
    _, _, phi = _frames(t)
    total = jnp.sum(length)
    bend = jnp.sum(jnp.sum(kb ** 2, axis=1) / lbar)
    psi_prev = jnp.roll(psi, 1).at[0].set(jnp.exp(1j * phi) * psi[-1])
    rho = jnp.sqrt(jnp.real(psi) ** 2 + jnp.imag(psi) ** 2)
    rho_prev = jnp.roll(rho, 1)
    dtheta = jnp.angle(psi * jnp.conj(psi_prev))
    phase = jnp.sum(((rho - rho_prev) ** 2 + rho * rho_prev * dtheta ** 2) / lbar)
    pot = jnp.sum((jnp.real(psi) ** 2 + jnp.imag(psi) ** 2 - 1.0) ** 2 * length)
    value = (c.alpha_T * total + c.alpha_K * bend + c.alpha_theta * phase + lam / 4.0 * pot
             + st.mu * jnp.sum((length - total / n) ** 2))
    return value + alpha_ex * moebius(x)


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


def linking(z, n):
    """Wr, Tw and their sum for the state z; Wr by ``polygon_writhe``."""
    x, psi = unpack(z, n)
    _, _, t, _, _, _ = _geometry(x)
    _, _, phi = _frames(t)
    psi_prev = jnp.roll(psi, 1).at[0].set(jnp.exp(1j * phi) * psi[-1])
    tw = float(jnp.sum(jnp.angle(psi * jnp.conj(psi_prev))) / (2 * math.pi))
    wr = polygon_writhe(np.asarray(x))
    return wr, tw, wr + tw


def min_self_distance(z, n, skip_fraction=0.1):
    """The least distance between two edges of the polygon that are more than skip_fraction of the loop apart.

    The distance between segments p + s d1 and q + t d2 (s, t in [0, 1]) is found by the usual clamped solution of
    the two-by-two least-squares problem, for all pairs at once.
    """
    x, _ = unpack(z, n)
    p = np.asarray(x)
    d = np.roll(p, -1, axis=0) - p
    k = max(1, int(round(skip_fraction * n)))
    idx = np.arange(n)
    sep = np.abs(idx[:, None] - idx[None, :])
    sep = np.minimum(sep, n - sep)
    r = p[:, None, :] - p[None, :, :]
    a = np.sum(d * d, axis=1)[:, None] * np.ones((1, n))
    e = np.ones((n, 1)) * np.sum(d * d, axis=1)[None, :]
    b = d @ d.T
    c = np.einsum("ik,ijk->ij", d, r)
    f = np.einsum("jk,ijk->ij", d, r)
    den = a * e - b * b
    s = np.clip(np.where(den > 1e-14, (b * f - c * e) / np.where(den > 1e-14, den, 1.0), 0.0), 0.0, 1.0)
    t = np.clip((b * s + f) / e, 0.0, 1.0)
    s = np.clip((b * t - c) / a, 0.0, 1.0)
    gap = r + s[:, :, None] * d[:, None, :] - t[:, :, None] * d[None, :, :]
    dist = np.linalg.norm(gap, axis=2)
    return float(dist[sep > k].min())


class Model:
    """F_C on N vertices with its gradient and Hessian compiled by JAX."""

    def __init__(self, st: Settings):
        """Compile the energy, its gradient, its Hessian and the parameter derivatives of the gradient."""
        self.st = st
        f = lambda z, lam, aex: energy(z, lam, aex, st)  # noqa: E731
        self.f = jax.jit(f)
        self.grad = jax.jit(jax.grad(f))
        self.hess = jax.jit(jax.hessian(f))
        self.grad_lam = jax.jit(jax.jacfwd(jax.grad(f), argnums=1))
        self.grad_aex = jax.jit(jax.jacfwd(jax.grad(f), argnums=2))

    def symmetries(self, z):
        """An orthonormal basis of the span of translations, rotations and the constant turn of the field."""
        n = self.st.n
        x, psi = unpack(z, n)
        x = np.asarray(x)
        psi = np.asarray(psi)
        vecs = []
        for k in range(3):
            dx = np.zeros((n, 3))
            dx[:, k] = 1.0
            vecs.append(np.concatenate([dx.ravel(), np.zeros(2 * n)]))
        for k in range(3):
            omega = np.zeros(3)
            omega[k] = 1.0
            dx = np.cross(omega, x)
            vecs.append(np.concatenate([dx.ravel(), np.zeros(2 * n)]))
        turn = 1j * psi
        vecs.append(np.concatenate([np.zeros(3 * n), turn.real, turn.imag]))
        q, _ = np.linalg.qr(np.array(vecs).T)
        return q

    def reduced_spectrum(self, z, lam, aex):
        """The eigenvalues and eigenvectors of the Hessian on the complement of the symmetries, ascending."""
        h = np.asarray(self.hess(z, lam, aex))
        q = self.symmetries(z)
        full, _ = np.linalg.qr(np.concatenate([q, np.eye(h.shape[0])], axis=1))
        comp = full[:, q.shape[1]:]
        vals, vecs = np.linalg.eigh(comp.T @ h @ comp)
        return vals, comp @ vecs

    def augmented_hessian(self, z, lam, aex):
        """H + s Q Q^T, invertible where the only zero modes are the symmetries."""
        h = np.asarray(self.hess(z, lam, aex))
        q = self.symmetries(z)
        return h + self.st.shift * q @ q.T


# --------------------------------------------------------------------------------------------------- the circle

def circle_state(st: Settings, lk: int, radius: float, r0: float):
    """The regular N-gon of the given radius in the plane z = 0 with psi winding lk times at modulus r0."""
    n = st.n
    ang = 2 * np.pi * np.arange(n) / n
    x = np.stack([radius * np.cos(ang), radius * np.sin(ang), np.zeros(n)], axis=1)
    mid_ang = ang + np.pi / n
    psi = r0 * np.exp(1j * lk * mid_ang)
    return pack(jnp.asarray(x), jnp.asarray(psi))


def newton(model: Model, z, lam, aex, tol=1e-10, max_iter=40):
    """Newton's method on the gradient with the symmetries shifted out. Stops by a guard if it does not converge."""
    z = np.asarray(z, dtype=float)
    for _ in range(max_iter):
        g = np.asarray(model.grad(z, lam, aex))
        if np.max(np.abs(g)) < tol:
            return z
        z = z - np.linalg.solve(model.augmented_hessian(z, lam, aex), g)
    raise GuardError(f"Newton's method did not converge (|grad| = {np.max(np.abs(g)):.2e})")


def discrete_circle(model: Model, lk: int, lam: float, aex: float = 0.0):
    """The polygon circle with winding lk, found by Newton's method from the closed form of equation (16)."""
    radius, r0 = equilibrium(model.st.coeffs, lk, lam)
    z = newton(model, circle_state(model.st, lk, radius, r0), lam, aex)
    x, psi = unpack(z, model.st.n)
    r_num = float(np.mean(np.linalg.norm(np.asarray(x)[:, :2] - np.asarray(x)[:, :2].mean(axis=0), axis=1)))
    tolerance = 0.5 * (2 * math.pi / model.st.n) ** 2
    if abs(r_num - radius) > tolerance * radius:
        raise GuardError(f"polygon circle radius {r_num} is not within {tolerance:.1e} of the closed form {radius}")
    return z


# --------------------------------------------------------------------------------------------------- continuation

class BranchStopped(GuardError):
    """A guard stopped a family: it carries the points found before it and the point that failed, if any."""

    def __init__(self, points, reason, failed):
        """Keep the points, the reason and the failing point."""
        super().__init__(reason)
        self.points = points
        self.reason = reason
        self.failed = failed


@dataclass
class Point:
    """One critical point on a family: the parameter, the energy and the diagnostics recorded there."""

    param: float
    energy: float
    index: int
    wr: float
    tw: float
    lk: float
    min_psi: float
    min_dist: float
    amplitude: float
    z: np.ndarray = field(repr=False)


def diagnose(model: Model, z, lam, aex, z_circle, param) -> Point:
    """Record energy, number of downhill directions, linking, least |psi|, least self-distance and amplitude."""
    n = model.st.n
    vals, _ = model.reduced_spectrum(z, lam, aex)
    wr, tw, lk = linking(z, n)
    _, psi = unpack(z, n)
    x, _ = unpack(z, n)
    x = np.asarray(x)
    xc, _ = unpack(z_circle, n)
    xc = np.asarray(xc)
    # amplitude: largest distance of the curve from the plane of the circle, after centring
    centred = x - x.mean(axis=0)
    _, _, vt = np.linalg.svd(centred, full_matrices=False)
    out_of_plane = float(np.max(np.abs(centred @ vt[2])))
    return Point(param=float(param), energy=float(model.f(z, lam, aex)), index=int(np.sum(vals < -1e-8)),
                 wr=wr, tw=tw, lk=lk, min_psi=float(np.min(np.abs(np.asarray(psi)))),
                 min_dist=min_self_distance(z, n), amplitude=out_of_plane, z=np.asarray(z))


def follow(model: Model, z0, lam, aex, which: str, direction, ds: float, steps: int, stop,
           lk_target: int, z_circle, tol=1e-9, pin=None, pin_steps: int = 3, max_ds: float = 0.5):
    """Pseudo-arclength continuation in lambda (which='lam') or alpha_ex (which='aex') from z0 along direction.

    stop(point) returning True ends the family. Every point is checked by the guards of the module docstring.
    pin, a unit vector, is added to the Newton matrix for the first pin_steps steps: at a circle where two modes
    become neutral together (a mode and its turned copy), it keeps the matrix invertible while the family leaves
    along the other one. It changes how Newton's method gets there, not the equations it solves.
    """
    p = lam if which == "lam" else aex
    dpar = model.grad_lam if which == "lam" else model.grad_aex

    def args(par):
        """The pair (lambda, alpha_ex) for a value of the continuation parameter."""
        return (par, aex) if which == "lam" else (lam, par)

    y = np.concatenate([np.asarray(z0, dtype=float), [p]])
    tau = np.concatenate([np.asarray(direction, dtype=float), [0.0]])
    tau /= np.linalg.norm(tau)
    points = []
    for _ in range(steps):
        pred = y + ds * tau
        yk = pred.copy()
        ok = False
        for _it in range(25):
            z, par = yk[:-1], yk[-1]
            g = np.asarray(model.grad(z, *args(par)))
            r = np.concatenate([g, [tau @ (yk - y) - ds]])
            if np.max(np.abs(g)) < tol and abs(r[-1]) < 1e-10:
                ok = True
                break
            jac = np.zeros((len(yk), len(yk)))
            jac[:-1, :-1] = model.augmented_hessian(z, *args(par))
            if pin is not None and len(points) < pin_steps:
                jac[:-1, :-1] += model.st.shift * np.outer(pin, pin)
            jac[:-1, -1] = np.asarray(dpar(z, *args(par)))
            jac[-1, :] = tau
            yk = yk - np.linalg.solve(jac, r)
        if not ok:
            if ds > 1e-4:
                ds /= 2
                continue
            raise BranchStopped(points, "continuation: Newton's method did not converge at the smallest step", None)
        # new tangent
        z, par = yk[:-1], yk[-1]
        jac = np.zeros((len(yk), len(yk)))
        jac[:-1, :-1] = model.augmented_hessian(z, *args(par))
        if pin is not None and len(points) < pin_steps:
            jac[:-1, :-1] += model.st.shift * np.outer(pin, pin)
        jac[:-1, -1] = np.asarray(dpar(z, *args(par)))
        jac[-1, :] = tau
        rhs = np.zeros(len(yk))
        rhs[-1] = 1.0
        new_tau = np.linalg.solve(jac, rhs)
        new_tau /= np.linalg.norm(new_tau)
        if new_tau @ tau < 0:
            new_tau = -new_tau
        pt = diagnose(model, z, *args(par), z_circle, par)
        if points and points[-1].amplitude > 0.02 and pt.amplitude < 0.5 * points[-1].amplitude and ds > 1e-4:
            # the corrector has slid onto the circle, a different family: retry with a shorter step
            ds /= 2
            continue
        y, tau = yk, new_tau
        if abs(pt.lk - lk_target) > 0.05:
            raise BranchStopped(points, f"Wr + Tw = {pt.lk:.4f} has left Lk = {lk_target}", pt)
        if pt.min_psi < 0.05:
            raise BranchStopped(points, f"|psi| fell to {pt.min_psi:.3f}: the linking number is no longer defined", pt)
        points.append(pt)
        if stop(pt):
            break
        if _it < 4 and ds < max_ds:
            ds *= 1.3
    return points


# --------------------------------------------------------------------------------------------------- descent

def descend(model: Model, z, lam, aex, lk_target: int, max_iter: int = 600, tol: float = 1e-9,
            contact: float = 0.02):
    """Lower the energy from z by a modified Newton method until a critical point, self-contact or max_iter.

    Each step solves with the Hessian (symmetries shifted out) after turning its negative eigenvalues positive, so it
    always goes downhill; a backtracking search keeps the energy falling; and no vertex may move by more than a
    quarter of the loop's least distance from itself, so that a step cannot carry one strand through another. This is
    a way of lowering the energy, not a law of motion of the filament: where it ends depends on where it starts
    and on the steps it takes. It returns the final state and how it ended: 'critical point' (gradient below tol),
    'self-contact' (least self-distance below ``contact``, the edge of the domain of F_C, which forbids crossings)
    or 'not converged'. It stops by a ``BranchStopped`` guard if Wr + Tw leaves lk_target by more than 0.05 or
    |psi| falls below 0.05.
    """
    n = model.st.n
    z = np.asarray(z, dtype=float)
    f = lambda y: float(model.f(y, lam, aex))  # noqa: E731
    cap = 0.3 * math.sqrt(n) / 8
    for _ in range(max_iter):
        g = np.asarray(model.grad(z, lam, aex))
        if np.max(np.abs(g)) < tol:
            return z, "critical point"
        dist = min_self_distance(z, n)
        if dist < contact:
            return z, "self-contact"
        w, u = np.linalg.eigh(model.augmented_hessian(z, lam, aex))
        step = -(u @ ((u.T @ g) / np.maximum(np.abs(w), 1e-3)))
        size = np.linalg.norm(step)
        if size > cap:
            step *= cap / size
        vmax = np.max(np.linalg.norm(step[: 3 * n].reshape(n, 3), axis=1))
        if vmax > 0.25 * dist:
            step *= 0.25 * dist / vmax
        e0, a = f(z), 1.0
        while f(z + a * step) > e0 and a > 1e-6:
            a /= 2
        z = z + a * step
        wr, tw, lk = linking(z, n)
        if abs(lk - lk_target) > 0.05:
            raise BranchStopped([], f"descent: Wr + Tw = {lk:.4f} has left Lk = {lk_target}", None)
        _, psi = unpack(z, n)
        if float(np.min(np.abs(np.asarray(psi)))) < 0.05:
            raise BranchStopped([], "descent: |psi| fell below 0.05", None)
    return z, "not converged"
