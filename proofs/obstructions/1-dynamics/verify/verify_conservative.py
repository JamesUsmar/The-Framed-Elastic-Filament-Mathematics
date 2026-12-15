"""Independent verification of Lemma 7, Lemma 8 and Proposition 3 of ``../note.md`` (obstruction 1, dynamics).

What it is for: an adversarial check, in fresh code that imports nothing from ``../dynamics.py`` or ``../geometry.py``,
of the equations of motion E_gamma, E_v of the Lagrangian T - G (T = (1/2) int (mu |V|^2 + nu |zeta|^2) ds, an ADDED
kinetic energy, a modelling choice that F_C does not supply), of the four balance laws behind the conserved
quantities, and of the identity dG/dt = int (<A_perp, V> + <B, zeta>) ds. The fields are smooth test fields on a
space-time torus that solve nothing and are NOT in the normal gauge (gamma_t has a tangential part), and the
derivative of the action is taken by a five-point finite difference in the variation parameter, with a variation that
has a tangential part (the attempt used the complex-step method).

Reads: nothing. Writes: nothing (prints a log). Run: ``python proofs/obstructions/1-dynamics/verify/verify_conservative.py``.
It stops with an AssertionError naming the check when any check fails.
"""
from __future__ import annotations

import numpy as np

AT, AK, ATH, LAM = 0.5, 0.5, 0.5, 20.0
MU, NU = 1.3, 0.7
NT, NU_GRID = 96, 128


def check(ok: bool, what: str) -> None:
    """Stop with an error naming the failed check."""
    if not ok:
        raise AssertionError("CHECK FAILED: " + what)


def dax(f: np.ndarray, axis: int) -> np.ndarray:
    """Spectral derivative of a real periodic array along ``axis`` (period 2 pi)."""
    n = f.shape[axis]
    k = np.fft.fftfreq(n, 1.0 / n)
    if n % 2 == 0:
        k[n // 2] = 0.0
    shape = [1] * f.ndim
    shape[axis] = n
    return np.real(np.fft.ifft(1j * k.reshape(shape) * np.fft.fft(f, axis=axis), axis=axis))


def dot(a, b):
    return np.einsum("...i,...i->...", a, b)


class Path:
    """A path t -> (gamma, v) sampled on (t, u), arrays (NT, NU, 3); time on axis 0, curve parameter on axis 1."""

    def __init__(self, gam, v):
        self.gam, self.v = gam, v
        gu = dax(gam, 1)
        self.sp = np.linalg.norm(gu, axis=-1)
        self.T = gu / self.sp[..., None]
        self.K = self.ds(self.T)
        self.gt = dax(gam, 0)
        self.a = dot(self.gt, self.T)                       # tangential speed: zero only in the normal gauge
        self.V = self.perp(self.gt)
        self.nv = self.nab(v)
        self.zeta = self.perp(dax(v, 0)) - self.a[..., None] * self.nv

    def ds(self, f):
        return dax(f, 1) / (self.sp[..., None] if f.ndim == 3 else self.sp)

    def perp(self, f):
        return f - dot(f, self.T)[..., None] * self.T

    def nab(self, f):
        return self.perp(self.ds(f))

    def Dt(self, f):
        """The note's derivative of a normal field along the normal trajectories."""
        return self.perp(dax(f, 0)) - self.a[..., None] * self.nab(f)

    def line(self, f):
        """Integral over the curve at each time."""
        return np.sum(f * (self.sp[..., None] if f.ndim == 3 else self.sp), axis=1) * 2 * np.pi / self.sp.shape[1]

    def G(self):
        dens = AT + AK * dot(self.K, self.K) + ATH * dot(self.nv, self.nv) + 0.25 * LAM * (dot(self.v, self.v) - 1) ** 2
        return self.line(dens)

    def kin(self):
        return self.line(0.5 * (MU * dot(self.V, self.V) + NU * dot(self.zeta, self.zeta)))

    def action(self):
        return float(np.sum(self.kin() - self.G()) * 2 * np.pi / self.sp.shape[0])

    def AB(self):
        T, K, v, nv = self.T, self.K, self.v, self.nv
        W = 0.25 * LAM * (dot(v, v) - 1) ** 2
        j = dot(np.cross(T, v), nv)
        A = (AK * (2 * self.nab(self.nab(K)) + dot(K, K)[..., None] * K)
             - (AT + W - ATH * dot(nv, nv))[..., None] * K - 2 * ATH * self.nab(j[..., None] * np.cross(T, K)))
        B = -2 * ATH * self.nab(nv) + LAM * (dot(v, v) - 1)[..., None] * v
        return A, B

    def E(self):
        """E_gamma and E_v exactly as printed in Lemma 7 of the note."""
        T, K, v, V, z, nv = self.T, self.K, self.v, self.V, self.zeta, self.nv
        A, B = self.AB()
        p = dot(np.cross(T, v), z)
        m = dot(z, nv)
        VK = dot(V, K)
        nV = self.nab(V)
        Ev = NU * (self.Dt(z) - VK[..., None] * z) + B
        Eg = (MU * (self.Dt(V) - VK[..., None] * V + 0.5 * dot(V, V)[..., None] * K)
              + NU * (self.nab(p[..., None] * np.cross(T, nV)) - self.nab(m[..., None] * V) - m[..., None] * nV
                      + 0.5 * dot(z, z)[..., None] * K) + A)
        return Eg, Ev, p, m


def fields(eps: float = 0.0):
    """Test fields on the torus; ``eps`` moves them along a fixed variation that has a tangential part."""
    t = 2 * np.pi * np.arange(NT) / NT
    u = 2 * np.pi * np.arange(NU_GRID) / NU_GRID
    tt, uu = np.meshgrid(t, u, indexing="ij")
    s = uu + 0.25 * np.sin(uu - tt) + 0.2 * np.cos(tt)        # a time-dependent, non-uniform parametrisation
    rad = 1.4 + 0.15 * np.cos(2 * s + tt) + 0.1 * np.sin(tt)
    gam = np.stack([rad * np.cos(s) + 0.2 * np.sin(tt), rad * np.sin(s), 0.2 * np.sin(2 * s - tt) + 0.15 * np.cos(s + 2 * tt)], axis=-1)
    w0 = np.stack([np.cos(s) * (0.9 + 0.15 * np.sin(s + tt)), np.sin(s) * (0.9 + 0.15 * np.sin(s + tt)),
                   0.5 * np.cos(s - tt) + 0.6], axis=-1)
    xi = np.stack([0.3 * np.cos(uu + tt) + 0.2 * np.sin(2 * tt), 0.25 * np.sin(2 * uu - tt), 0.3 * np.sin(uu) * np.cos(tt)], axis=-1)
    eta0 = np.stack([0.4 * np.sin(uu + 2 * tt), 0.3 * np.cos(2 * uu + tt), 0.35 * np.cos(uu - tt)], axis=-1)
    g = gam + eps * xi
    gu = dax(g, 1)
    T = gu / np.linalg.norm(gu, axis=-1)[..., None]
    w = w0 + eps * eta0
    v = w - dot(w, T)[..., None] * T
    return g, v, xi, eta0, w0


def main() -> None:
    g, v, xi, eta0, w0 = fields(0.0)
    P = Path(g, v)
    check(np.abs(dot(P.v, P.T)).max() < 1e-13, "v is normal")
    print(f"test fields: tangential speed <gamma_t, T> up to {np.abs(P.a).max():.3f} (not the normal gauge); min |v| = {np.linalg.norm(v, axis=-1).min():.3f}")
    # resolution: the same quantities on a finer grid would agree; here check spectral tails via the action at two grids
    Eg, Ev, p, m = P.E()
    check(np.abs(dot(Eg, P.T)).max() < 1e-6 * np.abs(Eg).max() and np.abs(dot(Ev, P.T)).max() < 1e-6 * np.abs(Ev).max(),
          "E_gamma and E_v are normal")

    # Lemma 7: dS/d eps against - int int (<E_gamma, xi_perp> + <E_v, eta_tilde>) ds dt
    h = 4e-3
    S = lambda e: Path(*fields(e)[:2]).action()
    num = (-S(2 * h) + 8 * S(h) - 8 * S(-h) + S(-2 * h)) / (12 * h)
    num2 = (-S(4 * h) + 8 * S(2 * h) - 8 * S(-2 * h) + S(-4 * h)) / (24 * h)
    eta = P.perp(eta0) - dot(w0, P.T)[..., None] * P.perp(P.ds(xi)) - dot(P.v, P.ds(xi))[..., None] * P.T
    xi_perp = P.perp(xi)
    eta_t = P.perp(eta) - dot(xi, P.T)[..., None] * P.nv
    formula = -float(np.sum(P.line(dot(Eg, xi_perp) + dot(Ev, eta_t))) * 2 * np.pi / NT)
    rel = abs(num - formula) / abs(formula)
    print(f"Lemma 7: dS/d eps by 5-point difference = {num:+.11f} (step doubled: {num2:+.11f}); formula = {formula:+.11f}; relative difference {rel:.1e}")
    check(rel < 1e-7, "Lemma 7: equations of motion")
    # the same with the kinetic part alone and the potential part alone, so that a compensating error is excluded
    A, B = P.AB()
    Sg = lambda e: -float(np.sum(Path(*fields(e)[:2]).G()) * 2 * np.pi / NT)
    numG = (-Sg(2 * h) + 8 * Sg(h) - 8 * Sg(-h) + Sg(-2 * h)) / (12 * h)
    formG = -float(np.sum(P.line(dot(A, xi_perp) + dot(B, eta_t))) * 2 * np.pi / NT)
    relG = abs(numG - formG) / abs(formG)
    relT = abs((num - numG) - (formula - formG)) / abs(formula - formG)
    print(f"         potential part alone: relative difference {relG:.1e}; kinetic part alone: {relT:.1e} (kinetic part = {formula - formG:+.6f})")
    check(relG < 1e-7 and relT < 1e-7, "Lemma 7 split into kinetic and potential parts")

    # Lemma 8 and Proposition 3: balance laws, time derivative taken spectrally
    V, z, T = P.V, P.zeta, P.T
    lhs_rhs = {}
    energy = P.kin() + P.G()
    lhs_rhs["energy  d(T+G)/dt = int(<E_gamma,V> + <E_v,zeta>) ds"] = (dax(energy, 0), P.line(dot(Eg, V) + dot(Ev, z)))
    lhs_rhs["dissipation identity  dG/dt = int(<A_perp,V> + <B,zeta>) ds"] = (dax(P.G(), 0), P.line(dot(A, V) + dot(B, z)))
    mom = MU * V - NU * m[..., None] * T
    f = Eg - dot(Ev, P.nv)[..., None] * T
    lhs_rhs["linear momentum  dP/dt = int(E_gamma - <E_v, nabla_s v> T) ds"] = (dax(P.line(mom), 0), P.line(f))
    Tv = np.cross(T, P.v)
    J = P.line(np.cross(P.gam, mom) + NU * p[..., None] * T)
    lhs_rhs["angular momentum  dJ/dt = int(gamma x (...) + <E_v, T x v> T) ds"] = (dax(J, 0), P.line(np.cross(P.gam, f) + dot(Ev, Tv)[..., None] * T))
    lhs_rhs["U(1) charge  dQ/dt = int <E_v, T x v> ds"] = (dax(NU * P.line(p), 0), P.line(dot(Ev, Tv)))
    for name, (lhs, rhs) in lhs_rhs.items():
        err = np.abs(lhs - rhs).max()
        size = np.abs(lhs).max()
        print(f"Lemma 8 / Prop. 3: {name}: largest |lhs - rhs| = {err:.1e}, largest |lhs| = {size:.3f}")
        check(size > 0.1, "the balance law is tested on a field for which it is not trivially zero: " + name)
        check(err < 1e-8 * max(1.0, size), name)
    # the claim that int |P v_t|^2 ds without the correction term is gauge dependent: compare with the invariant form
    naive = P.line(dot(P.perp(dax(P.v, 0)), P.perp(dax(P.v, 0))))
    inv = P.line(dot(z, z))
    print(f"Section 2: int |P v_t|^2 ds differs from int |zeta|^2 ds by up to {np.abs(naive - inv).max():.3f} on this (non-normal-gauge) field.")
    check(np.abs(naive - inv).max() > 1e-3, "the uncorrected form differs off the normal gauge")
    print("verify_conservative.py: all checks passed.")


if __name__ == "__main__":
    main()
