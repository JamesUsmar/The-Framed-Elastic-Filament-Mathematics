"""The energy-momentum of a boosted circle under the covariant action of note.md, Section A (floating point).

What it is for: note.md, Proposition A4, proves that under the covariant action (a MODELLING CHOICE, not a consequence
of F_C) a static critical point of G = F_C at alpha_ex = 0, boosted to velocity beta, has Noether energy-momentum
P^mu = M (gamma_L, gamma_L beta) with M = G[static], so that E^2 = |p|^2 + M^2. This script checks that statement
numerically for the three circles X_*^(0), X_*^(+1), X_*^(-1) at the paper's parameters:

  B1  the Noether charge of target-space translations, P_mu = closed integral of dL/d(X^mu_tau) d sigma, computed
      from the symbolic derivative of the Lagrangian of covariant.py, for boosts in several directions and speeds,
      in two parametrisations of the same worldsheet (the co-moving time tau and the laboratory time t);
  B2  the Lagrangian per unit laboratory time on the boosted circle, which must be -M sqrt(1 - beta^2);
  B3  M against the closed-form energy E_Lk of Theorem 4.1 of the paper (filament/circle.py, read only).

The term d_tau (dL/dX_tautau) of the Noether current vanishes here because the jets of these configurations do not
depend on tau, and the term d_sigma (dL/dX_tausigma) integrates to zero round the loop; note.md says why.

What it reads: covariant.py beside it; params/model.json; filament/circle.py (read only, for B3).
What it writes: nothing; it prints its report (kept in run.txt).
How it is run: python proofs/obstructions/3-lorentz/b_boosted_circle.py      (under a minute)
It stops with an error when any component differs from the stated value by more than 1e-9 (relative to M).
Nothing is drawn from a cited work.
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)
import covariant as cv  # noqa: E402
from filament import circle  # noqa: E402

TOL = 1e-9
N_SIGMA = 256


class CheckFailed(RuntimeError):
    """Raised when a computed number does not agree with the statement of note.md."""


def parameters():
    """alpha_T, alpha_K, alpha_theta and lambda as the paper declares them, from params/model.json."""
    with open(os.path.join(ROOT, 'params', 'model.json')) as fh:
        model = json.load(fh)

    def find(obj, key):
        """The first value stored under ``key`` anywhere in the nested parameter file."""
        if isinstance(obj, dict):
            if key in obj:
                val = obj[key]
                return val['value'] if isinstance(val, dict) and 'value' in val else val
            for sub in obj.values():
                got = find(sub, key)
                if got is not None:
                    return got
        return None

    vals = {k: find(model, k) for k in ('alpha_T', 'alpha_K', 'alpha_theta', 'lambda')}
    if any(v is None for v in vals.values()):
        raise CheckFailed(f"params/model.json does not declare all of alpha_T, alpha_K, alpha_theta, lambda: {vals}")
    return {k: float(v) for k, v in vals.items()}


def build_functions(par):
    """Numerical functions L(jets) and dL/dX^mu_tau(jets) from the symbolic Lagrangian of covariant.py."""
    names = ['xt', 'xs', 'xtt', 'xts', 'xss', 'w', 'wt', 'ws']
    syms = {n: list(sp.symbols(f'{n}0:4', real=True)) for n in names}
    lag = cv.lagrangian(*[syms[n] for n in names], par['alpha_T'], par['alpha_K'], par['alpha_theta'], par['lambda'],
                        sp.sqrt)
    flat = [s for n in names for s in syms[n]]
    grad = [sp.diff(lag, s) for s in syms['xt']]
    f_l = sp.lambdify(flat, lag, 'numpy', cse=True)
    f_g = sp.lambdify(flat, grad, 'numpy', cse=True)
    return f_l, f_g


def boost_matrix(beta_vec):
    """The Lorentz boost that gives a body at rest the velocity beta_vec (c = 1)."""
    b = np.asarray(beta_vec, dtype=float)
    b2 = float(b @ b)
    lam = np.eye(4)
    if b2 == 0:
        return lam
    g = 1 / math.sqrt(1 - b2)
    lam[0, 0] = g
    lam[0, 1:] = g * b
    lam[1:, 0] = g * b
    lam[1:, 1:] += (g - 1) * np.outer(b, b) / b2
    return lam


def static_jets(radius, r0, lk, sig):
    """gamma, gamma', gamma'', v, v' of the circle X_*^(Lk) at the angles sig, as arrays of shape (n, 3)."""
    c, s = np.cos(sig), np.sin(sig)
    z = np.zeros_like(sig)
    o = np.ones_like(sig)
    gam = radius * np.stack([c, s, z], 1)
    gp = radius * np.stack([-s, c, z], 1)
    gpp = -gam
    e_r, e_z = np.stack([c, s, z], 1), np.stack([z, z, o], 1)
    e_rp = np.stack([-s, c, z], 1)
    cl, sl = np.cos(lk * sig)[:, None], np.sin(lk * sig)[:, None]
    v = r0 * (cl * e_r + sl * e_z)                       # e_1 = T x e_2 = e_r, e_2 = e_z
    vp = r0 * (-lk * sl * e_r + cl * e_rp + lk * cl * e_z)
    return gam, gp, gpp, v, vp


def four(time_part, space_part):
    """Stack a time component and a spatial 3-vector field into four-vectors of shape (n, 4)."""
    return np.concatenate([np.asarray(time_part)[:, None], space_part], 1)


def momentum(f_l, f_g, lam, beta_vec, radius, r0, lk, gauge):
    """P_mu and the Lagrangian per unit parameter time, for the boosted circle in the named parametrisation."""
    sig = 2 * np.pi * np.arange(N_SIGMA) / N_SIGMA
    gam, gp, gpp, v, vp = static_jets(radius, r0, lk, sig)
    zero, one = np.zeros(N_SIGMA), np.ones(N_SIGMA)
    z4 = np.zeros((N_SIGMA, 4))
    xt = four(one, 0 * gam) @ lam.T
    xs = four(zero, gp) @ lam.T
    xss = four(zero, gpp) @ lam.T
    w = four(zero, v) @ lam.T
    ws = four(zero, vp) @ lam.T
    if gauge == 'laboratory':
        # t = gamma_L (tau + beta . gamma(sigma)), so tau = t / gamma_L - beta . gamma(sigma) at fixed sigma
        b = np.asarray(beta_vec, dtype=float)
        g = 1 / math.sqrt(1 - float(b @ b))
        xs = xs - (gp @ b)[:, None] * xt
        xss = xss - (gpp @ b)[:, None] * xt
        xt = xt / g
        if np.abs(xt[:, 0] - 1).max() > 1e-12 or np.abs(xs[:, 0]).max() > 1e-12:
            raise CheckFailed("the laboratory parametrisation does not have X^0 = t")
    args = [arr[:, i] for arr in (xt, xs, z4, z4, xss, w, z4, ws) for i in range(4)]
    lag = np.broadcast_to(f_l(*args), (N_SIGMA,))
    grad = np.stack([np.broadcast_to(g_i, (N_SIGMA,)) for g_i in f_g(*args)], 1)
    dsig = 2 * np.pi / N_SIGMA
    return grad.sum(0) * dsig, float(lag.sum() * dsig)


def main() -> None:
    """Run B1 to B3 for the three circles and stop at the first disagreement."""
    print("b_boosted_circle.py: energy-momentum of boosted circles under the covariant action (a modelling choice)")
    par = parameters()
    print(f"parameters read from params/model.json: {par}")
    coeff = circle.Coefficients(par['alpha_T'], par['alpha_K'], par['alpha_theta'])
    f_l, f_g = build_functions(par)
    boosts = [(0.0, 0.0, 0.0), (0.6, 0.0, 0.0), (0.0, 0.0, 0.8), (0.3, -0.4, 0.5), (0.0, 0.95, 0.0)]
    worst = 0.0
    for lk in (0, 1, -1):
        radius, r0 = circle.equilibrium(coeff, lk, par['lambda'])
        mass = circle.energy(coeff, lk, par['lambda'], 0.0)
        print(f"\nLk = {lk:+d}: R_* = {radius:.12f}, r_0 = {r0:.12f}, M := G[X_*] = E_Lk at alpha_ex = 0 = {mass:.12f}")
        print("  beta                     gauge        E = P^0         p_x           p_y           p_z        "
              "  sqrt(E^2-p^2)   closed integral of L / expected (-M per unit tau; -M sqrt(1-beta^2) per unit t)")
        for beta in boosts:
            lam = boost_matrix(beta)
            b = np.array(beta)
            g = 1 / math.sqrt(1 - float(b @ b))
            expect = mass * g * np.concatenate([[1.0], b])
            for gauge in ('co-moving', 'laboratory'):
                p_low, lag = momentum(f_l, f_g, lam, beta, radius, r0, lk, gauge)
                p_up = np.array([-p_low[0], p_low[1], p_low[2], p_low[3]])       # raise the index with eta
                inv_mass = math.sqrt(max(p_up[0] ** 2 - float(p_up[1:] @ p_up[1:]), 0.0))
                lag_expect = -mass if gauge == 'co-moving' else -mass / g
                err = max(float(np.abs(p_up - expect).max()), abs(inv_mass - mass), abs(lag - lag_expect)) / mass
                worst = max(worst, err)
                print(f"  {str(beta):24s} {gauge:11s} {p_up[0]:13.9f} {p_up[1]:13.9f} {p_up[2]:13.9f} {p_up[3]:13.9f}"
                      f"   {inv_mass:13.9f}   {lag / lag_expect:.12f}")
                if err > TOL:
                    raise CheckFailed(f"Lk = {lk}, beta = {beta}, {gauge}: relative error {err:.2e} exceeds {TOL}")
    print(f"\nlargest relative difference from P^mu = M (gamma_L, gamma_L beta), sqrt(E^2 - p^2) = M and "
          f"L = -M sqrt(1 - beta^2): {worst:.2e}")
    print("all checks of b_boosted_circle.py passed")


if __name__ == '__main__':
    main()
