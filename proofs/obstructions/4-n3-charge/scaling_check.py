"""Numerical checks of the scaling laws and of the symmetry statements of part (a) of ``note.md`` (charge normalisation).

What it is for: obstruction 4 of Section 6 of the paper. The note PROVES (Lemma A1, Propositions A2 to A5) how each
term of F_C behaves under a change of length scale, that the U(1) symmetry of F_C is global and not local, and that
the phase equation is the constancy of j = r^2 D_s theta. This script checks those formulas in floating point on a
generic knotted curve with a generic normal field, so that a slip of algebra in the note would be seen. Its results
are "computed"; the proofs are in the note.

Steps: 1. the discretisation: E_M of a round circle is 4, and the values on the test curve converge in n.
2. Under gamma -> mu gamma the five terms scale by mu, 1/mu, 1/mu, mu, 1; under v -> nu v the phase-modulus term
scales by nu^2 and the potential does not scale by any power (so the normalisation |v| = 1 of the vacuum fixes nu).
3. F_C[mu gamma, v; alpha] = F_C[gamma, v; alpha'] with alpha' = (mu alpha_T, alpha_K/mu, alpha_theta/mu, mu lambda,
alpha_ex), and c F_C[.; alpha] = F_C[.; c alpha]; the three combinations alpha_theta/alpha_K, lambda/alpha_T,
alpha_ex/sqrt(alpha_T alpha_K) are unchanged by both.
4. On the circles of Theorem 4.1 (closed form, re-implemented here and compared with ``results/circle.json`` if it is
there): along the two-parameter orbit of the coefficients, R_* sqrt(alpha_T/alpha_K), r_0 and E/sqrt(alpha_T alpha_K)
are unchanged, so every pure number read from the circles is a function of the three invariant combinations.
5. A rotation of v about T by a constant angle leaves every term unchanged; by a varying angle beta(s) it changes the
phase-modulus term by int (2 beta' j + beta'^2 r^2) ds, which is not zero: the symmetry is global only.
6. With a compensating field a(s) (ADDED STRUCTURE, not in F_C), |nabla v - a T x v|^2 is unchanged under
(beta, a -> a + beta').

What it reads: ``results/circle.json`` (optional, for one comparison). What it writes: its log to standard output
(kept in ``run.txt``). How it is run: ``python proofs/obstructions/4-n3-charge/scaling_check.py`` (numpy; seconds).
Guards: it stops with ``GuardError`` when any comparison exceeds its tolerance.
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import GuardError, ddu, frame, local_terms, mobius_self, need  # noqa: E402

ALPHA = dict(alpha_T=0.5, alpha_K=0.5, alpha_theta=0.5, lam=20.0, alpha_ex=0.7)  # alpha_ex is this script's choice


def test_curve(n):
    """A (2,3) torus knot with a generic normal field (a fixed smooth vector field projected off the tangent)."""
    u = 2 * np.pi * np.arange(n) / n
    gamma = np.stack([(2 + 0.7 * np.cos(3 * u)) * np.cos(2 * u), (2 + 0.7 * np.cos(3 * u)) * np.sin(2 * u),
                      0.7 * np.sin(3 * u)], axis=1)
    w = np.stack([1.1 + 0.3 * np.cos(u), 0.4 * np.sin(2 * u) + 0.2, 0.9 * np.cos(u) - 0.3 * np.sin(3 * u)], axis=1)
    tangent = frame(gamma)[1]
    return gamma, w - np.sum(w * tangent, axis=1)[:, None] * tangent


def terms(gamma, v):
    """The five integrals of F_C without their coefficients: L, bending, phase-modulus, potential (without 1/4), E_M."""
    length, bend, twist, pot, _ = local_terms(gamma, v)
    return np.array([length, bend, twist, pot, mobius_self(gamma)])


def total(gamma, v, a):
    """F_C with coefficients a."""
    t = terms(gamma, v)
    return a["alpha_T"] * t[0] + a["alpha_K"] * t[1] + a["alpha_theta"] * t[2] + a["lam"] / 4 * t[3] + a["alpha_ex"] * t[4]


def circle(a, lk):
    """R_*, r_0 and E of the upper-branch circle of Theorem 4.1 (equation (16) of the paper), at alpha_ex = 0."""
    b = a["alpha_K"] + a["alpha_theta"] * lk ** 2
    disc = b * b - 12 * a["alpha_T"] * a["alpha_theta"] ** 2 * lk ** 4 / a["lam"]
    if disc <= 0:
        raise GuardError("no circle")
    r2 = (b + math.sqrt(disc)) / (2 * a["alpha_T"])
    radius = math.sqrt(r2)
    r0 = math.sqrt(1 - 2 * a["alpha_theta"] * lk ** 2 / (a["lam"] * r2))
    e = 2 * math.pi * (a["alpha_T"] * radius + (a["alpha_K"] + a["alpha_theta"] * lk ** 2 * r0 ** 2) / radius
                       + a["lam"] * radius / 4 * (r0 ** 2 - 1) ** 2)
    return radius, r0, e


def main():
    print("scaling_check.py: scaling laws and symmetry statements of part (a)")
    print("1. discretisation")
    u = 2 * np.pi * np.arange(256) / 256
    circ = np.stack([1.7 * np.cos(u), 1.7 * np.sin(u), 0 * u], axis=1)
    em = mobius_self(circ)
    print(f"       E_M(circle of radius 1.7), n = 256: {em:.12f}")
    need(abs(em - 4) < 1e-9, "E_M of a round circle is 4")
    prev = None
    for n in (200, 400, 800):
        t = terms(*test_curve(n))
        print(f"       n = {n}: L, bend, phase-modulus, potential, E_M = " + ", ".join(f"{x:.9f}" for x in t))
        if prev is not None:
            last = np.max(np.abs(t - prev) / np.abs(t))
        prev = t
    need(last < 1e-6, f"terms on the test knot converged between n = 400 and 800 (relative change {last:.1e})")
    n = 400
    gamma, v = test_curve(n)
    t0 = terms(gamma, v)
    print("2. scaling of each term")
    for mu in (0.37, 2.9):
        ratio = terms(mu * gamma, v) / t0
        expect = np.array([mu, 1 / mu, 1 / mu, mu, 1.0])
        print(f"       mu = {mu}: ratios " + ", ".join(f"{x:.10f}" for x in ratio))
        need(np.max(np.abs(ratio / expect - 1)) < 1e-9, f"gamma -> {mu} gamma scales the terms by mu, 1/mu, 1/mu, mu, 1")
    for nu in (0.6, 1.8):
        ratio = terms(gamma, nu * v) / t0
        need(abs(ratio[2] / nu ** 2 - 1) < 1e-10 and abs(ratio[0] - 1) < 1e-12 and abs(ratio[1] - 1) < 1e-12
             and abs(ratio[4] - 1) < 1e-12, f"v -> {nu} v scales the phase-modulus term by nu^2 and leaves L, bending, E_M")
        powers = [p for p in (0, 1, 2, 3, 4) if abs(ratio[3] / nu ** p - 1) < 1e-6]
        need(not powers, f"v -> {nu} v does not scale the potential by a power nu^p, p = 0..4 (ratio {ratio[3]:.6f})")
    print("3. a change of length scale or of energy scale is a change of coefficients")
    for mu, c in ((0.37, 1.0), (2.9, 1.0), (1.0, 3.3), (1.6, 0.45)):
        a2 = dict(alpha_T=c * mu * ALPHA["alpha_T"], alpha_K=c * ALPHA["alpha_K"] / mu,
                  alpha_theta=c * ALPHA["alpha_theta"] / mu, lam=c * mu * ALPHA["lam"], alpha_ex=c * ALPHA["alpha_ex"])
        lhs, rhs = c * total(mu * gamma, v, ALPHA), total(gamma, v, a2)
        need(abs(lhs / rhs - 1) < 1e-10, f"mu = {mu}, c = {c}: c F_C[mu gamma, v; alpha] = F_C[gamma, v; alpha'] ({lhs:.8f})")
        inv = lambda a: (a["alpha_theta"] / a["alpha_K"], a["lam"] / a["alpha_T"],
                         a["alpha_ex"] / math.sqrt(a["alpha_T"] * a["alpha_K"]))
        need(np.allclose(inv(a2), inv(ALPHA), rtol=1e-13), "   the three invariant combinations are unchanged")
    print("4. pure numbers read from the circles are functions of the three invariants")
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "results", "circle.json")
    if os.path.exists(path):
        with open(path) as f:
            ref = json.load(f)["table1"]["0"]
        need(abs(circle(ALPHA, 0)[2] - ref["E"]) < 1e-12 and abs(circle(ALPHA, 0)[0] - ref["R"]) < 1e-12,
             "the circle formula here agrees with results/circle.json for Lk = 0")
    for lk in (0, 1):
        base = circle(ALPHA, lk)
        for mu, c in ((0.37, 1.0), (2.9, 1.0), (1.0, 3.3), (1.6, 0.45)):
            a2 = dict(alpha_T=c * mu * ALPHA["alpha_T"], alpha_K=c * ALPHA["alpha_K"] / mu,
                      alpha_theta=c * ALPHA["alpha_theta"] / mu, lam=c * mu * ALPHA["lam"], alpha_ex=0.0)
            r, r0, e = circle(a2, lk)
            ok = (abs(r * mu / base[0] - 1) < 1e-12 and abs(r0 / base[1] - 1) < 1e-12 and abs(e / (c * base[2]) - 1) < 1e-12)
            need(ok, f"Lk = {lk}, mu = {mu}, c = {c}: R_* -> R_*/mu, r_0 unchanged, E -> c E")
        print(f"       Lk = {lk}: R_* = {base[0]:.9f}, r_0 = {base[1]:.9f}, E = {base[2]:.9f}")
    print(f"       E_1 / E_0 = {circle(ALPHA, 1)[2] / circle(ALPHA, 0)[2]:.9f} (a pure number, unchanged along the orbit)")
    print("5. the U(1) symmetry is global, not local")
    speed, tangent, _, ds = frame(gamma)
    t0loc = local_terms(gamma, v)
    j, r2 = t0loc[4], np.sum(v * v, axis=1)
    uu = 2 * np.pi * np.arange(n) / n
    rot = lambda beta: np.cos(beta)[:, None] * v + np.sin(beta)[:, None] * np.cross(tangent, v)
    tc = local_terms(gamma, rot(np.full(n, 0.83)))
    need(abs(tc[2] / t0loc[2] - 1) < 1e-11 and abs(tc[3] / t0loc[3] - 1) < 1e-12, "a constant rotation of v changes nothing")
    for beta in (0.4 * np.sin(uu), 0.9 * np.cos(2 * uu) + 0.2 * np.sin(5 * uu)):
        db = ddu(beta) / speed
        change = local_terms(gamma, rot(beta))[2] - t0loc[2]
        formula = np.sum((2 * db * j + db ** 2 * r2) * ds)
        need(abs(change - formula) < 1e-8 * abs(formula) and abs(formula) > 1e-2,
             f"a rotation by beta(s) changes the phase-modulus term by int(2 beta' j + beta'^2 r^2) ds = {formula:.9f}")
    print("6. with an added compensating field a(s) the local rotation is a symmetry (added structure, not F_C)")
    a_field = 0.3 + 0.5 * np.cos(3 * uu)

    def gauged(vv, aa):
        """int |nabla^perp v - a T x v|^2 ds."""
        sp, tg, kv, dss = frame(gamma)
        cov = ddu(vv) / sp[:, None] + np.sum(vv * kv, axis=1)[:, None] * tg - aa[:, None] * np.cross(tg, vv)
        return np.sum(np.sum(cov ** 2, axis=1) * dss)
    beta = 0.9 * np.cos(2 * uu) + 0.2 * np.sin(5 * uu)
    g0, g1 = gauged(v, a_field), gauged(rot(beta), a_field + ddu(beta) / speed)
    need(abs(g1 / g0 - 1) < 1e-10, f"int |nabla v - a T x v|^2 ds is unchanged under (beta, a + beta'): {g0:.9f}")
    need(abs(gauged(rot(beta), a_field) / g0 - 1) > 1e-3, "control: without the shift of a it changes")
    print("scaling_check.py: all checks passed")


if __name__ == "__main__":
    main()
