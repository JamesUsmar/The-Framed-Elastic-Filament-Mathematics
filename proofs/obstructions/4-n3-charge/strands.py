"""Multi-strand comparisons of F_C for N = 1..6 under stated confinement rules: part (b) of ``note.md``.

What it is for: obstruction 4 of Section 6 of the paper asks whether a multi-component comparison of F_C selects
N = 3. The note extends F_C to N disjoint closed strands with no new coefficient (the sum of the single-strand
functionals plus alpha_ex times the mutual Moebius energy of every ordered pair; a MODELLING CHOICE, the paper defines
F_C for one strand only) and proves that the energy per strand is least at N = 1 under every rule that admits the
free circle (Proposition B1). This script computes the energies under five concrete rules, each within a stated
ANSATZ FAMILY, so every energy printed is an upper bound for the true constrained minimum, not that minimum:

 U  no confinement: N coaxial circles in a stack with spacing h; E/N tends to e_1 as h grows.
 T  tube cage: N coaxial circles through the disc of radius a about a core circle of radius R_*, the radius of the
    free circle (the chamber is a fixed solid torus that contains the free circle); positions in the disc free; all
    strands Lk = 0, or all Lk = 1 (moduli free).
 H  link confinement, supplied by F_C itself: N congruent (1,1) torus curves on one torus (R0, a both free), every
    pair linked once (the torus link T(N,N)); they cannot be separated at finite energy.
 Q  a budget of linking Q = sum of Lk_k shared among unconfined circles of Theorem 4.1 (Q <= 3).
 L  a budget of length: total length 2 pi rho Lambda inside a ball of radius rho, as N coaxial circles (positions
    free) or as ONE strand wound p times ((p,1) torus coil).
For T and H it also prints the marginal costs E_N - E_(N-1) and the window of a per-strand reward mu (ADDED
STRUCTURE, not in F_C) for which N = 3 minimises E_N - mu N.

Coefficients: alpha_T = alpha_K = alpha_theta = 1/2, lambda = 20 (the paper's declared values, read from
``params/model.json`` when present and compared). alpha_ex is not declared by the paper: the values 0.1, 1, 10 are
this script's choice, as are a, rho, Lambda. Everything is floating point ("computed").

What it reads: ``params/model.json`` (optional comparison). What it writes: its log to standard output (kept in
``run.txt``). How it is run: ``python proofs/obstructions/4-n3-charge/strands.py`` (numpy, scipy; about four minutes).
Seeds are fixed. Guards: it stops with ``GuardError`` when the numerical mutual energy disagrees with the closed form,
when an optimiser returns an infeasible point, when the least value of rule T is reached by one start only or two resolutions of rule H
disagree (rule L, which has several local minima, instead prints how many starts reached each value), or when a
computed energy per strand contradicts Proposition B1 (E_N / N > e_1 for N >= 2).
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")       # many small matrix products: threads only slow them down
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import GuardError, coaxial_mutual, ddu, frame, local_terms, mobius_mutual, mobius_self, need  # noqa: E402

A_T, A_K, A_TH, LAM = 0.5, 0.5, 0.5, 20.0
ALPHA_EX = (0.1, 1.0, 10.0)
NS = range(1, 7)
RNG = np.random.default_rng(20261214)


def ring(radius, r, lk):
    """The local part of F_C on a round circle of this radius with constant modulus r and linking number lk."""
    return 2 * math.pi * (A_T * radius + (A_K + A_TH * lk ** 2 * r ** 2) / radius + LAM * radius * (r * r - 1) ** 2 / 4)


def circle_min(lk):
    """The upper-branch circle of Theorem 4.1: (R_*, r_0, energy without the Moebius term)."""
    b = A_K + A_TH * lk ** 2
    disc = b * b - 12 * A_T * A_TH ** 2 * lk ** 4 / LAM
    if disc <= 0:
        raise GuardError(f"no circle for Lk = {lk}")
    r2 = (b + math.sqrt(disc)) / (2 * A_T)
    r0 = math.sqrt(1 - 2 * A_TH * lk ** 2 / (LAM * r2))
    return math.sqrt(r2), r0, ring(math.sqrt(r2), r0, lk)


def e1(alpha_ex):
    """The global minimum of the single-strand F_C (Lemma B0 of the note): 4 pi sqrt(alpha_T alpha_K) + 4 alpha_ex."""
    return 4 * math.pi * math.sqrt(A_T * A_K) + 4 * alpha_ex


def coaxial_energy(radii, heights, moduli, lks, alpha_ex):
    """The N-strand F_C of coaxial circles."""
    n = len(radii)
    e = sum(ring(radii[k], moduli[k], lks[k]) for k in range(n)) + 4 * alpha_ex * n
    for i in range(n):
        for j in range(i + 1, n):
            e += 2 * alpha_ex * coaxial_mutual(radii[i], heights[i], radii[j], heights[j])
    return e


def torus_curve(n, big, small, p, q, phase=0.0):
    """n points of the curve t -> ((R0 + a cos(q t + phase)) cos(p t), (...) sin(p t), a sin(q t + phase))."""
    t = 2 * np.pi * np.arange(n) / n
    rr = big + small * np.cos(q * t + phase)
    return np.stack([rr * np.cos(p * t), rr * np.sin(p * t), small * np.sin(q * t + phase)], axis=1)


def gauss_linking(gamma1, gamma2):
    """The Gauss linking integral of two disjoint closed curves (an integer up to quadrature error)."""
    n1, n2 = gamma1.shape[0], gamma2.shape[0]
    d1, d2 = ddu(gamma1) * (2 * np.pi / n1), ddu(gamma2) * (2 * np.pi / n2)
    diff = gamma1[:, None, :] - gamma2[None, :, :]
    cross = np.cross(d1[:, None, :], d2[None, :, :])
    return float(np.sum(np.sum(cross * diff, axis=2) / np.sum(diff ** 2, axis=2) ** 1.5) / (4 * np.pi))


def best_of(fun, starts, constraints=(), bounds=None, agree=2e-6, min_hits=2):
    """Minimise from several starts with SLSQP; return the best feasible result and how many starts reached it.

    Stops unless at least ``min_hits`` starts reach the least value to the relative tolerance ``agree``.
    """
    results = []
    for x0 in starts:
        res = minimize(fun, x0, method="SLSQP", constraints=constraints, bounds=bounds,
                       options=dict(maxiter=2000, ftol=1e-12))
        feasible = all(np.all(np.atleast_1d(c["fun"](res.x)) > -1e-7) if c["type"] == "ineq"
                       else np.all(np.abs(np.atleast_1d(c["fun"](res.x))) < 1e-7) for c in constraints)
        # status 8 ("positive directional derivative") is SLSQP stopping at the limit of its finite-difference
        # gradient; such a point is kept only if feasible, and the agreement of several starts is required below
        if res.status in (0, 8) and feasible and np.isfinite(res.fun) and res.fun < 1e8:
            results.append(res)
    if not results:
        raise GuardError("no start gave a feasible point")
    best = min(results, key=lambda r: r.fun)
    hits = sum(1 for r in results if abs(r.fun - best.fun) < agree * abs(best.fun))
    if hits < min_hits:
        raise GuardError(f"the least value {best.fun} was reached by {hits} start(s) only")
    return best, hits, len(results)


# ---------------------------------------------------------------- rule T
def tube_rule(n, a, lk, alpha_ex):
    """Least energy found for n coaxial circles through the disc of radius a about the core circle of radius R_*(lk).

    The chamber is the solid torus of core radius R_*(lk), the radius of the free circle of Theorem 4.1, and tube
    radius a < R_*; it contains the free circle, so E_1 is the free value. Positions in the disc are free, and for
    lk != 0 so are the moduli.
    """
    r_star, r0, _ = circle_min(lk)
    if a >= r_star:
        raise GuardError("the tube radius must be below the core radius")
    if n == 1:
        return ring(r_star, r0, lk) + 4 * alpha_ex, None

    def unpack(x):
        xs, zs = x[:n] * np.cos(x[n:2 * n]), x[:n] * np.sin(x[n:2 * n])
        mod = x[2 * n:] if lk else np.ones(n)
        return r_star, xs, zs, mod

    scale = 1.0 + alpha_ex

    def fun(x):
        core, xs, zs, mod = unpack(x)
        for i, j in itertools.combinations(range(n), 2):
            if (xs[i] - xs[j]) ** 2 + (zs[i] - zs[j]) ** 2 < 1e-14:
                return 1e9
        return coaxial_energy(core + xs, zs, mod, [lk] * n, alpha_ex) / scale

    # polar coordinates (rad, ang) in the disc make the cage a box constraint 0 <= rad <= a, handled by L-BFGS-B
    bounds = [(0.0, a)] * n + [(None, None)] * n + ([(0.05, 1.5)] * n if lk else [])
    results = []
    for trial in range(24):
        if trial < 4:   # regular polygon near the wall, four orientations
            rad, ang = np.full(n, 0.98 * a), 2 * np.pi * np.arange(n) / n + trial * np.pi / (2 * n)
        elif trial < 8 and n >= 3:   # one strand near the centre, the others near the wall
            rad = np.append(np.full(n - 1, 0.98 * a), 0.02 * a)
            ang = np.append(2 * np.pi * np.arange(n - 1) / (n - 1) + (trial - 4) * np.pi / (2 * (n - 1)), 0.3)
        else:
            rad, ang = a * np.sqrt(RNG.uniform(0.05, 0.95, n)), RNG.uniform(0, 2 * np.pi, n)
        x0 = np.concatenate([rad, ang, [r0] * n if lk else []])
        res = minimize(fun, x0, method="L-BFGS-B", bounds=bounds, options=dict(maxiter=5000, ftol=1e-15, gtol=1e-10))
        if np.isfinite(res.fun) and res.fun < 1e8:
            results.append(res)
    best = min(results, key=lambda r: r.fun)
    hits = sum(1 for r in results if abs(r.fun - best.fun) < 1e-7 * abs(best.fun))
    if hits < 2:
        raise GuardError(f"rule T, N = {n}: the least value {best.fun * scale} was reached by one start only")
    return best.fun * scale, (unpack(best.x), hits)


# ---------------------------------------------------------------- rule H
def link_rule(n, alpha_ex, npts=160):
    """Least energy found for the torus link T(n,n) as n congruent (1,1) torus curves; Lk = 0, |v| = 1 on each."""
    if n == 1:
        return e1(alpha_ex), None

    def fun(x):
        big, ratio = x
        if not (0.05 < ratio < 0.95 and big > 0.05):
            return 1e9
        small = ratio * big
        g0 = torus_curve(npts, big, small, 1, 1)
        length, bend, _, _, _ = local_terms(g0, np.zeros_like(g0))
        per = A_T * length + A_K * bend + alpha_ex * mobius_self(g0)
        mutual = sum(mobius_mutual(g0, torus_curve(npts, big, small, 1, 1, 2 * np.pi * k / n)) for k in range(1, n))
        return n * per + alpha_ex * n * mutual

    best = None
    for x0 in ((1.0, 0.5), (2.0, 0.7), (1.5, 0.3)):
        res = minimize(fun, x0, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-11, maxiter=4000))
        if best is None or res.fun < best.fun:
            best = res
        if abs(res.fun - best.fun) > 1e-6 * abs(best.fun):
            raise GuardError(f"rule H, N = {n}: restarts disagree ({res.fun} against {best.fun})")
    return best.fun, best.x


# ---------------------------------------------------------------- rule L
def ball_rings(n, lam_len, rho, alpha_ex):
    """Least energy found for n coaxial circles (Lk = 0, |v| = 1) in a ball of radius rho with total length 2 pi rho lam_len.

    Returns (energy, number of the 30 starts that reached it), or None where no such configuration exists. This
    problem has several local minima, so the value is the best found, an upper bound; the starts are drawn from a
    generator seeded by (n, Lambda, alpha_ex), so the value does not depend on the order of the calls.
    """
    if n < lam_len - 1e-12 or (n == 1 and lam_len > 1) or (n >= 2 and n <= lam_len + 1e-12):
        return None
    if n == 1:
        return ring(rho * lam_len, 1.0, 0) + 4 * alpha_ex, 30
    rng = np.random.default_rng([20261214, n, int(round(1000 * lam_len)), int(round(1000 * alpha_ex))])

    def fun(x):
        radii, zs = x[:n], x[n:]
        if np.any(radii <= 1e-3):
            return 1e9
        for i, j in itertools.combinations(range(n), 2):
            if (radii[i] - radii[j]) ** 2 + (zs[i] - zs[j]) ** 2 < 1e-12:
                return 1e9
        return coaxial_energy(radii, zs, np.ones(n), [0] * n, alpha_ex)

    cons = [dict(type="eq", fun=lambda x: np.sum(x[:n]) - rho * lam_len),
            dict(type="ineq", fun=lambda x: rho * rho - x[:n] ** 2 - x[n:] ** 2)]
    mean = rho * lam_len / n
    zmax = math.sqrt(rho * rho - mean * mean)
    starts = []
    for trial in range(30):
        if trial == 0:
            radii, zs = np.full(n, mean), np.linspace(-0.9 * zmax, 0.9 * zmax, n)
        else:
            radii = mean * (1 + 0.05 * rng.uniform(-1, 1, n))
            radii *= rho * lam_len / radii.sum()
            zs = np.sort(rng.uniform(-0.8 * zmax, 0.8 * zmax, n))
        starts.append(np.concatenate([radii, zs]))
    best, hits, _ = best_of(lambda x: fun(x) / (1 + alpha_ex), starts, cons, [(1e-2, rho)] * n + [(-rho, rho)] * n,
                            agree=1e-5, min_hits=1)
    return best.fun * (1 + alpha_ex), hits


def ball_coil(p, lam_len, rho, alpha_ex, npts=160):
    """Least energy found for ONE strand wound p times, a (p,1) torus coil of length 2 pi rho lam_len in the ball."""
    target = 2 * math.pi * rho * lam_len
    if p < lam_len + 1e-12 or p == 1:
        return None

    def core_for(small):
        lo, hi = small * 1.02, rho * lam_len / p + small
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if frame(torus_curve(npts, mid, small, p, 1))[3].sum() < target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def fun(small):
        big = core_for(small)
        if big + small > rho or big <= small * 1.03:
            return 1e9
        g = torus_curve(npts, big, small, p, 1)
        length, bend, _, _, _ = local_terms(g, np.zeros_like(g))
        return A_T * length + A_K * bend + alpha_ex * mobius_self(g)

    grid = np.linspace(0.02 * rho, 0.6 * rho, 30)
    vals = np.array([fun(s) for s in grid])
    if vals.min() >= 1e9:
        return None
    k = int(np.argmin(vals))
    lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    res = minimize(lambda s: fun(s[0]), [grid[k]], method="Nelder-Mead", bounds=[(lo, hi)],
                   options=dict(xatol=1e-9, fatol=1e-11))
    return min(res.fun, vals[k])


def fmt(x):
    """A number for a table cell, or a dash."""
    return "    -     " if x is None else f"{x:10.5f}"


def windows(label, energies):
    """Print E_N/N, the marginal costs and the reward window in which N = 3 minimises E_N - mu N."""
    per = [energies[k] / (k + 1) for k in range(len(energies))]
    marg = [energies[k] - energies[k - 1] for k in range(1, len(energies))]
    print(f"       {label}  E_N/N: " + " ".join(f"{x:9.5f}" for x in per))
    print(f"       {label}  E_N - E_(N-1), N = 2..6: " + " ".join(f"{x:9.5f}" for x in marg))
    increasing = all(per[k + 1] > per[k] for k in range(len(per) - 1))
    convex = all(marg[k + 1] > marg[k] for k in range(len(marg) - 1))
    print(f"       {label}  E_N/N strictly increasing in N: {increasing}; marginal cost increasing (convex): {convex};"
          f" argmin of E_N/N: N = {1 + int(np.argmin(per))}")
    if convex:
        print(f"       {label}  with an ADDED reward mu per strand, N = 3 minimises E_N - mu N exactly for "
              f"{marg[1]:.5f} < mu < {marg[2]:.5f}; N = 2 for {marg[0]:.5f} < mu < {marg[1]:.5f}; "
              f"N = 4 for {marg[2]:.5f} < mu < {marg[3]:.5f}")
    return per, increasing


def main():
    print("strands.py: multi-strand comparisons of F_C, N = 1..6 (all numbers floating point, within ansatz families)")
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "params", "model.json")
    if os.path.exists(path):
        with open(path) as f:
            model = json.load(f)
        need((model["alpha_T"]["value"], model["alpha_K"]["value"], model["alpha_theta"]["value"],
              model["lambda"]["value"]) == (A_T, A_K, A_TH, LAM), "coefficients equal those of params/model.json")
        need("alpha_ex" not in model, "params/model.json declares no alpha_ex: the values 0.1, 1, 10 are this script's choice")

    print("0. checks of the ingredients")
    g1 = torus_curve(400, 1.3, 0.0, 1, 0)
    g2 = torus_curve(400, 0.8, 0.0, 1, 0) + np.array([0, 0, 0.45])
    num, exact = mobius_mutual(g1, g2), coaxial_mutual(1.3, 0.0, 0.8, 0.45)
    need(abs(num / exact - 1) < 1e-12, f"mutual energy of two coaxial circles: quadrature {num:.10f}, closed form {exact:.10f}")
    for npts in (120, 160, 240):
        g = torus_curve(npts, 1.0, 0.4, 3, 1)
        print(f"       (3,1) coil, {npts} points: E_M = {mobius_self(g):.10f}, bending = {local_terms(g, 0*g)[1]:.10f}")
    need(abs(mobius_self(torus_curve(160, 1.0, 0.4, 3, 1)) / mobius_self(torus_curve(320, 1.0, 0.4, 3, 1)) - 1) < 1e-8,
         "E_M of the coil has converged at 160 points")
    for lk in (0, 1, 2, 3):
        r_star, r0, e = circle_min(lk)
        res = minimize(lambda x: ring(x[0], x[1], lk), [r_star * 1.05, r0 * 0.98], method="Nelder-Mead",
                       options=dict(xatol=1e-10, fatol=1e-13))
        need(abs(res.fun - e) < 1e-8, f"Lk = {lk}: circle of Theorem 4.1 is a local minimum of the ring energy in (R, r): "
             f"R = {r_star:.6f}, r0 = {r0:.6f}, E - 4 alpha_ex = {e:.6f}")
    need(abs(circle_min(0)[2] - e1(0.0)) < 1e-13, "e_1 = 4 pi sqrt(alpha_T alpha_K) + 4 alpha_ex is the Lk = 0 circle")
    for n in (2, 3, 5):
        g0, gk = torus_curve(200, 1.0, 0.6, 1, 1), torus_curve(200, 1.0, 0.6, 1, 1, 2 * np.pi / n)
        need(abs(abs(gauss_linking(g0, gk)) - 1) < 1e-9, f"rule H: two (1,1) torus curves a phase 2 pi/{n} apart have "
             f"Gauss linking number {gauss_linking(g0, gk):+.10f}")
    need(abs(gauss_linking(torus_curve(200, 1.0, 0.0, 1, 0), torus_curve(200, 1.3, 0.0, 1, 0) + np.array([0, 0, 0.4]))) < 1e-9,
         "control: two coaxial circles (rules U, T, L) have Gauss linking number 0")

    all_per = []
    print("U. no confinement: stack of N coaxial unit-modulus circles of radius R_* = 1, spacing h; (E_N/N - e_1)")
    for alpha_ex in ALPHA_EX:
        for h in (1.0, 10.0, 100.0, 1000.0):
            row = []
            for n in NS:
                e = coaxial_energy([1.0] * n, [h * k for k in range(n)], [1.0] * n, [0] * n, alpha_ex)
                row.append(e / n - e1(alpha_ex))
                if n >= 2:
                    all_per.append((e / n, e1(alpha_ex)))
            print(f"       alpha_ex = {alpha_ex:5.1f}, h = {h:7.1f}: " + " ".join(f"{x:10.3e}" for x in row))
        need(all(0 < x < 1e-3 * alpha_ex for x in row[1:]), f"alpha_ex = {alpha_ex}: the excess is positive and below 1e-3 alpha_ex at h = 1000")

    print("T. tube cage: solid torus of core radius R_*(Lk) and tube radius a; positions in the disc free; E_N for N = 1..6")
    for lk in (0, 1):
        for a in (0.25, 0.75):
            for alpha_ex in ALPHA_EX:
                energies, shapes = [], []
                for n in NS:
                    e, info = tube_rule(n, a, lk, alpha_ex)
                    energies.append(e)
                    if info:
                        (core, xs, zs, mod), hits = info
                        rad = np.sqrt(xs ** 2 + zs ** 2) / a
                        shapes.append(f"N={n}: on wall {int(np.sum(rad > 0.999))}, inside {int(np.sum(rad <= 0.999))}"
                                      f" (best reached by {hits} starts)")
                label = f"Lk={lk} a={a:4.2f} alpha_ex={alpha_ex:5.1f}"
                print(f"       {label}  E_N:   " + " ".join(f"{x:9.5f}" for x in energies))
                per, inc = windows(label, energies)
                floor = ring(*circle_min(lk)[:2], lk) + 4 * alpha_ex
                need(all(p > floor for p in per[1:]) and inc, f"{label}: E_N/N > E_1 for N >= 2 and increasing")
                if lk == 0:
                    all_per.extend((p, e1(alpha_ex)) for p in per[1:])
                print("       " + label + "  " + "; ".join(shapes))

    print("H. link confinement T(N,N): N congruent (1,1) torus curves, every pair linked once; R0 and a free")
    for alpha_ex in ALPHA_EX:
        energies, shapes = [], []
        for n in NS:
            e, x = link_rule(n, alpha_ex)
            energies.append(e)
            if x is not None:
                shapes.append(f"N={n}: R0={x[0]:.4f}, a/R0={x[1]:.4f}")
        label = f"alpha_ex={alpha_ex:5.1f}"
        print(f"       {label}  E_N:   " + " ".join(f"{x:9.5f}" for x in energies))
        per, inc = windows(label, energies)
        need(all(p > e1(alpha_ex) for p in per[1:]), f"{label}: E_N/N > e_1 for N >= 2")
        all_per.extend((p, e1(alpha_ex)) for p in per[1:])
        print("       " + label + "  " + "; ".join(shapes))
    e2, x2 = link_rule(2, 1.0)
    e2_fine, _ = link_rule(2, 1.0, npts=320)
    need(abs(e2 / e2_fine - 1) < 1e-7, f"rule H, N = 2, alpha_ex = 1: 160 and 320 points agree ({e2:.8f}, {e2_fine:.8f})")

    print("Q. a budget of linking Q shared among unconfined circles of Theorem 4.1 (mutual energy -> 0 at separation);")
    print("   total energy minus 4 alpha_ex per strand, so each added strand costs a further 4 alpha_ex")
    ecirc = {lk: circle_min(lk)[2] for lk in (0, 1, 2, 3)}
    print("       E_Lk - 4 alpha_ex: " + ", ".join(f"Lk={lk}: {ecirc[lk]:.6f}" for lk in ecirc))
    for q in (2, 3):
        parts = [p for p in itertools.combinations_with_replacement(range(1, q + 1), 1) if sum(p) == q]
        for k in range(2, q + 1):
            parts += [p for p in itertools.combinations_with_replacement(range(1, q + 1), k) if sum(p) == q]
        vals = {p: sum(ecirc[x] for x in p) for p in parts}
        print(f"       Q = {q}: " + "; ".join(f"{p}: {v:.6f}" for p, v in vals.items()))
        bestp = min(vals, key=vals.get)
        print(f"       Q = {q}: least within the circle family: partition {bestp} (N = {len(bestp)})")
        need(bestp == (q,), f"Q = {q}: one strand carrying all the linking costs least within the circle family (subadditivity)")

    print("L. a budget of length 2 pi rho Lambda in a ball of radius rho = 1; N coaxial circles, or one strand wound p times")
    print("   (N components need N >= Lambda, and N > Lambda when N >= 2; a dash marks an infeasible case)")
    for alpha_ex in ALPHA_EX:
        for lam_len in (0.8, 1.5, 2.5, 3.5):
            rings = [None if (r := ball_rings(n, lam_len, 1.0, alpha_ex)) is None else r[0] for n in NS]
            coils = [ball_coil(p, lam_len, 1.0, alpha_ex) for p in NS]
            feas = [(e, n) for n, e in zip(NS, rings) if e is not None]
            cfeas = [(e, p) for p, e in zip(NS, coils) if e is not None]
            print(f"       alpha_ex = {alpha_ex:5.1f}, Lambda = {lam_len}: rings E_N: " + " ".join(fmt(e) for e in rings))
            print(f"       {'':35s} coil  E_p: " + " ".join(fmt(e) for e in coils))
            text = f"       -> least over N components: N = {min(feas)[1]} (smallest feasible N is {min(n for _, n in feas)})"
            if cfeas:
                cb = min(cfeas)
                text += f"; best coil p = {cb[1]}, E = {cb[0]:.5f}, " + ("BELOW" if cb[0] < min(feas)[0] else "above") + " the best rings"
            print(text)
    print("   the N (<= 6) of least energy among N coaxial circles, as the stipulated ratio Lambda varies:")
    grid = [round(0.25 * k, 2) for k in range(2, 20)]
    for alpha_ex in ALPHA_EX:
        row, margins, fewest = [], [], 30
        for lam_len in grid:
            feas = sorted((r[0], n, r[1]) for n in NS if (r := ball_rings(n, lam_len, 1.0, alpha_ex)) is not None)
            row.append(feas[0][1])
            margins.append(feas[1][0] / feas[0][0] - 1)
            fewest = min(fewest, min(f[2] for f in feas))
        print(f"       alpha_ex = {alpha_ex:5.1f}: " + " ".join(f"{lam_len:g}:{n}" for lam_len, n in zip(grid, row)))
        print(f"       alpha_ex = {alpha_ex:5.1f}: least relative margin between the best N and the runner-up: {min(margins):.3f}"
              f" (at Lambda = {grid[int(np.argmin(margins))]}); fewest starts (of 30) reaching a reported value: {fewest}")
        three = [lam_len for lam_len, n in zip(grid, row) if n == 3]
        print(f"       alpha_ex = {alpha_ex:5.1f}: N = 3 has the least energy for Lambda in {three}")
        need(len(set(row)) >= 4, f"alpha_ex = {alpha_ex}: the selected N takes at least four different values as Lambda varies")

    need(all(p > e for p, e in all_per), f"Proposition B1 holds in all {len(all_per)} computed cases with Lk = 0: E_N/N > e_1")
    print("strands.py: all checks passed")


if __name__ == "__main__":
    main()
