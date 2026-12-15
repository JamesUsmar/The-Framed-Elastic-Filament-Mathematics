"""Independent check of Part B of ../note.md (multi-strand energies) with fresh code.

What it is for: the adversarial verification of obstruction 4. It shares no code with ../curves.py or ../strands.py.
The Moebius self-energy is computed here by a different method from the attempt's: the regularised integrand
|x-y|^-2 - d(x,y)^-2 is summed directly on a staggered grid (s on nodes, t on half-nodes, so the diagonal is never
hit), arc length from the exact speed by fine quadrature, and Richardson-extrapolated over two resolutions. The
optimisations use scipy's differential_evolution (a global method) instead of the attempt's multi-start local ones.

Checks (floating point, "computed"; tolerances stated at each):
 0  E_M(circle) = 4 by this method; closed form of the mutual energy of coaxial circles against scipy dblquad.
 1  circle energies of Theorem 4.1 for Lk = 0..3 (rule Q) and the subadditivity claimed.
 2  rule T: E_N/N for three table entries.
 3  rule H: E_N/N for N = 2, 3 at alpha_ex = 1 and N = 2 at alpha_ex = 0.1.
 4  rule L: energies at Lambda = 2.5 and 2.75 (alpha_ex = 1), which N is least.
 5  the hereditary inequality (N-1) F^(N) = sum_k F^(N-1)[drop k] + alpha_ex sum M on random coaxial configurations,
    and the bound of Proposition B1.3 on the rule-T values.
 6  Lemma B0 on random closed curves: alpha_T L + alpha_K int K^2 >= 4 pi sqrt(alpha_T alpha_K).

Reads nothing; writes its log to standard output. Run: python proofs/obstructions/4-n3-charge/verify/verify_part_b.py
(about two minutes). Seeds fixed. Stops with AssertionError when a check fails.
"""
import itertools
import math

import numpy as np
from scipy import integrate, optimize

AT = AK = ATH = 0.5
LAM = 20.0
PI = math.pi


def close(a, b, rel, what):
    print(f"  {'ok ' if abs(a / b - 1) < rel else 'FAIL'} {what}: mine {a:.6f}, note {b:.6f} (rel. tol. {rel:g})")
    assert abs(a / b - 1) < rel, what


# ---------------------------------------------------------------- geometry of (p,q) torus curves, analytic
def tcurve(t, big, small, p, q, ph=0.0):
    rr = big + small * np.cos(q * t + ph)
    return np.stack([rr * np.cos(p * t), rr * np.sin(p * t), small * np.sin(q * t + ph)], axis=-1)


def tspeed(t, big, small, p, q, ph=0.0):
    rr = big + small * np.cos(q * t + ph)
    return np.sqrt((p * rr) ** 2 + (q * small) ** 2)


def tcurv2(t, big, small, p, q, ph=0.0):
    """Squared curvature |g' x g''|^2 / |g'|^6 from analytic derivatives."""
    a, c, s = q * t + ph, np.cos(p * t), np.sin(p * t)
    rr, r1, r2 = big + small * np.cos(a), -q * small * np.sin(a), -q * q * small * np.cos(a)
    g1 = np.stack([r1 * c - p * rr * s, r1 * s + p * rr * c, q * small * np.cos(a)], -1)
    g2 = np.stack([r2 * c - 2 * p * r1 * s - p * p * rr * c, r2 * s + 2 * p * r1 * c - p * p * rr * s,
                   -q * q * small * np.sin(a)], -1)
    cr = np.cross(g1, g2)
    return np.sum(cr * cr, -1) / np.sum(g1 * g1, -1) ** 3


def arclen(t, args, fine=20000):
    """Arc length from parameter 0 to each t (periodic trapezium on a fine grid, then interpolation)."""
    tf = np.linspace(0, 2 * PI, fine + 1)
    sf = tspeed(tf, *args)
    cum = np.concatenate([[0], np.cumsum((sf[1:] + sf[:-1]) / 2 * (tf[1] - tf[0]))])
    return np.interp(t, tf, cum), cum[-1]


def em_self_raw(args, n):
    t1 = 2 * PI * np.arange(n) / n
    t2 = t1 + PI / n
    x, y = tcurve(t1, *args), tcurve(t2, *args)
    a1, length = arclen(t1, args)
    a2, _ = arclen(t2, args)
    d = np.abs(a1[:, None] - a2[None, :])
    d = np.minimum(d, length - d)
    e2 = np.sum((x[:, None, :] - y[None, :, :]) ** 2, -1)
    w1, w2 = tspeed(t1, *args) * 2 * PI / n, tspeed(t2, *args) * 2 * PI / n
    return float(w1 @ (1 / e2 - 1 / d ** 2) @ w2)


def em_self(args, n=300):
    """Richardson extrapolation of the staggered sum (error O(h^2))."""
    a, b = em_self_raw(args, n), em_self_raw(args, 2 * n)
    return (4 * b - a) / 3


def mutual(args1, args2, n=400):
    t = 2 * PI * np.arange(n) / n
    x, y = tcurve(t, *args1), tcurve(t, *args2)
    e2 = np.sum((x[:, None, :] - y[None, :, :]) ** 2, -1)
    w1, w2 = tspeed(t, *args1) * 2 * PI / n, tspeed(t, *args2) * 2 * PI / n
    return float(w1 @ (1 / e2) @ w2)


def bend_len(args, n=2000):
    t = 2 * PI * np.arange(n) / n
    w = tspeed(t, *args) * 2 * PI / n
    return w.sum(), float(np.sum(tcurv2(t, *args) * w))


print("0. ingredients")
em_c = em_self((1.7, 0.0, 1, 0))
print(f"  E_M(circle) by the staggered method: {em_c:.8f}")
assert abs(em_c - 4) < 2e-4
em_e = [em_self((1.0, 0.4, 1, 1), n) for n in (200, 400)]
print(f"  E_M((1,1) torus curve, R0 = 1, a = 0.4): {em_e[0]:.6f} (n = 200), {em_e[1]:.6f} (n = 400)")
assert abs(em_e[0] - em_e[1]) < 2e-3


def cm(r1, z1, r2, z2):
    h2 = (z1 - z2) ** 2
    return 4 * PI ** 2 * r1 * r2 / math.sqrt(((r1 - r2) ** 2 + h2) * ((r1 + r2) ** 2 + h2))


for (r1, r2, h) in ((1.3, 0.8, 0.45), (1.0, 1.0, 0.2), (0.4, 2.0, 0.0)):
    val, _ = integrate.quad(lambda ph: 2 * PI * r1 * r2 / (r1 * r1 + r2 * r2 + h * h - 2 * r1 * r2 * math.cos(ph)),
                            0, 2 * PI, epsabs=1e-13, epsrel=1e-13)
    close(val, cm(r1, 0, r2, h), 1e-10, f"coaxial mutual energy r1={r1}, r2={r2}, h={h}")

print("1. circles of Theorem 4.1 (rule Q)")


def ring(R, r, lk):
    return 2 * PI * (AT * R + (AK + ATH * lk * lk * r * r) / R + LAM * R * (r * r - 1) ** 2 / 4)


E = {}
for lk, ref in ((0, 2 * PI), (1, 8.8576), (2, 13.9329), (3, 19.6579)):
    res = optimize.differential_evolution(lambda x: ring(x[0], x[1], lk), [(0.2, 8), (0.05, 1.5)], seed=1, tol=1e-12,
                                          atol=1e-12, polish=True)
    B = AK + ATH * lk * lk
    R2 = (B + math.sqrt(B * B - 12 * AT * ATH ** 2 * lk ** 4 / LAM)) / (2 * AT)
    r02 = 1 - 2 * ATH * lk * lk / (LAM * R2)
    assert abs(res.x[0] ** 2 - R2) < 1e-5 and abs(res.x[1] ** 2 - r02) < 1e-5, "closed form of Theorem 4.1"
    E[lk] = ring(math.sqrt(R2), math.sqrt(r02), lk)
    close(E[lk], ref, 2e-5, f"Lk = {lk}: global minimum of the ring energy in (R, r), minus 4 alpha_ex")
assert E[3] < E[1] + E[2] < 3 * E[1] and E[2] < 2 * E[1]
print(f"  ok  E3 = {E[3]:.4f} < E1 + E2 = {E[1] + E[2]:.4f} < 3 E1 = {3 * E[1]:.4f};  E2 = {E[2]:.4f} < 2 E1 = {2 * E[1]:.4f}")

print("2. rule T (tube cage), differential evolution over positions in the disc")


def coax(radii, zs, mods, lk, aex):
    n = len(radii)
    e = sum(ring(radii[k], mods[k], lk) for k in range(n)) + 4 * aex * n
    for i, j in itertools.combinations(range(n), 2):
        e += 2 * aex * cm(radii[i], zs[i], radii[j], zs[j])
    return e


def rule_t(n, a, lk, aex, seed=3):
    B = AK + ATH * lk * lk
    R2 = (B + math.sqrt(B * B - 12 * AT * ATH ** 2 * lk ** 4 / LAM)) / (2 * AT)
    core = math.sqrt(R2)

    def f(x):
        rad, ang = x[:n], x[n:2 * n]
        xs, zs = rad * np.cos(ang), rad * np.sin(ang)
        mods = x[2 * n:] if lk else np.ones(n)
        for i, j in itertools.combinations(range(n), 2):
            if (xs[i] - xs[j]) ** 2 + (zs[i] - zs[j]) ** 2 < 1e-12:
                return 1e12
        return coax(core + xs, zs, mods, lk, aex)

    bounds = [(0, a)] * n + [(0, 2 * PI)] * n + ([(0.05, 1.5)] * n if lk else [])
    res = optimize.differential_evolution(f, bounds, seed=seed, tol=1e-10, atol=1e-10, popsize=40, maxiter=3000, polish=True)
    return res.fun / n


for (lk, a, aex, n, ref) in ((0, 0.75, 1.0, 2, 17.525), (0, 0.75, 1.0, 3, 27.197), (0, 0.75, 0.1, 3, 9.610),
                             (1, 0.25, 1.0, 2, 66.395), (0, 0.25, 0.1, 4, 21.128), (1, 0.75, 1.0, 3, 45.224)):
    close(rule_t(n, a, lk, aex), ref, 1e-4, f"rule T Lk={lk} a={a} alpha_ex={aex} N={n}: E_N/N")

print("3. rule H (N congruent (1,1) torus curves, every pair linked once)")


def rule_h(n, aex, npts=160):
    def f(x):
        big, ratio = x
        if not (0.05 < ratio < 0.95 and big > 0.05):
            return 1e12
        args = (big, ratio * big, 1, 1)
        L, bend = bend_len(args)
        per = AT * L + AK * bend + aex * em_self(args, npts)
        mut = sum(mutual(args, (big, ratio * big, 1, 1, 2 * PI * k / n), 2 * npts) for k in range(1, n))
        return per + aex * mut

    best = min((optimize.minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-8)) for x0 in
                ((1.0, 0.5), (2.5, 0.6))), key=lambda r: r.fun)
    return best.fun, best.x


for (n, aex, ref) in ((2, 1.0, 35.821), (3, 1.0, 66.992), (2, 0.1, 9.763), (4, 10.0, 962.168)):
    val, x = rule_h(n, aex)
    close(val, ref, 5e-4, f"rule H N={n} alpha_ex={aex}: E_N/N (R0={x[0]:.4f}, a/R0={x[1]:.4f})")

print("4. rule L (length budget in the unit ball), alpha_ex = 1")


def rule_l(n, lam_len, aex, seed=5):
    """n coaxial circles, radii sum to lam_len, each inside the unit ball; radii via a simplex parametrisation."""
    def f(x):
        radii = np.append(x[:n - 1], lam_len - np.sum(x[:n - 1]))
        if radii[-1] <= 1e-2 or radii[-1] > 1:
            return 1e12
        zmax = np.sqrt(np.maximum(1 - radii ** 2, 0))
        zs = (2 * x[n - 1:] - 1) * zmax
        for i, j in itertools.combinations(range(n), 2):
            if (radii[i] - radii[j]) ** 2 + (zs[i] - zs[j]) ** 2 < 1e-12:
                return 1e12
        return coax(radii, zs, np.ones(n), 0, aex)

    bounds = [(1e-2, 1)] * (n - 1) + [(0, 1)] * n
    res = optimize.differential_evolution(f, bounds, seed=seed, tol=1e-10, atol=1e-10, popsize=40, maxiter=4000, polish=True)
    return res.fun


vals = {}
for lam_len in (2.5, 2.75):
    vals[lam_len] = {n: rule_l(n, lam_len, 1.0) for n in (3, 4, 5)}
    print(f"  Lambda = {lam_len}: " + ", ".join(f"E_{n} = {e:.4f}" for n, e in vals[lam_len].items()))
close(vals[2.5][3], 137.7, 1e-3, "rule L, Lambda = 2.5, alpha_ex = 1: best rings (N = 3)")
assert min(vals[2.5], key=vals[2.5].get) == 3, "N = 3 is not the least at Lambda = 2.5"
assert min(vals[2.75], key=vals[2.75].get) == 4, "N = 4 is not the least at Lambda = 2.75"
print("  ok  least N is 3 at Lambda = 2.5 and 4 at Lambda = 2.75, as the note's table says")

print("5. hereditary identity and the bound of Proposition B1.3")
rng = np.random.default_rng(11)
for _ in range(200):
    n = int(rng.integers(2, 7)); aex = float(rng.uniform(0.05, 10))
    radii, zs = rng.uniform(0.3, 2, n), rng.uniform(-2, 2, n)
    full = coax(radii, zs, np.ones(n), 0, aex)
    drops = sum(coax(np.delete(radii, k), np.delete(zs, k), np.ones(n - 1), 0, aex) for k in range(n))
    msum = sum(2 * cm(radii[i], zs[i], radii[j], zs[j]) for i, j in itertools.combinations(range(n), 2))
    assert abs((n - 1) * full - drops - aex * msum) < 1e-8 * full
print("  ok  (N-1) F^(N) = sum over k of F^(N-1)[strand k removed] + alpha_ex sum_{i != j} M_ij on 200 random configurations")
e1 = 2 * PI + 4.0
for n, per in ((2, 17.525), (3, 27.197), (4, 37.999)):        # rule T, Lk = 0, a = 0.75, alpha_ex = 1; D = 2(1 + 0.75)
    EN = n * per
    bound = 1.0 * n * (n - 1) * (4 * PI ** 2 * AK) ** 2 / (EN ** 2 * 3.5 ** 2)
    assert EN - n * e1 >= bound > 0
    print(f"  ok  B1.3 at N = {n}: E_N - N e_1 = {EN - n * e1:.3f} >= {bound:.4f}")

print("6. Lemma B0 on random closed curves (truncated Fourier series)")
worst = 1e9
for _ in range(300):
    m = 4
    c = rng.normal(size=(3, m, 2)) / np.arange(1, m + 1)[None, :, None] ** 2
    c *= rng.uniform(0.2, 3)
    t = 2 * PI * np.arange(2000) / 2000
    k = np.arange(1, m + 1)
    g1 = np.einsum("dmk,mt->dt", c[:, :, :1] * 1, -k[:, None] * np.sin(np.outer(k, t))) + np.einsum("dm,mt->dt", c[:, :, 1], k[:, None] * np.cos(np.outer(k, t)))
    g2 = np.einsum("dm,mt->dt", c[:, :, 0], -(k ** 2)[:, None] * np.cos(np.outer(k, t))) + np.einsum("dm,mt->dt", c[:, :, 1], -(k ** 2)[:, None] * np.sin(np.outer(k, t)))
    sp_ = np.linalg.norm(g1, axis=0)
    if sp_.min() < 1e-2:
        continue
    cr = np.cross(g1.T, g2.T)
    k2 = np.sum(cr * cr, 1) / sp_ ** 6
    ds = sp_ * 2 * PI / 2000
    worst = min(worst, AT * ds.sum() + AK * np.sum(k2 * ds) - 4 * PI * math.sqrt(AT * AK))
print(f"  least excess of alpha_T L + alpha_K int K^2 over 2 pi on the random curves: {worst:.4f}")
assert worst > 0
print("verify_part_b.py: all checks passed")
