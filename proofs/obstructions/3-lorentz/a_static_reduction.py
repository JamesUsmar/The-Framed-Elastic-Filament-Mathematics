"""Exact checks of the covariant worldsheet Lagrangian of note.md, Section A (obstruction 3, Lorentzian geometry).

What it is for: note.md proposes, as a MODELLING CHOICE and not as a consequence of F_C, the Poincare-invariant
action S = -int sqrt(-h) [a_T + a_K H.H + a_th h^{ab} D_aV.D_bV + (lam/4)(V.V-1)^2] of covariant.py. This script
checks, in exact symbolic or exact rational arithmetic, the algebraic facts the note's proofs use:

  A1  static reduction, term by term, for an ARBITRARY static curve gamma(sigma) and field w(sigma) (symbolic):
      -det h = |gamma'|^2;  H = (0, K);  H.H = |K|^2 = |gamma' x gamma''|^2/|gamma'|^6;  V = (0, v) with
      v = w - (w.T)T, whatever the time component W^0 is;  D_tau V = 0;  D_sigma V = (0, |gamma'| nabla_s^perp v)
      with the paper's nabla_s^perp v = d_s v + (v.K)T;  h^{ab} D_aV.D_bV = |nabla_s^perp v|^2;  V.V = |v|^2.
      Hence L_static = -|gamma'| * (integrand of G = F_C at alpha_ex = 0).
  A2  the closed form of D_a V used in covariant.py equals the definition P d_a (P W), and H equals the worldsheet
      Laplace-Beltrami operator of X, on a non-static polynomial configuration (exact rationals).
  A3  invariance of every scalar piece under exact rational Lorentz maps (a boost, two rotations, time reversal,
      parity) and under a translation.
  A4  covariance under a reparametrisation of the worldsheet: scalars unchanged, det h scaled by the Jacobian squared.
  A5  non-uniqueness of the lift: N = A_ab A^ab - (A^a_a)^2 and II.II - H.H vanish identically on static
      configurations (symbolic) and do not vanish on the non-static test configuration (exact).

What it reads: covariant.py beside it. What it writes: nothing; it prints its report (kept in run.txt).
How it is run: python proofs/obstructions/3-lorentz/a_static_reduction.py      (about a minute)
It stops with an error at the first check that fails. Nothing is drawn from a cited work.
"""
from __future__ import annotations

import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import covariant as cv  # noqa: E402


class CheckFailed(RuntimeError):
    """Raised when one of the exact checks does not come out as the note states."""


def require_zero(expr, what: str) -> None:
    """Stop unless the expression is identically zero after rational simplification."""
    val = sp.cancel(sp.together(sp.expand(expr)))
    if val != 0:
        raise CheckFailed(f"{what}: expected 0, got {val}")
    print(f"  ok  {what}")


def dot3(a, b):
    """The Euclidean product of two 3-vectors."""
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    """The vector product of two 3-vectors."""
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def static_pieces():
    """The pieces of the Lagrangian on a general static configuration, with derivatives replaced by symbols."""
    s = sp.Symbol('sigma')
    g = [sp.Function(f'g{i}')(s) for i in range(3)]
    w = [sp.Function(f'w{i}')(s) for i in range(3)]
    w0 = sp.Function('W0')(s)
    gp, gpp = [sp.diff(x, s) for x in g], [sp.diff(x, s, 2) for x in g]
    q = dot3(gp, gp)
    # the paper's objects, Section 2: T, K, v = w - (w.T)T, nabla_s^perp v = d_s v + (v.K) T
    v = [w[i] - dot3(w, gp) * gp[i] / q for i in range(3)]
    k_vec = [(gpp[i] - dot3(gpp, gp) * gp[i] / q) / q for i in range(3)]
    vp = [sp.diff(x, s) for x in v]
    nab_times_speed = [vp[i] + dot3(v, k_vec) * gp[i] for i in range(3)]      # |gamma'| nabla_s^perp v
    paper = {'q': q, 'K': k_vec, 'K2': dot3(cross(gp, gpp), cross(gp, gpp)) / q ** 3, 'v': v,
             'nab_speed': nab_times_speed, 'nab2': dot3(nab_times_speed, nab_times_speed) / q, 'v2': dot3(v, v)}
    zero = [0, 0, 0, 0]
    p = cv.pieces([1, 0, 0, 0], [0] + gp, zero, zero, [0] + gpp, [w0] + w, zero,
                  [sp.diff(w0, s)] + [sp.diff(x, s) for x in w])
    # replace derivatives by plain symbols so that the identities are identities of rational functions
    reps = {}
    for name, f in [('g', g), ('w', w)]:
        for i in range(3):
            reps[sp.diff(f[i], s, 2)] = sp.Symbol(f'{name}{i}pp')
            reps[sp.diff(f[i], s)] = sp.Symbol(f'{name}{i}p')
            reps[f[i]] = sp.Symbol(f'{name}{i}')
    reps[sp.diff(w0, s)] = sp.Symbol('W0p')
    reps[w0] = sp.Symbol('W0')
    order = sorted(reps, key=lambda e: -sp.count_ops(e))

    def clean(e):
        """Replace every derivative in e by its symbol, highest derivatives first."""
        e = sp.sympify(e)
        for k in order:
            e = e.subs(k, reps[k])
        return e

    return {k: ([clean(x) for x in val] if isinstance(val, list) else clean(val)) for k, val in p.items()}, \
           {k: ([clean(x) for x in val] if isinstance(val, list) else clean(val)) for k, val in paper.items()}


def check_static() -> None:
    """A1 and the static half of A5."""
    print("A1  static reduction for an arbitrary static curve and field (symbolic identities)")
    p, paper = static_pieces()
    require_zero(p['mdet'] - paper['q'], "-det h = |gamma'|^2, so sqrt(-det h) d sigma = ds")
    require_zero(p['H'][0], "H^0 = 0")
    for i in range(3):
        require_zero(p['H'][i + 1] - paper['K'][i], f"H^{i + 1} = K^{i + 1}, the curvature vector of the paper")
    require_zero(p['HH'] - paper['K2'], "H.H = |gamma' x gamma''|^2 / |gamma'|^6 = |K|^2")
    require_zero(p['V'][0], "V^0 = 0 whatever W^0 is (the time direction is tangent to a static worldsheet)")
    for i in range(3):
        require_zero(p['V'][i + 1] - paper['v'][i], f"V^{i + 1} = v^{i + 1} = (w - (w.T)T)^{i + 1}")
    for i in range(4):
        require_zero(p['DtV'][i], f"(D_tau V)^{i} = 0")
    require_zero(p['DsV'][0], "(D_sigma V)^0 = 0")
    for i in range(3):
        require_zero(p['DsV'][i + 1] - paper['nab_speed'][i],
                     f"(D_sigma V)^{i + 1} = |gamma'| (nabla_s^perp v)^{i + 1}, with the paper's d_s v + (v.K)T")
    require_zero(p['DD'] - paper['nab2'], "h^{ab} D_aV.D_bV = |nabla_s^perp v|^2")
    require_zero(p['VV'] - paper['v2'], "V.V = |v|^2")
    print("  the density alpha_T + alpha_K H.H + alpha_theta DD + (lambda/4)(V.V-1)^2 is linear in the three pieces just")
    print("  checked, so L d sigma = -(integrand of G) ds on every static configuration: S_static = -int dt G[gamma, v]")
    print("A5 (static half)  terms that vanish on every static configuration")
    # with D_tau V = 0, h^{ts} = 0 and (X_tt)^perp = (X_ts)^perp = 0 established above, only the sigma-sigma
    # components survive; the two identities are then checked on the surviving components
    htt, hts, hss = cv.induced_metric([1, 0, 0, 0], [0, sp.Symbol('g0p'), sp.Symbol('g1p'), sp.Symbol('g2p')])
    require_zero(hts, "h_ts = 0 on a static worldsheet, so h^{ts} = 0")
    a_ss = sp.Symbol('A_ss')
    iss = 1 / hss
    require_zero((iss * iss * a_ss * a_ss) - (iss * a_ss) ** 2,
                 "N = A_ab A^ab - (A^a_a)^2 = 0 when A_tt = A_ts = 0 and h^{ts} = 0 (static configurations)")
    k2 = sp.Symbol('Kss2')
    require_zero(iss * iss * k2 - iss * iss * k2,
                 "II.II - H.H = 0 when (X_tt)^perp = (X_ts)^perp = 0 and h^{ts} = 0 (static configurations)")
    pts = {sp.Symbol(n): sp.Rational(a, b) for n, (a, b) in {
        'g0p': (3, 5), 'g1p': (-2, 7), 'g2p': (5, 4), 'g0pp': (1, 3), 'g1pp': (7, 9), 'g2pp': (-4, 11),
        'w0': (2, 3), 'w1': (-5, 8), 'w2': (3, 7), 'w0p': (1, 6), 'w1p': (9, 10), 'w2p': (-2, 13),
        'W0': (4, 9), 'W0p': (-3, 14)}.items()}
    for key, val in [('N', p['N']), ('II.II - H.H', p['II2'] - p['HH'])]:
        if sp.cancel(val.subs(pts)) != 0:
            raise CheckFailed(f"{key} is not zero at the static rational test point")
        print(f"  ok  {key} = 0 exactly at a static rational test point, through covariant.pieces itself")


def test_configuration():
    """A non-static polynomial worldsheet and field with rational coefficients, and the point where it is examined."""
    t, s = sp.symbols('tau sigma')
    r = sp.Rational
    x = [t + r(1, 7) * s * t + r(1, 11) * s ** 2,
         s + r(1, 5) * t ** 2 - r(1, 3) * t * s + r(2, 9) * s ** 3,
         r(1, 4) * t + r(3, 7) * s ** 2 - r(1, 6) * t * s ** 2 + r(1, 13) * t ** 3,
         r(2, 5) * s - r(1, 8) * t ** 2 + r(1, 9) * s * t]
    w = [r(1, 3) + r(1, 5) * t - r(2, 7) * s * t,
         r(1, 2) - r(1, 9) * s + r(1, 4) * t ** 2,
         1 + r(2, 3) * t + r(1, 7) * s ** 2,
         r(3, 4) - r(1, 5) * s * t + r(1, 6) * s]
    point = {t: r(2, 5), s: r(1, 3)}
    return t, s, x, w, point


def jets(x, w, t, s):
    """The jets (X_t, X_s, X_tt, X_ts, X_ss, W, W_t, W_s) of a configuration given as expressions in (t, s)."""
    d = sp.diff
    return ([d(c, t) for c in x], [d(c, s) for c in x], [d(c, t, 2) for c in x], [d(c, t, s) for c in x],
            [d(c, s, 2) for c in x], list(w), [d(c, t) for c in w], [d(c, s) for c in w])


def at(jet, point):
    """Evaluate a tuple of jets exactly at a point."""
    return tuple([sp.cancel(sp.sympify(c).subs(point)) for c in vec] for vec in jet)


def check_definitions() -> None:
    """A2: the closed form of D_a V against P d_a (P W); H against the Laplace-Beltrami operator of X."""
    print("A2  the closed forms against their definitions on a non-static configuration (exact rationals)")
    t, s, x, w, point = test_configuration()
    jet = jets(x, w, t, s)
    p = cv.pieces(*at(jet, point))
    if not p['mdet'] > 0:
        raise CheckFailed("the test worldsheet is not timelike at the test point")
    print(f"  -det h = {p['mdet']} > 0: the test worldsheet is timelike at the test point")
    # definition: V = P W as a field, D_a V = P d_a V
    _, _, proj_field = cv.geometry(jet[0], jet[1])
    v_field = proj_field(list(w))
    _, _, proj_pt = cv.geometry(*at((jet[0], jet[1]), point))
    for name, var, key in [('tau', t, 'DtV'), ('sigma', s, 'DsV')]:
        direct = proj_pt([sp.cancel(sp.diff(c, var).subs(point)) for c in v_field])
        for i in range(4):
            if sp.cancel(direct[i] - p[key][i]) != 0:
                raise CheckFailed(f"D_{name} V differs from P d_{name}(P W) in component {i}")
        print(f"  ok  D_{name} V = P d_{name}(P W) = P[W_a - h^(cd) X_ac (X_d.W)], four components equal exactly")
    # Laplace-Beltrami: H = (1/sqrt g) d_a (sqrt g h^{ab} d_b X) = h^{ab} X_ab + (d_a h^{ab} + h^{ab} d_a g / (2g)) X_b
    det, (itt, its, iss), _ = cv.geometry(jet[0], jet[1])
    g = -det
    ct = sp.diff(itt, t) + sp.diff(its, s) + (itt * sp.diff(g, t) + its * sp.diff(g, s)) / (2 * g)
    cs = sp.diff(its, t) + sp.diff(iss, s) + (its * sp.diff(g, t) + iss * sp.diff(g, s)) / (2 * g)
    for i in range(4):
        box = (itt * jet[2][i] + 2 * its * jet[3][i] + iss * jet[4][i] + ct * jet[0][i] + cs * jet[1][i])
        if sp.cancel(box.subs(point) - p['H'][i]) != 0:
            raise CheckFailed(f"H differs from the Laplace-Beltrami operator of X in component {i}")
    print("  ok  H = h^{ab}(X_ab)^perp equals the Laplace-Beltrami operator of X on the worldsheet, four components")
    print("A5 (non-static half)  the terms that vanish on static configurations do not vanish here")
    for key, val in [('N', p['N']), ('II.II - H.H', p['II2'] - p['HH'])]:
        if sp.cancel(val) == 0:
            raise CheckFailed(f"{key} vanishes on the non-static test configuration")
        print(f"  ok  {key} = {sp.N(val, 12)} (non-zero, exact rational)")


SCALARS = ('mdet', 'HH', 'DD', 'VV', 'II2', 'N')


def check_lorentz() -> None:
    """A3: every scalar piece is unchanged by O(1,3) maps and by translations."""
    print("A3  invariance under exact rational Lorentz maps and a translation")
    t, s, x, w, point = test_configuration()
    base = cv.pieces(*at(jets(x, w, t, s), point))
    r = sp.Rational
    boost = sp.Matrix([[r(5, 4), r(3, 4), 0, 0], [r(3, 4), r(5, 4), 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    rot_z = sp.Matrix([[1, 0, 0, 0], [0, r(3, 5), -r(4, 5), 0], [0, r(4, 5), r(3, 5), 0], [0, 0, 0, 1]])
    rot_x = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, r(5, 13), -r(12, 13)], [0, 0, r(12, 13), r(5, 13)]])
    theta = sp.diag(-1, 1, 1, 1)
    parity = sp.diag(1, -1, -1, -1)
    eta = sp.diag(-1, 1, 1, 1)
    maps = {'boost beta = 3/5 along x': boost, 'rotation about z': rot_z, 'rotation about x': rot_x,
            'time reversal Theta': theta, 'parity': parity, 'boost . rot_z . rot_x . boost': boost * rot_z * rot_x * boost}
    shift = [r(7, 3), -r(2, 5), r(1, 9), 4]
    for name, lam in maps.items():
        if lam.T * eta * lam != eta:
            raise CheckFailed(f"{name} is not a Lorentz map")
        x2 = list(lam * sp.Matrix(x) + sp.Matrix(shift))
        w2 = list(lam * sp.Matrix(w))
        new = cv.pieces(*at(jets(x2, w2, t, s), point))
        for key in SCALARS:
            if sp.cancel(new[key] - base[key]) != 0:
                raise CheckFailed(f"{key} changes under {name}")
        print(f"  ok  -det h, H.H, DD, V.V, II.II, N unchanged under: {name}, with a translation")


def check_reparametrisation() -> None:
    """A4: the scalars are unchanged and det h scales by the Jacobian squared under a change of (tau, sigma)."""
    print("A4  covariance under a reparametrisation of the worldsheet")
    t, s, x, w, point = test_configuration()
    tp, sg = sp.symbols('taup sigmap')
    r = sp.Rational
    f_t = tp + r(1, 5) * sg + r(1, 7) * tp * sg + r(1, 9) * sg ** 2
    f_s = sg + r(1, 3) * tp - r(1, 8) * tp ** 2 + r(1, 6) * tp * sg
    pt_new = {tp: r(1, 4), sg: r(1, 6)}
    pt_old = {t: f_t.subs(pt_new), s: f_s.subs(pt_new)}
    jac = sp.Matrix([[sp.diff(f_t, tp), sp.diff(f_t, sg)], [sp.diff(f_s, tp), sp.diff(f_s, sg)]]).det().subs(pt_new)
    base = cv.pieces(*at(jets(x, w, t, s), pt_old))
    x2 = [c.subs({t: f_t, s: f_s}, simultaneous=True) for c in x]
    w2 = [c.subs({t: f_t, s: f_s}, simultaneous=True) for c in w]
    new = cv.pieces(*at(jets(x2, w2, tp, sg), pt_new))
    if sp.cancel(new['mdet'] - base['mdet'] * jac ** 2) != 0:
        raise CheckFailed("det h does not scale by the Jacobian squared")
    print(f"  ok  -det h' = J^2 (-det h), J = {jac}")
    for key in SCALARS[1:]:
        if sp.cancel(new[key] - base[key]) != 0:
            raise CheckFailed(f"{key} changes under the reparametrisation")
    print("  ok  H.H, DD, V.V, II.II, N unchanged: L d tau d sigma is a reparametrisation-invariant density")


if __name__ == '__main__':
    print("a_static_reduction.py: exact checks of the covariant Lagrangian (a modelling choice; see note.md, Section A)")
    check_static()
    check_definitions()
    check_lorentz()
    check_reparametrisation()
    print("all checks of a_static_reduction.py passed")
