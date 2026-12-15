"""The covariant worldsheet Lagrangian of note.md, Section A, as a function of the jets of the fields.

What it is for: obstruction 3 of Section 6 of the paper (emergent Lorentzian geometry). note.md studies a MODELLING
CHOICE: a Poincare-invariant action in Minkowski space R^{1,3} for a closed-string worldsheet X(tau, sigma) carrying
a section V of its normal bundle,

    S = - int d tau d sigma sqrt(-det h) [ a_T + a_K H.H + a_th h^{ab} D_a V . D_b V + (lam/4)(V.V - 1)^2 ],

with h_ab = d_a X . d_b X the induced metric (signature - +), H = h^{ab} (d_a d_b X)^perp the mean-curvature vector,
V = P W the normal part of an unconstrained four-vector field W, and D_a V = P d_a V the normal-bundle covariant
derivative. P is the projector onto the worldsheet's normal plane, P n = n - h^{cd} X_c (X_d . n). The dot is the
Minkowski product with eta = diag(-1, 1, 1, 1). Nothing here is a consequence of the functional F_C of the paper: the
time coordinate, the Minkowski metric and every term with a time derivative are added structure.

The closed form used for the covariant derivative is D_a V = P [ W_a - h^{cd} X_{ac} (X_d . W) ]; the script
a_static_reduction.py checks it against the definition P d_a (P W) in exact arithmetic.

What it reads: nothing. What it writes: nothing. How it is run: it is imported by the scripts beside it, which put
this directory on the path; it is not run on its own. The functions work on sympy expressions, on exact rationals
and on floating-point or mpmath numbers alike; ``sqrt`` is passed in by the caller.

Nothing is drawn from a cited work.
"""
from __future__ import annotations

ETA = (-1, 1, 1, 1)


def mdot(a, b):
    """The Minkowski product a.b with eta = diag(-1, 1, 1, 1)."""
    return sum(e * x * y for e, x, y in zip(ETA, a, b))


def induced_metric(xt, xs):
    """h_ab = X_a . X_b as the triple (h_tt, h_ts, h_ss)."""
    return mdot(xt, xt), mdot(xt, xs), mdot(xs, xs)


def geometry(xt, xs):
    """The determinant of h, the inverse metric (h^tt, h^ts, h^ss) and the normal projector P as a function."""
    htt, hts, hss = induced_metric(xt, xs)
    det = htt * hss - hts * hts
    itt, its, iss = hss / det, -hts / det, htt / det

    def proj(n):
        """P n = n - h^{cd} X_c (X_d . n), the part of n normal to the worldsheet."""
        nt, ns = mdot(xt, n), mdot(xs, n)
        ct = itt * nt + its * ns
        cs = its * nt + iss * ns
        return [n[i] - ct * xt[i] - cs * xs[i] for i in range(4)]

    return det, (itt, its, iss), proj


def pieces(xt, xs, xtt, xts, xss, w, wt, ws):
    """The geometric pieces of the Lagrangian: -det h, H.H, h^{ab} D_a V . D_b V, V.V, and II.II, with the vectors.

    Returns a dict with keys 'mdet' (-det h), 'HH', 'DD', 'VV', 'II2' (the square of the whole second fundamental form,
    h^{ac} h^{bd} (P X_ab).(P X_cd)), 'N' (A_ab A^ab - (A^a_a)^2 with A_ab = D_a V . D_b V, which vanishes on static
    configurations), and the vectors 'H', 'V', 'DtV', 'DsV'.
    """
    det, (itt, its, iss), proj = geometry(xt, xs)
    k_tt, k_ts, k_ss = proj(xtt), proj(xts), proj(xss)
    h_vec = [itt * k_tt[i] + 2 * its * k_ts[i] + iss * k_ss[i] for i in range(4)]
    v = proj(w)
    wt_dot, ws_dot = mdot(xt, w), mdot(xs, w)
    ct = itt * wt_dot + its * ws_dot      # h^{cd} (X_d . W) for c = t
    cs = its * wt_dot + iss * ws_dot      # ... for c = s
    dtv = proj([wt[i] - ct * xtt[i] - cs * xts[i] for i in range(4)])
    dsv = proj([ws[i] - ct * xts[i] - cs * xss[i] for i in range(4)])
    a_tt, a_ts, a_ss = mdot(dtv, dtv), mdot(dtv, dsv), mdot(dsv, dsv)
    dd = itt * a_tt + 2 * its * a_ts + iss * a_ss
    inv = {('t', 't'): itt, ('t', 's'): its, ('s', 't'): its, ('s', 's'): iss}
    kk = {('t', 't'): k_tt, ('t', 's'): k_ts, ('s', 't'): k_ts, ('s', 's'): k_ss}
    aa = {('t', 't'): a_tt, ('t', 's'): a_ts, ('s', 't'): a_ts, ('s', 's'): a_ss}
    idx = ('t', 's')
    ii2 = sum(inv[a, c] * inv[b, d] * mdot(kk[a, b], kk[c, d]) for a in idx for b in idx for c in idx for d in idx)
    a_sq = sum(inv[a, c] * inv[b, d] * aa[a, b] * aa[c, d] for a in idx for b in idx for c in idx for d in idx)
    return {'mdet': -det, 'HH': mdot(h_vec, h_vec), 'DD': dd, 'VV': mdot(v, v), 'II2': ii2, 'N': a_sq - dd * dd,
            'H': h_vec, 'V': v, 'DtV': dtv, 'DsV': dsv}


def density(p, a_t, a_k, a_th, lam):
    """The scalar a_T + a_K H.H + a_th h^{ab} D_a V . D_b V + (lam/4)(V.V - 1)^2 from the dict of ``pieces``."""
    return a_t + a_k * p['HH'] + a_th * p['DD'] + lam * (p['VV'] - 1) ** 2 / 4


def lagrangian(xt, xs, xtt, xts, xss, w, wt, ws, a_t, a_k, a_th, lam, sqrt):
    """L = - sqrt(-det h) * density, the Lagrangian density per d tau d sigma."""
    p = pieces(xt, xs, xtt, xts, xss, w, wt, ws)
    return -sqrt(p['mdet']) * density(p, a_t, a_k, a_th, lam)
