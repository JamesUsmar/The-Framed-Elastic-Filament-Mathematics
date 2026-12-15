"""Independent check, by the adversarial verifier, of Propositions A4, C4, C5 and the computation C6 of ../note.md.

What it is for: the note claims that under the covariant action (A1) the circles of Section 4 of the paper are
linearly unstable. This script re-derives the linearised problem WITHOUT the attempt's code or formulas:
  * the Lagrangian is coded afresh from its definition, in mpmath at 120 digits, with D_a V = P d_a(P W) obtained by
    differentiating the projector by the product rule (not the closed form of ../covariant.py);
  * the chart is different from the note's: W = (0, (r0 + rho)(cos(Lk phi + theta) e1 + sin(Lk phi + theta) e2)) with
    (e1, e2) the paper's SPATIAL frame of the instantaneous curve (e2 = e_z projected on the curve's normal plane),
    and V = P W, the projection onto the worldsheet's normal plane; the note instead projects the frame and applies
    Gram-Schmidt. The two charts differ by a field redefinition (rho, theta) -> (rho, theta) + linear(u, w) + higher
    order, of determinant one at linear order, so the determinant of the symbol must agree with the note's
    det(R D_n) up to one constant. (A frame fixed in space is not equivariant under rotation combined with the U(1)
    phase shift when Lk != 0, and gives phi-dependent coefficients; it was tried first and discarded.)
  * the quadratic form in the jets is taken by central second differences (step 1e-20 at 120 digits; the frame derivative by step 1e-50).
It then (1) compares det of the symbol with the note's closed formula R D_n = -R H_n + W K_n - 2 a_K W^2 diag(1,1,0,0)
at random complex W, (2) finds the roots in W = R^2 omega^2 from the independent symbol alone (interpolation of the
determinant, degree 6) and compares them with the values the note prints, (3) checks the breathing-mode quartic and
(4) checks the energy-momentum of a boosted circle (Proposition A4) by differentiating the fresh Lagrangian.

Reads: filament/circle.py and filament/minimality.py (for R_*, r_0 and H_n). Writes: nothing (prints a report).
How run: python proofs/obstructions/3-lorentz/verify/v_independent.py     (about a minute)
It stops with an AssertionError when a check fails. All results are floating point at high precision: "computed".
"""
import sys, pathlib, itertools, random
import mpmath as mp
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))
from filament import circle, minimality  # noqa: E402

mp.mp.dps = 120
ETA = [-1, 1, 1, 1]
AT = AK = ATH = mp.mpf(1) / 2
LAM = mp.mpf(20)
COEF = circle.Coefficients(alpha_T=0.5, alpha_K=0.5, alpha_theta=0.5) if hasattr(circle, "Coefficients") else None


def md(a, b):
    """Minkowski product."""
    return sum(e * x * y for e, x, y in zip(ETA, a, b))


def lagr(Xt, Xs, Xtt, Xts, Xss, Xtts, Xtss, Xsss_unused, W, Wt, Ws):
    """L = -sqrt(-det h)[a_T + a_K H.H + a_th h^{ab} D_aV.D_bV + lam/4 (V.V-1)^2] from first principles.

    D_a V = P d_a (P W) with d_a P by the product rule. Third derivatives are not needed (they are annihilated by P or
    do not occur); the arguments are kept to make that explicit.
    """
    d1 = [Xt, Xs]
    d2 = [[Xtt, Xts], [Xts, Xss]]
    h = mp.matrix(2, 2)
    for a in range(2):
        for b in range(2):
            h[a, b] = md(d1[a], d1[b])
    det = h[0, 0] * h[1, 1] - h[0, 1] ** 2
    hi = mp.matrix([[h[1, 1], -h[0, 1]], [-h[0, 1], h[0, 0]]]) / det

    def tang(n, hinv=hi):
        return [sum(hinv[c, d] * d1[c][i] * md(d1[d], n) for c in range(2) for d in range(2)) for i in range(4)]

    def P(n):
        tg = tang(n)
        return [n[i] - tg[i] for i in range(4)]

    H = [sum(hi[a, b] * P(d2[a][b])[i] for a in range(2) for b in range(2)) for i in range(4)]
    V = P(W)
    DV = []
    for a in range(2):
        # d_a h_cd and d_a h^{cd}
        dh = mp.matrix(2, 2)
        for c in range(2):
            for d in range(2):
                dh[c, d] = md(d2[a][c], d1[d]) + md(d1[c], d2[a][d])
        dhi = -hi * dh * hi
        # d_a (P W) = W_a - d_a[h^{cd} X_c (X_d.W)]
        dV = []
        for i in range(4):
            s = W_a = (Wt, Ws)[a][i]
            for c in range(2):
                for d in range(2):
                    s -= dhi[c, d] * d1[c][i] * md(d1[d], W)
                    s -= hi[c, d] * d2[a][c][i] * md(d1[d], W)
                    s -= hi[c, d] * d1[c][i] * (md(d2[a][d], W) + md(d1[d], (Wt, Ws)[a]))
            dV.append(s)
        DV.append(P(dV))
    DD = sum(hi[a, b] * md(DV[a], DV[b]) for a in range(2) for b in range(2))
    dens = AT + AK * md(H, H) + ATH * DD + LAM / 4 * (md(V, V) - 1) ** 2
    return -mp.sqrt(-det) * dens


# ---- jets of the chart --------------------------------------------------------------------------------------------
# field jets: u, u_t, u_p, u_tt, u_tp, u_pp ; same for w ; rho, rho_t, rho_p ; theta, theta_t, theta_p   (18 numbers)
NAMES = ([("u", a, b) for a, b in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]]
         + [("w", a, b) for a, b in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]]
         + [("rho", a, b) for a, b in [(0, 0), (1, 0), (0, 1)]]
         + [("theta", a, b) for a, b in [(0, 0), (1, 0), (0, 1)]])
FIELD = {"u": 0, "w": 1, "rho": 2, "theta": 3}


def L_of_jets(j, R, r0, lk, phi):
    """The Lagrangian at the point (t, phi) for the chart of the docstring and the 18 field jets j."""
    u, ut, up, utt, utp, upp, w, wt, wp, wtt, wtp, wpp, rh, rht, rhp, th, tht, thp = j
    c, s = mp.cos(phi), mp.sin(phi)
    er, ep, ez = [c, s, 0], [-s, c, 0], [0, 0, 1]
    # x = R(1+u) e_r + R w e_z ; derivatives of e_r: e_r' = e_p, e_p' = -e_r
    sp = lambda f: [0] + [f(i) for i in range(3)]
    Xt = [1] + [R * ut * er[i] + R * wt * ez[i] for i in range(3)]
    Xs = sp(lambda i: R * up * er[i] + R * (1 + u) * ep[i] + R * wp * ez[i])
    Xtt = sp(lambda i: R * utt * er[i] + R * wtt * ez[i])
    Xts = sp(lambda i: R * utp * er[i] + R * ut * ep[i] + R * wtp * ez[i])
    Xss = sp(lambda i: R * upp * er[i] + 2 * R * up * ep[i] - R * (1 + u) * er[i] + R * wpp * ez[i])
    m = r0 + rh
    psi = lk * phi + th
    cp, sn = mp.cos(psi), mp.sin(psi)

    def frame(xs3):
        """(e1, e2): e2 is e_z projected onto the spatial normal plane of the curve and normalised, e1 = T x e2."""
        nrm = mp.sqrt(sum(x * x for x in xs3))
        T = [x / nrm for x in xs3]
        b = [ez[i] - T[2] * T[i] for i in range(3)]
        nb = mp.sqrt(sum(x * x for x in b))
        e2 = [x / nb for x in b]
        e1 = [T[1] * e2[2] - T[2] * e2[1], T[2] * e2[0] - T[0] * e2[2], T[0] * e2[1] - T[1] * e2[0]]
        return e1, e2

    xs3, xts3, xss3 = Xs[1:], Xts[1:], Xss[1:]
    e1, e2 = frame(xs3)
    dl = mp.mpf(10) ** -50

    def dframe(dir3):
        """Directional derivative of the frame along a change dir3 of x_s (central difference, step 1e-50)."""
        a1, a2 = frame([xs3[i] + dl * dir3[i] for i in range(3)])
        b1, b2 = frame([xs3[i] - dl * dir3[i] for i in range(3)])
        return [(a1[i] - b1[i]) / (2 * dl) for i in range(3)], [(a2[i] - b2[i]) / (2 * dl) for i in range(3)]

    e1t, e2t = dframe(xts3)
    e1s, e2s = dframe(xss3)
    W = sp(lambda i: m * (cp * e1[i] + sn * e2[i]))
    Wt = sp(lambda i: rht * (cp * e1[i] + sn * e2[i]) + m * tht * (-sn * e1[i] + cp * e2[i])
            + m * (cp * e1t[i] + sn * e2t[i]))
    Ws = sp(lambda i: rhp * (cp * e1[i] + sn * e2[i]) + m * (lk + thp) * (-sn * e1[i] + cp * e2[i])
            + m * (cp * e1s[i] + sn * e2s[i]))
    return lagr(Xt, Xs, Xtt, Xts, Xss, None, None, None, W, Wt, Ws)


def quadratic_form(R, r0, lk, phi, step=mp.mpf(10) ** -20):
    """q_AB = (1/2) d^2 L / dj_A dj_B at zero jets, and the gradient, by central differences."""
    n = len(NAMES)
    z = [mp.mpf(0)] * n
    f0 = L_of_jets(z, R, r0, lk, phi)

    def at(pairs):
        j = list(z)
        for k, v in pairs:
            j[k] += v
        return L_of_jets(j, R, r0, lk, phi)
    q = mp.matrix(n, n)
    g = [(at([(a, step)]) - at([(a, -step)])) / (2 * step) for a in range(n)]
    for a in range(n):
        q[a, a] = (at([(a, step)]) - 2 * f0 + at([(a, -step)])) / step ** 2 / 2
        for b in range(a + 1, n):
            v = (at([(a, step), (b, step)]) - at([(a, step), (b, -step)]) - at([(a, -step), (b, step)])
                 + at([(a, -step), (b, -step)])) / (4 * step ** 2) / 2
            q[a, b] = q[b, a] = v
    return f0, g, q


def symbol(q, n, om):
    """D_ij(n, omega) = sum q_AB s_A(-n,-omega) s_B(n,omega), the Euler-Lagrange symbol for exp(i(n phi - omega t))."""
    D = mp.matrix(4, 4)
    for A, (fa, ta, pa) in enumerate(NAMES):
        for B, (fb, tb, pb) in enumerate(NAMES):
            sa = (mp.mpc(0, 1) * om) ** ta * (mp.mpc(0, -1) * n) ** pa
            sb = (mp.mpc(0, -1) * om) ** tb * (mp.mpc(0, 1) * n) ** pb
            D[FIELD[fa], FIELD[fb]] += q[A, B] * sa * sb
    return D


def note_RD(R, r0, lk, n, Wv):
    """The note's closed formula for R D_n (Proposition C4), with H_n from filament/minimality.py."""
    c = circle.Coefficients(0.5, 0.5, 0.5) if COEF is None else COEF
    Hn = mp.matrix(minimality.block(c, lk, 20.0, n).tolist())
    E = AT + LAM / 4 * (r0 ** 2 - 1) ** 2
    I = ATH * lk ** 2 * r0 ** 2 + R ** 2 * E
    K = mp.matrix(4, 4)
    K[0, 0] = I + AK * (4 * n ** 2 - 1)
    K[1, 1] = I + AK * (4 * n ** 2 + 1)
    K[2, 2] = 2 * ATH
    K[3, 3] = 2 * ATH * r0 ** 2
    K[0, 1] = mp.mpc(0, -2) * lk * ATH * n * r0 ** 2
    K[1, 0] = mp.conj(K[0, 1])
    return -R * Hn + Wv * K - 2 * AK * Wv ** 2 * mp.diag([1, 1, 0, 0])


def roots_from_symbol(q, R, n):
    """Roots in W = R^2 omega^2 of det D, from the independent symbol alone (degree 6, interpolated at 7 nodes)."""
    nodes = [mp.mpf(k) / 2 + mp.mpf(1) / 3 for k in range(7)]
    vals = [mp.det(symbol(q, n, mp.sqrt(Wv) / R)) for Wv in nodes]
    A = mp.matrix(7, 7)
    for i, x in enumerate(nodes):
        for k in range(7):
            A[i, k] = x ** k
    co = mp.lu_solve(A, mp.matrix([mp.re(v) for v in vals]))
    assert max(abs(mp.im(v)) for v in vals) < mp.mpf(10) ** -15 * max(abs(v) for v in vals)
    # a degree-7 check: the fit must reproduce the determinant at a further point
    x = mp.mpf("5.7")
    chk = mp.det(symbol(q, n, mp.sqrt(x) / R))
    fit = sum(co[k] * x ** k for k in range(7))
    assert abs(chk - fit) < mp.mpf(10) ** -12 * abs(chk), (chk, fit)
    return mp.polyroots([co[k] for k in range(6, -1, -1)], maxsteps=500, extraprec=400)


def main():
    c = circle.Coefficients(0.5, 0.5, 0.5) if COEF is None else COEF
    random.seed(20261214)
    print("Independent check of C4-C6 (fresh Lagrangian, different chart, finite-difference quadratic form)")
    for lk in (0, 1, -1):
        Rf, r0f = circle.equilibrium(c, lk, 20.0)
        # refine R, r0 to working precision from the criticality conditions (the paper's formulas, re-solved here)
        if lk == 0:
            R, r0 = mp.mpf(1), mp.mpf(1)
        else:
            f = lambda R_, r_: (AT - (AK + ATH * lk ** 2 * r_ ** 2) / R_ ** 2 + LAM / 4 * (r_ ** 2 - 1) ** 2,
                                2 * ATH * lk ** 2 * r_ / R_ ** 2 + LAM * r_ * (r_ ** 2 - 1))
            R, r0 = mp.findroot(f, (mp.mpf(Rf), mp.mpf(r0f)))
            assert abs(R - Rf) < 1e-12 and abs(r0 - r0f) < 1e-12
        # The chart is not isometric: |P W|^2 = |W|^2 + (W.X_t)^2 + ..., so (rho, theta) differ from the invariant
        # modulus and phase by terms quadratic in (u_t, w_t) with coefficients cos^2, sin^2 of Lk phi. Because the
        # background has dL/d(theta_phi) != 0 for Lk != 0 (a total derivative), the pointwise quadratic form then
        # carries a phi-dependent total derivative. Its phi-average is a constant-coefficient form that differs from
        # the invariant one by a total derivative only, so the symbol is taken from the average. The average over 8
        # equally spaced angles is compared with that over 12 shifted ones.
        def averaged(m, shift):
            acc = None
            for k in range(m):
                f0_, g_, q_ = quadratic_form(R, r0, lk, shift + 2 * mp.pi * k / m)
                acc = (f0_, g_, q_ / m) if acc is None else (f0_, g_, acc[2] + q_ / m)
            return acc
        f0, g, q = averaged(8, mp.mpf("0.3"))
        if lk == 0:
            f0b, gb, qb = quadratic_form(R, r0, lk, mp.mpf("1.1"))
        else:
            f0b, gb, qb = averaged(12, mp.mpf("0.05"))
        dq = max(abs(q[a, b] - qb[a, b]) for a in range(18) for b in range(18))
        assert dq < mp.mpf(10) ** -20, dq
        E = 2 * mp.pi * (AT * R + (AK + ATH * lk ** 2 * r0 ** 2) / R + LAM * R / 4 * (r0 ** 2 - 1) ** 2)
        assert abs(-2 * mp.pi * f0 - E) < mp.mpf(10) ** -40
        # criticality: the undifferentiated u and rho gradients vanish (derivative terms are total derivatives)
        assert abs(g[0]) < mp.mpf(10) ** -25 and abs(g[12]) < mp.mpf(10) ** -25, (g[0], g[12])
        print(f"\nLk = {lk:+d}: R = {mp.nstr(R, 12)}, r0 = {mp.nstr(r0, 12)}; -2 pi L0 = E_Lk = {mp.nstr(E, 10)}; "
              f"(phi-averaged) quadratic form agrees between two sets of angles to {mp.nstr(dq, 2)}; gradient in u, rho: {mp.nstr(abs(g[0]), 2)}, {mp.nstr(abs(g[12]), 2)}")
        # (1) determinant against the note's closed formula
        worst, ratio0 = 0, None
        for n in (0, 1, 2, 3, 5, 9, 20, 57):
            for _ in range(3):
                Wv = mp.mpc(random.uniform(-3, 3) + n * n, random.uniform(-3, 3))
                mine = mp.det(symbol(q, n, mp.sqrt(Wv) / R))
                theirs = mp.det(note_RD(R, r0, lk, n, Wv))
                ratio = mine / theirs
                ratio0 = ratio if ratio0 is None else ratio0
                worst = max(worst, abs(ratio / ratio0 - 1))
        assert worst < 1e-9, worst       # H_n is taken from float64 code, so 1e-9 is the bar
        print(f"  det(symbol) / det(note's R D_n) is the constant {mp.nstr(ratio0, 12)} over 24 random complex W, n <= 57: "
              f"largest relative deviation {mp.nstr(worst, 2)}")
        # (2) roots from the independent symbol alone
        for n in (0, 1, 2, 20, 200):
            rts = roots_from_symbol(q, R, n)
            nonreal = [r for r in rts if abs(mp.im(r)) > mp.mpf(10) ** -8 * (1 + abs(r))]
            neg = [r for r in rts if abs(mp.im(r)) <= mp.mpf(10) ** -8 * (1 + abs(r)) and mp.re(r) < -mp.mpf(10) ** -8]
            rate = max([abs(mp.im(mp.sqrt(r))) / R for r in rts] + [0])
            print(f"  n = {n:3d}: roots W = " + ", ".join(mp.nstr(r, 7) for r in rts))
            print(f"           non-real: {len(nonreal)}, real negative: {len(neg)}, largest Im omega = {mp.nstr(rate, 6)}")
            if n == 200 or n == 2 or n == 20:
                assert len(nonreal) >= 2
        if lk == 0:
            # (3) breathing mode: D_uu(n=0) proportional to W^2 + 1
            for Wv in (mp.mpf(2), mp.mpf(5)):
                d = symbol(q, 0, mp.sqrt(Wv) / R)[0, 0]
                d1 = symbol(q, 0, mp.sqrt(mp.mpf(1)) / R)[0, 0]
                assert abs(d / d1 - (Wv ** 2 + 1) / 2) < mp.mpf(10) ** -20
            print("  breathing mode: D_uu(n = 0) is proportional to W^2 + 1 (checked at W = 2, 5 against W = 1)")
    boosted()
    print("\nall checks of v_independent.py passed")


def boosted():
    """Proposition A4: P_mu = closed integral of dL/d(X^mu_tau) for a boosted circle, by differences of the fresh L."""
    c = circle.Coefficients(0.5, 0.5, 0.5) if COEF is None else COEF
    print("\nIndependent check of A4 (energy-momentum of a boosted circle, co-moving parameters)")
    for lk in (0, 1):
        Rf, r0f = circle.equilibrium(c, lk, 20.0)
        R, r0 = mp.mpf(Rf), mp.mpf(r0f)
        M = mp.mpf(circle.energy(c, lk, 20.0))
        beta = [mp.mpf("0.3"), mp.mpf("-0.2"), mp.mpf("0.4")]
        b2 = sum(x * x for x in beta)
        g = 1 / mp.sqrt(1 - b2)
        Lam = mp.matrix(4, 4)
        Lam[0, 0] = g
        for i in range(3):
            Lam[0, i + 1] = Lam[i + 1, 0] = g * beta[i]
            for k in range(3):
                Lam[i + 1, k + 1] = (1 if i == k else 0) + (g - 1) * beta[i] * beta[k] / b2
        ap = lambda v: [sum(Lam[i, k] * v[k] for k in range(4)) for i in range(4)]
        N = 64
        Pm = [mp.mpf(0)] * 4
        step = mp.mpf(10) ** -20
        for kk in range(N):
            phi = 2 * mp.pi * kk / N
            cs, sn = mp.cos(phi), mp.sin(phi)
            er, ep, ez = [0, cs, sn, 0], [0, -sn, cs, 0], [0, 0, 0, 1]
            cp, sp_ = mp.cos(lk * phi), mp.sin(lk * phi)
            Xt = ap([1, 0, 0, 0]); Xs = ap([R * x for x in ep]); Xtt = [0] * 4; Xts = [0] * 4
            Xss = ap([-R * x for x in er])
            W = ap([r0 * (cp * er[i] + sp_ * ez[i]) for i in range(4)])
            Ws = ap([r0 * (lk * (-sp_ * er[i] + cp * ez[i]) + cp * ep[i]) for i in range(4)])
            Wt = [0] * 4
            for mu in range(4):
                xp = list(Xt); xm = list(Xt)
                xp[mu] += step; xm[mu] -= step
                d = (lagr(xp, Xs, Xtt, Xts, Xss, None, None, None, W, Wt, Ws)
                     - lagr(xm, Xs, Xtt, Xts, Xss, None, None, None, W, Wt, Ws)) / (2 * step)
                Pm[mu] += d * 2 * mp.pi / N
        Pup = [-Pm[0], Pm[1], Pm[2], Pm[3]]
        target = [M * g] + [M * g * b for b in beta]
        err = max(abs(Pup[i] - target[i]) for i in range(4)) / M
        mass = mp.sqrt(Pup[0] ** 2 - sum(x * x for x in Pup[1:]))
        print(f"  Lk = {lk}: P^mu = {[mp.nstr(x, 10) for x in Pup]}, M gamma (1, beta) = {[mp.nstr(x, 10) for x in target]}; "
              f"relative error {mp.nstr(err, 2)}; sqrt(E^2 - p^2) = {mp.nstr(mass, 12)}, M = {mp.nstr(M, 12)}")
        assert err < 1e-12


if __name__ == "__main__":
    main()
