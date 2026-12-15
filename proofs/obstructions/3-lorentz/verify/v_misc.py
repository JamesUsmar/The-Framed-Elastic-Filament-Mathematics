"""Further independent checks of ../note.md by the adversarial verifier: A1-A2, B1 (table), C3 and C5.

What it is for:
  (a) Proposition C5 for coefficients OTHER than the paper's (Lk = 0; alpha_T = 0.7, alpha_K = 0.3, alpha_theta = 1.1,
      lambda = 5): the determinant of the independent symbol of v_independent.py against the claimed factorisation
      [W^2 - 2 n^2 W + (n^2-1)^2] * [alpha_theta (W - n^2) - lambda R^2] * cubic(W - n^2);
  (b) Proposition A2 (static reduction) on random static jets, against the density of F_C at alpha_ex = 0 coded
      directly from Section 2 of the paper;
  (c) Lemma A1(3): invariance of the fresh Lagrangian under a random boost composed with a rotation, on random
      non-static jets;
  (d) the table of Part B: the Moebius energy of the ellipse with axes sqrt(1 - beta^2) and 1, by an independent
      quadrature (arc-length parametrisation by cumulative trapezoid, staggered midpoint grid);
  (e) Proposition C3, the step the verifier added: the straight-filament symbol of (A1) is alpha_T x/2 - alpha_K x^2,
      with no coupling of y to (rho, theta), by finite differences of the fresh Lagrangian.
Reads: v_independent.py beside it; filament/circle.py through it. Writes: nothing (prints a report).
How run: python proofs/obstructions/3-lorentz/verify/v_misc.py        (about half a minute)
It stops with an AssertionError when a check fails. Everything here is floating point: "computed".
"""
import pathlib, sys, random
import mpmath as mp
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import v_independent as vi  # noqa: E402

mp.mp.dps = 120
random.seed(7)


def check_c5_other_coefficients():
    at, ak, ath, lam = mp.mpf("0.7"), mp.mpf("0.3"), mp.mpf("1.1"), mp.mpf(5)
    vi.AT, vi.AK, vi.ATH, vi.LAM = at, ak, ath, lam
    R = mp.sqrt(ak / at)
    f0, g, q = vi.quadratic_form(R, mp.mpf(1), 0, mp.mpf("0.3"))
    assert abs(g[0]) < mp.mpf(10) ** -30 and abs(g[12]) < mp.mpf(10) ** -30
    ratio0, worst = None, 0
    for n in (0, 1, 2, 3, 7, 31):
        for _ in range(3):
            W = mp.mpc(random.uniform(-2, 2) + n * n, random.uniform(-2, 2))
            z = W - n * n
            claim = ((W ** 2 - 2 * n ** 2 * W + (n ** 2 - 1) ** 2) * (ath * z - lam * R ** 2)
                     * (ak * z ** 3 - ak * z ** 2 - (2 * ak - ath) * n ** 2 * z + ath * n ** 4))
            mine = mp.det(vi.symbol(q, n, mp.sqrt(W) / R))
            r = mine / claim
            ratio0 = r if ratio0 is None else ratio0
            worst = max(worst, abs(r / ratio0 - 1))
    assert worst < mp.mpf(10) ** -25, worst
    P = lambda n: 27 * ak * ath ** 2 * n ** 4 + (-32 * ak ** 3 + 12 * ak ** 2 * ath - 6 * ak * ath ** 2 + 4 * ath ** 3) * n ** 2 - 4 * ak ** 3 - ak * ath ** 2
    print(f"(a) C5 at alpha_T, alpha_K, alpha_theta, lambda = 0.7, 0.3, 1.1, 5 (Lk = 0, R = {mp.nstr(R, 8)}): det of the independent symbol is a "
          f"constant ({mp.nstr(mp.re(ratio0), 8)}) times the claimed factorisation over 18 random complex W, n <= 31; deviation {mp.nstr(worst, 2)}")
    for n in (1, 2, 5):
        rts = mp.polyroots([ak, -ak, -(2 * ak - ath) * n ** 2, ath * n ** 4])
        nonreal = sum(1 for r in rts if abs(mp.im(r)) > mp.mpf(10) ** -20)
        print(f"    n = {n}: P(n) = {mp.nstr(P(n), 6)}; non-real roots of the cubic: {nonreal}")
        assert (nonreal == 2) == (P(n) > 0)
    vi.AT = vi.AK = vi.ATH = mp.mpf(1) / 2
    vi.LAM = mp.mpf(20)


def rnd3():
    return [mp.mpf(random.uniform(-1, 1)) for _ in range(3)]


def dot3(a, b):
    return sum(x * y for x, y in zip(a, b))


def check_static_reduction():
    worst = 0
    for _ in range(5):
        g1, g2, w, w1 = rnd3(), rnd3(), rnd3(), rnd3()
        g1 = [x + (2 if i == 0 else 0) for i, x in enumerate(g1)]
        W0, W01 = mp.mpf(random.uniform(-1, 1)), mp.mpf(random.uniform(-1, 1))
        L = vi.lagr([1, 0, 0, 0], [0] + g1, [0] * 4, [0] * 4, [0] + g2, None, None, None, [W0] + w, [0] * 4, [W01] + w1)
        sp_ = mp.sqrt(dot3(g1, g1))
        T = [x / sp_ for x in g1]
        Tp = [(g2[i] - dot3(g2, T) * T[i]) / sp_ for i in range(3)]          # dT/d sigma
        K = [x / sp_ for x in Tp]                                             # dT/ds
        v = [w[i] - dot3(w, T) * T[i] for i in range(3)]
        vp = [w1[i] - dot3(w1, T) * T[i] - dot3(w, Tp) * T[i] - dot3(w, T) * Tp[i] for i in range(3)]
        vs = [x / sp_ for x in vp]
        nab = [vs[i] + dot3(v, K) * T[i] for i in range(3)]
        dens = vi.AT + vi.AK * dot3(K, K) + vi.ATH * dot3(nab, nab) + vi.LAM / 4 * (dot3(v, v) - 1) ** 2
        worst = max(worst, abs(L + sp_ * dens) / abs(L))
    assert worst < mp.mpf(10) ** -80, worst
    print(f"(b) A2: L(static jets) = -|gamma'| x (density of F_C at alpha_ex = 0, coded from Section 2) on 5 random static jets, "
          f"any W^0: relative difference {mp.nstr(worst, 2)}")


def check_lorentz():
    b = [mp.mpf("0.31"), mp.mpf("-0.42"), mp.mpf("0.27")]
    b2 = dot3(b, b)
    g = 1 / mp.sqrt(1 - b2)
    Lam = mp.matrix(4, 4)
    Lam[0, 0] = g
    for i in range(3):
        Lam[0, i + 1] = Lam[i + 1, 0] = g * b[i]
        for k in range(3):
            Lam[i + 1, k + 1] = (1 if i == k else 0) + (g - 1) * b[i] * b[k] / b2
    th = mp.mpf("0.9")
    Rot = mp.eye(4)
    Rot[1, 1], Rot[1, 2], Rot[2, 1], Rot[2, 2] = mp.cos(th), -mp.sin(th), mp.sin(th), mp.cos(th)
    M = Lam * Rot
    ap = lambda v: [sum(M[i, k] * v[k] for k in range(4)) for i in range(4)]
    worst = 0
    for _ in range(4):
        r4 = lambda s=1: [mp.mpf(random.uniform(-1, 1)) * s for _ in range(4)]
        Xt = [mp.mpf(1)] + [mp.mpf(random.uniform(-0.3, 0.3)) for _ in range(3)]
        Xs = [mp.mpf(random.uniform(-0.2, 0.2))] + [mp.mpf(1.5), mp.mpf(random.uniform(-0.3, 0.3)), mp.mpf(random.uniform(-0.3, 0.3))]
        js = [Xt, Xs, r4(), r4(), r4()]
        W, Wt, Ws = r4(), r4(), r4()
        L1 = vi.lagr(*js, None, None, None, W, Wt, Ws)
        L2 = vi.lagr(*[ap(x) for x in js], None, None, None, ap(W), ap(Wt), ap(Ws))
        worst = max(worst, abs(L1 - L2) / abs(L1))
    assert worst < mp.mpf(10) ** -80, worst
    print(f"(c) A1(3): the fresh Lagrangian is unchanged by a boost composed with a rotation on 4 random moving jets: {mp.nstr(worst, 2)}")


def moebius_ellipse(a, N=6000):
    """E_M of the ellipse (a cos u, sin u), normalised so that the circle has 4 (O'Hara / Freedman-He-Wang form)."""
    M = 400000
    uu = np.linspace(0, 2 * np.pi, M + 1)
    sp_ = np.sqrt(a * a * np.sin(uu) ** 2 + np.cos(uu) ** 2)
    cum = np.concatenate([[0], np.cumsum((sp_[1:] + sp_[:-1]) / 2 * (uu[1] - uu[0]))])
    Ltot = cum[-1]
    u1 = (np.arange(N) + 0.25) * 2 * np.pi / N
    u2 = (np.arange(N) + 0.75) * 2 * np.pi / N
    s1, s2 = np.interp(u1, uu, cum), np.interp(u2, uu, cum)
    p1 = np.stack([a * np.cos(u1), np.sin(u1)])
    p2 = np.stack([a * np.cos(u2), np.sin(u2)])
    sp1 = np.sqrt(a * a * np.sin(u1) ** 2 + np.cos(u1) ** 2)
    sp2 = np.sqrt(a * a * np.sin(u2) ** 2 + np.cos(u2) ** 2)
    tot = 0.0
    for i in range(N):
        d2 = (p1[0, i] - p2[0]) ** 2 + (p1[1, i] - p2[1]) ** 2
        ds = np.abs(s1[i] - s2)
        ds = np.minimum(ds, Ltot - ds)
        tot += sp1[i] * np.sum((1 / d2 - 1 / ds ** 2) * sp2)
    return tot * (2 * np.pi / N) ** 2


def check_moebius():
    c = moebius_ellipse(1.0)
    print(f"(d) Moebius energy by an independent quadrature: circle {c:.6f} (exact 4)")
    assert abs(c - 4) < 2e-3
    for beta, claimed in ((0.3, 4.010979), (0.6, 4.248648), (0.8, 5.367861)):
        e = moebius_ellipse(np.sqrt(1 - beta ** 2))
        print(f"    beta = {beta}: ellipse {e:.5f}; note {claimed}; 4 sqrt(1 - beta^2) = {4 * np.sqrt(1 - beta ** 2):.5f}")
        assert abs(e - claimed) < 5e-3


def check_straight():
    """Symbol of (A1) about the straight filament X = (t, y1, y2, s), W = (0, (1 + rho)(cos th, sin th, 0))."""
    at, ak, ath, lam = vi.AT, vi.AK, vi.ATH, vi.LAM
    names = [("y1", a, b) for a, b in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]] + \
            [("y2", a, b) for a, b in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]] + \
            [("rho", a, b) for a, b in [(0, 0), (1, 0), (0, 1)]] + [("th", a, b) for a, b in [(0, 0), (1, 0), (0, 1)]]
    fld = {"y1": 0, "y2": 1, "rho": 2, "th": 3}

    def L(j):
        y1t, y1s, y1tt, y1ts, y1ss, y2t, y2s, y2tt, y2ts, y2ss, rh, rht, rhs, th, tht, ths = j
        m, c, s = 1 + rh, mp.cos(th), mp.sin(th)
        return vi.lagr([1, y1t, y2t, 0], [0, y1s, y2s, 1], [0, y1tt, y2tt, 0], [0, y1ts, y2ts, 0], [0, y1ss, y2ss, 0],
                       None, None, None, [0, m * c, m * s, 0], [0, rht * c - m * s * tht, rht * s + m * c * tht, 0],
                       [0, rhs * c - m * s * ths, rhs * s + m * c * ths, 0])
    n = len(names)
    st = mp.mpf(10) ** -20
    z = [mp.mpf(0)] * n

    def at_(pairs):
        j = list(z)
        for k_, v in pairs:
            j[k_] += v
        return L(j)
    f0 = L(z)
    q = mp.matrix(n, n)
    for a in range(n):
        q[a, a] = (at_([(a, st)]) - 2 * f0 + at_([(a, -st)])) / st ** 2 / 2
        for b in range(a + 1, n):
            q[a, b] = q[b, a] = (at_([(a, st), (b, st)]) - at_([(a, st), (b, -st)]) - at_([(a, -st), (b, st)])
                                 + at_([(a, -st), (b, -st)])) / (4 * st ** 2) / 2
    worst = 0
    for _ in range(6):
        k, om = mp.mpf(random.uniform(0.2, 3)), mp.mpf(random.uniform(0.2, 3))
        D = mp.matrix(4, 4)
        for A, (fa, ta, pa) in enumerate(names):
            for B, (fb, tb, pb) in enumerate(names):
                D[fld[fa], fld[fb]] += q[A, B] * (mp.mpc(0, 1) * om) ** ta * (mp.mpc(0, -1) * k) ** pa * (mp.mpc(0, -1) * om) ** tb * (mp.mpc(0, 1) * k) ** pb
        x = om ** 2 - k ** 2
        target = mp.diag([at * x / 2 - ak * x ** 2, at * x / 2 - ak * x ** 2, ath * x - lam, ath * x])
        worst = max(worst, max(abs(D[i, j] - target[i, j]) for i in range(4) for j in range(4)))
    assert worst < mp.mpf(10) ** -25, worst
    print(f"(e) C3: the symbol of (A1) about the straight filament is diag(a_T x/2 - a_K x^2 (twice), a_th x - lam, a_th x), x = omega^2 - k^2, "
          f"with no off-diagonal entry: largest deviation {mp.nstr(worst, 2)} at 6 random (omega, k)")


if __name__ == "__main__":
    check_c5_other_coefficients()
    check_static_reduction()
    check_lorentz()
    check_straight()
    check_moebius()
    print("\nall checks of v_misc.py passed")
