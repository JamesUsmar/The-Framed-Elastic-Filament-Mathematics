"""Independent checks of Part A of ../note.md (CHSH bounds, Peres-Mermin, the one-spin model, the cross-term bound).

What it is for: the adversarial verification of obstruction 2; fresh code, not the attempt's bell_ks.py.
  VA1  the pointwise inequality |A(B+B') + A'(B-B')| <= 2 on [-1,1]^4: exact at the 81 points of {-1,0,1}^4, and the
       expression is affine in each variable, so its extremes are at the 16 vertices (checked exactly);
  VA2  Theorem A2 on seeded random models with REAL-valued responses in [-1,1] (the attempt tested +-1 only), in
       exact rationals; and the accounting of the proof, pair by pair: (a,b) 0, (a,b') eps_A, (a',b) eps_B,
       (a',b') eps_A + eps_B. Also a search for tightness: how small can eps_A + eps_B be at a given |S|;
  VA3  sharpness of Theorem A2 by an explicit exact example: S = 2 + 2p with eps_A + eps_B = p, eps_B = 0; so the
       threshold sqrt2 - 1 is on the SUM of the two stations and belongs to the value 2 sqrt 2, not to "exceeding 2";
  VA4  Peres-Mermin with matrices built by hand in numpy integers/complex, and the 512 assignments;
  VA5  the hemisphere model by exact symbolic integration in sympy for psi at angle beta to a;
  VA6  the two-curve Moebius-type cross term against c L1 L2 / d^2 on seeded pairs of separated circles.
Reads: nothing. Writes: standard output. Run: python verify_a.py   (under a minute; numpy, sympy)
Guards: SystemExit on any failure.
"""
import itertools
import sys
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

SEED = 7741


def stop(msg):
    sys.exit("VERIFY FAILED: " + msg)


def chsh(e):
    return e[0][0] + e[0][1] + e[1][0] - e[1][1]


def va1():
    best = 0
    for a, a2, b, b2 in itertools.product([-1, 0, 1], repeat=4):
        best = max(best, abs(a * (b + b2) + a2 * (b - b2)))
    vert = max(abs(a * (b + b2) + a2 * (b - b2)) for a, a2, b, b2 in itertools.product([-1, 1], repeat=4))
    if best != 2 or vert != 2:
        stop("pointwise CHSH expression exceeds 2")
    print("VA1  max over {-1,0,1}^4 and over the 16 vertices of |A(B+B') + A'(B-B')| = 2 (multi-affine, so 2 on the cube)")


def va2():
    rng = np.random.default_rng(SEED)
    least = None
    for trial in range(20000):
        k = int(rng.integers(1, 7))
        wts = [Fr(int(x)) for x in rng.integers(1, 12, size=k)]
        tot = sum(wts)
        scale = [0, 1, 4, 20][trial % 4]

        def val():
            return Fr(int(rng.integers(-20, 21)), 20)

        a_loc = [[val() for _ in range(k)] for _ in range(2)]
        b_loc = [[val() for _ in range(k)] for _ in range(2)]

        def pert(base):
            out = base + Fr(int(rng.integers(-scale, scale + 1)), 20)
            return max(Fr(-1), min(Fr(1), out))

        A = [[[pert(a_loc[x][l]) for l in range(k)] for y in range(2)] for x in range(2)]
        B = [[[pert(b_loc[y][l]) for l in range(k)] for y in range(2)] for x in range(2)]
        E = [[sum(wts[l] * A[x][y][l] * B[x][y][l] for l in range(k)) / tot for y in range(2)] for x in range(2)]
        eps_a = max(sum(wts[l] * abs(A[x][0][l] - A[x][1][l]) for l in range(k)) / tot for x in range(2))
        eps_b = max(sum(wts[l] * abs(B[0][y][l] - B[1][y][l]) for l in range(k)) / tot for y in range(2))
        # the proof's local comparison model
        Et = [[sum(wts[l] * A[x][0][l] * B[0][y][l] for l in range(k)) / tot for y in range(2)] for x in range(2)]
        if abs(chsh(Et)) > 2:
            stop("the local comparison model exceeds 2")
        allowed = [[0, eps_a], [eps_b, eps_a + eps_b]]
        for x in range(2):
            for y in range(2):
                if abs(E[x][y] - Et[x][y]) > allowed[x][y]:
                    stop(f"pair ({x},{y}) breaks the proof's accounting")
        slack = 2 + 2 * (eps_a + eps_b) - abs(chsh(E))
        if slack < 0:
            stop("Theorem A2 violated")
        least = slack if least is None else min(least, slack)
    print(f"VA2  20000 seeded models with rational responses in [-1,1] (seed {SEED}): Theorem A2 and the pair-by-pair "
          f"accounting of its proof hold in all; least slack {least}")


def va3():
    """Sharpness of Theorem A2, and that the threshold is on the SUM eps_A + eps_B and only for the value 2 sqrt 2."""
    # two states of weight 1/2, B local, A depends on the far setting at one own setting in each state
    # state 1: B = (1, 1);  A(a,.) = (1, 1),  A(a',.) = (1, -1)      state 2: B = (1, -1); A(a,.) = (1, -1), A(a',.) = (1, 1)
    A = [[[Fr(1), Fr(1)], [Fr(1), Fr(-1)]], [[Fr(1), Fr(1)], [Fr(-1), Fr(1)]]]      # A[x][y][state]
    B = [[Fr(1), Fr(1)], [Fr(1), Fr(-1)]]                                           # B[y][state]
    wt = [Fr(1, 2), Fr(1, 2)]
    E = [[sum(wt[l] * A[x][y][l] * B[y][l] for l in range(2)) for y in range(2)] for x in range(2)]
    eps_a = max(sum(wt[l] * abs(A[x][0][l] - A[x][1][l]) for l in range(2)) for x in range(2))
    if chsh(E) != 4 or eps_a != 1:
        stop(f"sharpness example: S = {chsh(E)}, eps_A = {eps_a}")
    # mix it (weight p) with the local model A = B = 1 (S = 2): S = 2 + 2p, eps_A = p, eps_B = 0
    for p in (Fr(1, 7), Fr(2, 5), Fr(9, 10)):
        s = p * 4 + (1 - p) * 2
        if s != 2 + 2 * (p * eps_a):
            stop("mixture not on the bound")
    print("VA3  sharpness: a two-state model with B local has S = 4 with eps_A = 1, eps_B = 0, and its mixtures with a "
          "local S = 2 model have S = 2 + 2p with eps_A + eps_B = p: Theorem A2 is attained for every S in [2, 4].")
    print(f"     Hence (i) any |S| > 2 needs only eps_A + eps_B >= (|S| - 2)/2 > 0; (ii) sqrt2 - 1 = "
          f"{float(sp.sqrt(2) - 1):.6f} is the least SUM at |S| = 2 sqrt 2, one station may have eps = 0; (iii) the "
          f"example matches the number S only, not the four singlet correlations.")


def va4():
    I2 = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    k = np.kron
    sq = [[k(X, I2), k(I2, X), k(X, X)], [k(I2, Y), k(Y, I2), k(Y, Y)], [k(X, Y), k(Y, X), k(Z, Z)]]
    lines = [sq[i] for i in range(3)] + [[sq[i][j] for i in range(3)] for j in range(3)]
    signs = []
    for ln in lines:
        for p, q in itertools.combinations(ln, 2):
            if np.abs(p @ q - q @ p).max() != 0:
                stop("non-commuting pair in a line")
        prod = ln[0] @ ln[1] @ ln[2]
        if np.array_equal(prod, np.eye(4)):
            signs.append(1)
        elif np.array_equal(prod, -np.eye(4)):
            signs.append(-1)
        else:
            stop("line product not +-1")
    for row in sq:
        for m in row:
            if not np.array_equal(m @ m, np.eye(4)) or not np.array_equal(m.conj().T, m):
                stop("not a Hermitian involution")
    count = 0
    for v in itertools.product([1, -1], repeat=9):
        g = np.array(v).reshape(3, 3)
        if list(g.prod(axis=1)) + list(g.prod(axis=0)) == signs:
            count += 1
    if signs != [1, 1, 1, 1, 1, -1] or count != 0:
        stop(f"Peres-Mermin: signs {signs}, consistent assignments {count}")
    print(f"VA4  Peres-Mermin square (numpy, exact small integers): line products {signs}; consistent assignments 0 of 512")


def va5():
    # a = e_z, psi = (sin b, 0, cos b); lambda = (sin t cos p, sin t sin p, cos t), upper hemisphere t in [0, pi/2]
    t, p, b = sp.symbols("t p b", real=True)
    dot = sp.sin(b) * sp.sin(t) * sp.cos(p) + sp.cos(b) * sp.cos(t)
    # max(x,0) = (x + |x|)/2: the linear part exactly, the |.| part by evenness (half of the whole sphere)
    linear = sp.integrate(sp.integrate(dot * sp.sin(t), (t, 0, sp.pi / 2)), (p, 0, 2 * sp.pi))
    if sp.simplify(linear - sp.pi * sp.cos(b)) != 0:
        stop("hemisphere integral of psi.lambda is not pi psi.a")
    u = sp.symbols("u", real=True)
    whole_abs = 2 * sp.pi * sp.integrate(sp.Abs(u), (u, -1, 1))
    prob = sp.simplify((linear + whole_abs / 2) / (2 * sp.pi))
    if sp.simplify(prob - (1 + sp.cos(b)) / 2) != 0:
        stop("hemisphere model does not give (1 + cos b)/2")
    # numerical cross-check of the evenness step by Monte Carlo with a fixed seed
    rng = np.random.default_rng(SEED + 2)
    lam = rng.normal(size=(2_000_000, 3))
    lam /= np.linalg.norm(lam, axis=1)[:, None]
    worst = 0.0
    for beta in (0.3, 1.1, 2.0, 2.9):
        psi = np.array([np.sin(beta), 0, np.cos(beta)])
        dens = np.maximum(lam @ psi, 0) * 4       # (1/pi) max(.,0) against the uniform density 1/(4 pi)
        est = (dens * (lam[:, 2] > 0)).mean()
        worst = max(worst, abs(est - (1 + np.cos(beta)) / 2))
    if worst > 3e-3:
        stop(f"Monte Carlo check of the hemisphere model off by {worst}")
    print(f"VA5  hemisphere model: exact (sympy) P(+|a) = {prob}; Monte Carlo (2e6 points, 4 angles) agrees to {worst:.1e}")


def va6():
    rng = np.random.default_rng(SEED + 3)
    n = 400
    s = 2 * np.pi * np.arange(n) / n
    worst = 0.0
    for _ in range(20):
        r1, r2 = rng.uniform(0.5, 2, size=2)
        sep = rng.uniform(0.2, 30)
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        c1 = r1 * np.stack([np.cos(s), np.sin(s), 0 * s], axis=1)
        c2 = (r2 * np.stack([np.cos(s), np.sin(s), 0 * s], axis=1)) @ q.T + np.array([r1 + r2 + sep, 0, 0])
        diff = c1[:, None, :] - c2[None, :, :]
        d2 = (diff ** 2).sum(-1)
        cross = (1 / d2).sum() * (2 * np.pi * r1 / n) * (2 * np.pi * r2 / n)
        bound = (2 * np.pi * r1) * (2 * np.pi * r2) / d2.min()
        if d2.min() < sep ** 2 - 1e-9:
            stop("separation miscomputed")
        worst = max(worst, cross / bound)
    if worst > 1:
        stop("cross term exceeds L1 L2 / d^2")
    print(f"VA6  cross term / (L1 L2 / d^2) on 20 seeded pairs of circles: largest ratio {worst:.4f} <= 1 "
          f"(an ENERGY bound; it says nothing about the response eps of Theorem A2)")


if __name__ == "__main__":
    print("verify_a.py: independent checks of Part A")
    va1(); va2(); va3(); va4(); va5(); va6()
    print("all checks of verify_a.py passed")
