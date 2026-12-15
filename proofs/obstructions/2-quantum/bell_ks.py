"""Checks behind Part A of note.md (obstruction 2, quantum probability): the no-go statements and what they leave open.

What it is for: note.md states and proves (i) the CHSH bound |S| <= 2 for every local model whose hidden variable is a
classical configuration, (ii) a quantitative version, |S| <= 2 + 2(eps_A + eps_B), when the outcome on one side may
depend on the far setting by at most eps in mean, (iii) the Peres-Mermin form of the Kochen-Specker theorem, and
(iv) a classical model that reproduces every projective statistic of ONE spin-1/2. The proofs are in the note; this
script checks each of them independently, so that an algebra slip in the note would be caught:

  A1  exhaustive: the 16 deterministic local strategies give max |S| = 2 (exact integers);
  A2  exact (sympy): the singlet state at the standard settings gives |S| = 2 sqrt 2;
  A3  exact rational arithmetic on 20000 seeded random finite models with setting-dependent outcomes:
      |S| <= 2 + 2(eps_A + eps_B) always, and a deterministic signalling model reaches |S| = 4;
  A4  exact (sympy): the nine Peres-Mermin observables square to 1, commute within each row and column, the rows
      and the first two columns multiply to +1 and the third column to -1; exhaustive: none of the 512 assignments
      of +-1 satisfies the six product rules;
  A5  quadrature: the hemisphere model P(+|a) = (1/pi) int_{a.l>0} max(psi.l, 0) dl equals (1 + psi.a)/2.

What it reads: nothing. What it writes: its report to standard output (kept as run.txt by run_all.sh).
How it is run: python proofs/obstructions/2-quantum/bell_ks.py     (a few seconds; needs numpy and sympy)
Guards: every check raises SystemExit with a message when it fails; nothing is printed as passed unless it passed.
No cited work is drawn on for any number here.
"""
from __future__ import annotations

import itertools
import sys
from fractions import Fraction

import numpy as np
import sympy as sp

SEED = 20261214


def stop(message: str) -> None:
    """Stop the script: a check has failed."""
    sys.exit(f"CHECK FAILED: {message}")


def chsh(e) -> object:
    """S = E(a,b) + E(a,b') + E(a',b) - E(a',b') from a 2 x 2 table e[x][y] of correlations."""
    return e[0][0] + e[0][1] + e[1][0] - e[1][1]


def a1_deterministic() -> None:
    """All 16 deterministic local strategies (A(a), A(a'), B(b), B(b')) in {+-1}^4: the largest |S|."""
    values = [abs(chsh([[x[i] * y[j] for j in range(2)] for i in range(2)]))
              for x in itertools.product([1, -1], repeat=2) for y in itertools.product([1, -1], repeat=2)]
    if max(values) != 2 or len(values) != 16:
        stop("the deterministic local strategies do not give max |S| = 2")
    print(f"A1  16 deterministic local strategies: max |S| = {max(values)}, values taken = {sorted(set(values))}")


def a2_singlet() -> None:
    """The singlet correlation E(a,b) = -cos(a - b) from the state itself, and |S| at angles 0, pi/2 ; pi/4, 3pi/4."""
    sx, sz = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[1, 0], [0, -1]])
    psi = sp.Matrix([0, 1, -1, 0]) / sp.sqrt(2)
    t, s = sp.symbols("t s", real=True)

    def spin(angle):
        """The spin observable along the direction at the given angle in the x-z plane."""
        return sp.cos(angle) * sz + sp.sin(angle) * sx

    corr = sp.simplify((psi.T * sp.kronecker_product(spin(t), spin(s)) * psi)[0])
    if sp.simplify(corr + sp.cos(t - s)) != 0:
        stop("the singlet correlation is not -cos(a - b)")
    a, b = [0, sp.pi / 2], [sp.pi / 4, -sp.pi / 4]
    value = sp.simplify(chsh([[corr.subs({t: x, s: y}) for y in b] for x in a]))
    if sp.simplify(sp.Abs(value) - 2 * sp.sqrt(2)) != 0:
        stop(f"the singlet does not give |S| = 2 sqrt 2 (got {value})")
    print(f"A2  singlet: E(a,b) = {corr}; at a = 0, pi/2 and b = pi/4, -pi/4: S = {value} "
          f"(|S| = {float(abs(value)):.6f} > 2)")


def a3_approximate_locality() -> None:
    """Random finite models with outcomes A(x,y,l), B(x,y,l) in {+-1}: check |S| <= 2 + 2(eps_A + eps_B) exactly."""
    rng = np.random.default_rng(SEED)
    worst_slack, n_models, n_exceed_2 = None, 20000, 0
    for trial in range(n_models):
        k = int(rng.integers(1, 9))
        weights = rng.integers(1, 10, size=k)
        total = int(weights.sum())
        p_flip = [0.0, 0.05, 0.2, 0.5][trial % 4]
        base_a = rng.choice([1, -1], size=(2, k))
        base_b = rng.choice([1, -1], size=(2, k))
        # A[x][y][l]: the outcome on side A at own setting x, far setting y; flipped from the local value with p_flip
        big_a = np.array([[base_a[x] * np.where(rng.random(k) < p_flip, -1, 1) for y in range(2)] for x in range(2)])
        big_b = np.array([[base_b[y] * np.where(rng.random(k) < p_flip, -1, 1) for y in range(2)] for x in range(2)])
        e = [[Fraction(int((weights * big_a[x][y] * big_b[x][y]).sum()), total) for y in range(2)] for x in range(2)]
        eps_a = max(Fraction(int((weights * abs(big_a[x][0] - big_a[x][1])).sum()), total) for x in range(2))
        eps_b = max(Fraction(int((weights * abs(big_b[0][y] - big_b[1][y])).sum()), total) for y in range(2))
        s_abs = abs(chsh(e))
        slack = 2 + 2 * (eps_a + eps_b) - s_abs
        if slack < 0:
            stop(f"model {trial} violates |S| <= 2 + 2(eps_A + eps_B): S = {s_abs}, eps = {eps_a}, {eps_b}")
        if p_flip == 0.0 and s_abs > 2:
            stop(f"a local model (no dependence on the far setting) gave |S| = {s_abs} > 2")
        n_exceed_2 += s_abs > 2
        worst_slack = slack if worst_slack is None else min(worst_slack, slack)
    # the signalling example of the note: A = 1 always, B = +1 except B = -1 at (a', b')
    e = [[1, 1], [1, -1]]
    if chsh(e) != 4:
        stop("the signalling example does not reach S = 4")
    print(f"A3  {n_models} seeded random models (seed {SEED}): |S| <= 2 + 2(eps_A + eps_B) in all; least slack = "
          f"{worst_slack} ; models with |S| > 2 (all have eps > 0): {n_exceed_2}; signalling example S = 4")
    print(f"    to reach 2 sqrt 2 the bound needs eps_A + eps_B >= sqrt 2 - 1 = {float(sp.sqrt(2) - 1):.6f}")


def a4_peres_mermin() -> None:
    """The Peres-Mermin square: operator identities exactly, then no non-contextual +-1 assignment (exhaustive)."""
    one = sp.eye(2)
    x, y, z = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])
    kp = sp.kronecker_product
    square = [[kp(x, one), kp(one, x), kp(x, x)],
              [kp(one, y), kp(y, one), kp(y, y)],
              [kp(x, y), kp(y, x), kp(z, z)]]
    ident = sp.eye(4)
    for row in square:
        for m in row:
            if m * m != ident or m.H != m:
                stop("a Peres-Mermin observable is not a Hermitian involution")
    lines = [[square[i][j] for j in range(3)] for i in range(3)] + [[square[i][j] for i in range(3)] for j in range(3)]
    signs = []
    for line in lines:
        for p, q in itertools.combinations(line, 2):
            if p * q != q * p:
                stop("two observables in one row or column do not commute")
        prod = line[0] * line[1] * line[2]
        if prod == ident:
            signs.append(1)
        elif prod == -ident:
            signs.append(-1)
        else:
            stop("a row or column does not multiply to +-1")
    if signs != [1, 1, 1, 1, 1, -1]:
        stop(f"the products of rows and columns are {signs}, not (+,+,+,+,+,-)")
    good = 0
    for v in itertools.product([1, -1], repeat=9):
        g = [v[0:3], v[3:6], v[6:9]]
        rows = [g[i][0] * g[i][1] * g[i][2] for i in range(3)]
        cols = [g[0][j] * g[1][j] * g[2][j] for j in range(3)]
        good += (rows + cols == signs)
    if good != 0:
        stop(f"{good} non-contextual assignments satisfy the six product rules")
    print(f"A4  Peres-Mermin: 9 Hermitian involutions on C^4, rows and columns commute, products = {signs}; "
          f"assignments of +-1 obeying all six rules: {good} of 512")


def a5_single_spin_model() -> None:
    """The hemisphere model for one spin-1/2: quadrature of (1/pi) int_{a.l > 0} max(psi.l, 0) dl against (1 + psi.a)/2."""
    n_theta, n_phi = 1500, 3000
    ct = -1 + (np.arange(n_theta) + 0.5) * 2 / n_theta           # midpoint rule in cos(theta) and in phi
    ph = (np.arange(n_phi) + 0.5) * 2 * np.pi / n_phi
    st = np.sqrt(1 - ct ** 2)
    lam = np.stack([np.outer(st, np.cos(ph)), np.outer(st, np.sin(ph)), np.outer(ct, np.ones(n_phi))])
    weight = (2 / n_theta) * (2 * np.pi / n_phi)
    rng = np.random.default_rng(SEED + 1)
    worst = 0.0
    for _ in range(12):
        psi, a = rng.normal(size=3), rng.normal(size=3)
        psi, a = psi / np.linalg.norm(psi), a / np.linalg.norm(a)
        dens = np.maximum(np.tensordot(psi, lam, axes=1), 0) / np.pi
        norm = dens.sum() * weight
        p_plus = (dens * (np.tensordot(a, lam, axes=1) > 0)).sum() * weight
        worst = max(worst, abs(p_plus - (1 + psi @ a) / 2), abs(norm - 1))
    if worst > 2e-3:
        stop(f"the hemisphere model misses (1 + psi.a)/2 by {worst:.2e}")
    print(f"A5  one spin-1/2, hemisphere model: 12 seeded pairs (psi, a); largest error of P(+|a) and of the "
          f"normalisation against (1 + psi.a)/2 and 1: {worst:.2e} (midpoint rule {n_theta} x {n_phi})")


def main() -> None:
    """Run the five checks in order."""
    print("bell_ks.py: checks for Part A of note.md")
    print(f"python {sys.version.split()[0]}, numpy {np.__version__}, sympy {sp.__version__}")
    a1_deterministic()
    a2_singlet()
    a3_approximate_locality()
    a4_peres_mermin()
    a5_single_spin_model()
    print("all checks of bell_ks.py passed")


if __name__ == "__main__":
    main()
