"""Rigorous ball-arithmetic count of non-real roots of det(R D_n) for the circles, by the adversarial verifier.

What it is for: computation C6 of ../note.md encloses the coefficients of det(R D_n) from sympy's 150-digit evalf,
which is not itself a rigorous enclosure. Here every coefficient is built from the exact parameters
alpha_T = alpha_K = alpha_theta = 1/2, lambda = 20 by python-flint ball arithmetic alone (R_*^2 and r_0 through
arb square roots, equation (16) of the paper), so the enclosures are rigorous GIVEN the closed formula of
Proposition C4, R D_n = -R H_n + W K_n - 2 alpha_K W^2 diag(1,1,0,0), with H_n transcribed from
filament/minimality.py. (That formula is confirmed independently, in floating point, by v_independent.py.)
For n = 0 the (u, rho) block decouples exactly (every coupling to w and theta carries a factor n) and its cubic
determinant is certified separately. For n = 1 the exact double root W = 0 (H_1 has a kernel of dimension at least
two, the rigid motions) is divided out: this step assumes that kernel, and is reported as conditional on it.

Reads: nothing. Writes: nothing (prints a report). How run: python proofs/obstructions/3-lorentz/verify/v_balls.py
It stops with an AssertionError when a mode n = 0, 2..200 has no certified non-real root (Lk = +-1), or n = 2..200
(Lk = 0).
"""
import flint
from flint import arb, acb, acb_poly

flint.ctx.prec = 600
N_MAX = 200
AT = AK = ATH = arb(1) / 2
LAM = arb(20)


def equilibrium(lk):
    """R_*^2, R_*, r_0 in balls from equation (16): R^2 = (B + sqrt(disc))/(2 a_T), r0^2 = 1 - 2 a_th Lk^2/(lam R^2)."""
    b = AK + ATH * lk ** 2
    disc = b * b - 12 * AT * ATH ** 2 * lk ** 4 / LAM
    r2 = (b + disc.sqrt()) / (2 * AT)
    r0sq = 1 - 2 * ATH * lk ** 2 / (LAM * r2)
    return r2, r2.sqrt(), r0sq.sqrt()


def blocks(lk, n):
    """(R H_n, K_n) as 4 x 4 lists of acb, in the amplitudes (u, w, rho, theta)."""
    R2, R, r0 = equilibrium(lk)
    i = acb(0, 1)
    pot = LAM * (r0 ** 2 - 1) ** 2
    z = acb(0)
    h = [[z] * 4 for _ in range(4)]          # this is R * H_n (the formula of minimality.block times R)
    h[0][0] = acb((8 * lk ** 2 * ATH * r0 ** 2 - 4 * lk ** 2 * ATH * n ** 2 * r0 ** 2 + R2 * n ** 2 * (4 * AT + pot)
                   + 8 * AK * n ** 4 - 20 * AK * n ** 2 + 8 * AK) / 4)
    h[0][1] = -2 * i * lk * ATH * n * r0 ** 2 * (n ** 2 - 2)
    h[0][2] = acb(r0 * (-2 * lk ** 2 * ATH + R2 * LAM * (r0 ** 2 - 1)))
    h[0][3] = -2 * i * lk * ATH * n * r0 ** 2
    h[1][1] = acb(n ** 2 * (-4 * lk ** 2 * ATH * r0 ** 2 + R2 * (4 * AT + pot) + 8 * AK * n ** 2 - 12 * AK
                            + 8 * ATH * r0 ** 2) / 4)
    h[1][2] = 4 * i * lk * ATH * n * r0
    h[1][3] = acb(-2 * ATH * n ** 2 * r0 ** 2)
    h[2][2] = acb(2 * lk ** 2 * ATH + R2 * LAM * (3 * r0 ** 2 - 1) + 2 * ATH * n ** 2)
    h[2][3] = 4 * i * lk * ATH * n * r0
    h[3][3] = acb(2 * ATH * n ** 2 * r0 ** 2)
    for a in range(4):
        for b in range(a):
            h[a][b] = h[b][a].conjugate()
    E = AT + LAM / 4 * (r0 ** 2 - 1) ** 2
    I = ATH * lk ** 2 * r0 ** 2 + R2 * E
    k = [[z] * 4 for _ in range(4)]
    k[0][0] = acb(I + AK * (4 * n ** 2 - 1))
    k[1][1] = acb(I + AK * (4 * n ** 2 + 1))
    k[2][2] = acb(2 * ATH)
    k[3][3] = acb(2 * ATH * r0 ** 2)
    k[0][1] = -2 * i * lk * ATH * n * r0 ** 2
    k[1][0] = k[0][1].conjugate()
    return h, k


def det_poly(m):
    """Determinant of a square list-of-lists of acb_poly by Laplace expansion."""
    if len(m) == 1:
        return m[0][0]
    tot = acb_poly([0])
    for j in range(len(m)):
        minor = [row[:j] + row[j + 1:] for row in m[1:]]
        t = m[0][j] * det_poly(minor)
        tot = tot + t if j % 2 == 0 else tot - t
    return tot


def rd(lk, n, idx=(0, 1, 2, 3)):
    """R D_n restricted to the amplitudes idx, as acb_poly entries in W."""
    h, k = blocks(lk, n)
    quad = [2 * AK, 2 * AK, arb(0), arb(0)]
    return [[acb_poly([-h[a][b], k[a][b], -acb(quad[a]) if a == b else acb(0)]) for b in idx] for a in idx]


def real_coeffs(p, lo=0):
    """The polynomial with the real parts of the coefficients from degree lo up (the imaginary parts must contain 0)."""
    cs = []
    for d in range(lo, p.degree() + 1):
        c = p[d]
        assert c.imag.contains(0), "a coefficient of the determinant is not real"
        cs.append(acb(c.real))
    return acb_poly(cs)


def count_nonreal(p):
    """Number of root balls whose imaginary part certainly excludes zero (roots() raises if it cannot isolate)."""
    balls = p.roots(tol=1e-30)
    return sum(1 for zz in balls if not zz.imag.contains(0)), balls


def main():
    print("Rigorous enclosures (python-flint, 600 bits) of the roots W of det(R D_n), paper's parameters")
    for lk in (0, 1, -1):
        R2, R, r0 = equilibrium(lk)
        print(f"\nLk = {lk:+d}: R_* = {R.str(15)}, r_0 = {r0.str(15)}")
        certified = []
        for n in range(2, N_MAX + 1):
            p = real_coeffs(det_poly(rd(lk, n)))
            assert p.degree() == 6
            c, balls = count_nonreal(p)
            assert c >= 2 and c % 2 == 0, (lk, n, c)
            certified.append(n)
            if n in (2, 20, 200):
                zs = [b for b in balls if not b.imag.contains(0) and b.imag > 0]
                rate = max((zz.sqrt().imag.abs_lower() / R) for zz in zs)
                print(f"  n = {n:3d}: certified non-real pair W = {zs[0].real.str(10)} +- {zs[0].imag.str(10)} i; Im omega >= {rate.str(8)}")
        print(f"  n = 2..{N_MAX}: every mode has a certified pair of non-real roots W ({len(certified)} modes)")
        # n = 0: the (u, rho) block decouples exactly, because every entry coupling (u, rho) to (w, theta) has a factor n
        h, k = blocks(lk, 0)
        for a in (0, 2):
            for b in (1, 3):
                assert h[a][b].real.is_zero() and h[a][b].imag.is_zero() and k[a][b].real.is_zero() and k[a][b].imag.is_zero()
        p0 = real_coeffs(det_poly(rd(lk, 0, idx=(0, 2))))
        c0, balls0 = count_nonreal(p0)
        zs = [b for b in balls0 if not b.imag.contains(0) and b.imag > 0]
        print(f"  n = 0: (u, rho) block decouples exactly; its cubic has {c0} certified non-real roots"
              + (f": W = {zs[0].real.str(10)} +- {zs[0].imag.str(10)} i, Im omega >= {(zs[0].sqrt().imag.abs_lower() / R).str(8)}" if zs else ""))
        assert c0 == 2
        # n = 1: divide out W^2 (conditional on the kernel of H_1 having dimension >= 2)
        p1 = det_poly(rd(lk, 1))
        assert p1[0].real.contains(0) and p1[1].real.contains(0), "the n = 1 determinant does not vanish to second order at W = 0"
        q1 = real_coeffs(p1, lo=2)
        try:
            c1, balls1 = count_nonreal(q1)
            zs = [b for b in balls1 if not b.imag.contains(0) and b.imag > 0]
            print(f"  n = 1 (conditional on dim ker H_1 >= 2, so that W^2 divides the determinant): {c1} certified non-real roots"
                  + (f": W = {zs[0].real.str(10)} +- {zs[0].imag.str(10)} i" if zs else ""))
        except ValueError:
            print("  n = 1: the quotient by W^2 has a multiple root; roots not isolated (for Lk = 0 it is W = 2, triple)")
    print("\nall checks of v_balls.py passed")


if __name__ == "__main__":
    main()
