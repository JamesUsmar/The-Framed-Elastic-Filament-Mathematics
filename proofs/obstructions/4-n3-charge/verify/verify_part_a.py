"""Independent check of Part A of ../note.md (scaling, normal form, the change of F_C under a local rotation).

What it is for: the adversarial verification of obstruction 4. It shares no code with ../curves.py or
../scaling_check.py: the curve, its derivatives and the normal field are built symbolically with sympy (exact
derivatives), and the integrals are taken by the periodic trapezium rule on the exact integrands. The test curve
is a non-planar, non-constant-speed closed curve different from the (2,3) torus knot the attempt used.

Checks (floating point, "computed"): (1) the scaling exponents of the four local terms of F_C under gamma -> mu gamma
(Lemma A1); (2) the normal form F^alpha[gamma, v] = eps0 F^(1,1,pi1,pi2,pi3)[gamma/l0, v] for random coefficients
(Corollary A2, local terms and a mutual |x-y|^-2 double integral as the scale-invariant stand-in for E_M);
(3) F_C[R_beta v] - F_C[v] = alpha_theta int (2 beta' j + beta'^2 |v|^2) ds (Proposition A4); (4) the potential
term is not homogeneous in v.

Reads nothing, writes nothing but its log. Run: python proofs/obstructions/4-n3-charge/verify/verify_part_a.py
Stops with AssertionError when a check fails.
"""
import numpy as np
import sympy as sp

u = sp.symbols("u", real=True)
gam = sp.Matrix([(2 + sp.cos(2 * u)) * sp.cos(u) + sp.Rational(3, 10) * sp.sin(3 * u),
                 (2 + sp.cos(2 * u)) * sp.sin(u), sp.Rational(7, 10) * sp.sin(2 * u) + sp.Rational(1, 5) * sp.cos(u)])
g1 = gam.diff(u)
speed = sp.sqrt(g1.dot(g1))
T = g1 / speed
K = T.diff(u) / speed
w = sp.Matrix([sp.cos(u) + 2, sp.sin(2 * u), 1 + sp.Rational(1, 2) * sp.cos(3 * u)])     # generic field
v0 = (w - w.dot(T) * T) * (1 + sp.Rational(3, 10) * sp.sin(u))                            # normal, modulus varies
N = 4000
U = 2 * np.pi * np.arange(N) / N


def num(expr):
    """A sympy matrix or scalar as arrays on the grid."""
    f = sp.lambdify(u, expr, "numpy")
    out = f(U)
    if isinstance(out, np.ndarray) and out.ndim == 3:
        return out[:, 0, :].T if out.shape[1] == 1 else out
    return np.broadcast_to(out, U.shape) if np.ndim(out) == 0 else out


def vec(expr):
    return np.stack([np.broadcast_to(sp.lambdify(u, expr[i], "numpy")(U), U.shape) for i in range(3)], axis=1)


def local(mu=1.0, vexpr=v0, beta=None):
    """(L, int K^2, int |nabla v|^2, int (|v|^2-1)^2, j) for the curve mu*gam and the field vexpr (rotated by beta)."""
    v = vexpr
    if beta is not None:
        v = sp.cos(beta) * vexpr + sp.sin(beta) * T.cross(vexpr)
    sp_ = mu * speed
    dv = v.diff(u) / sp_
    Kmu = K / mu
    cov = dv + v.dot(Kmu) * T
    ds = num(sp_) * (2 * np.pi / N)
    covn, vn, Tn, Kn = vec(cov), vec(v), vec(T), vec(Kmu)
    j = np.sum(np.cross(vn, covn) * Tn, axis=1)
    r2 = np.sum(vn * vn, axis=1)
    assert np.max(np.abs(np.sum(vn * Tn, axis=1))) < 1e-12, "v is not normal"
    return ds.sum(), np.sum(np.sum(Kn ** 2, 1) * ds), np.sum(np.sum(covn ** 2, 1) * ds), np.sum((r2 - 1) ** 2 * ds), j, r2, ds


base = local()
print("base local terms:", [float(f"{x:.10g}") for x in base[:4]])
# (1) scaling exponents
for mu in (0.37, 2.9):
    s = local(mu)
    exps = [np.log(s[k] / base[k]) / np.log(mu) for k in range(4)]
    print(f"mu = {mu}: exponents {np.round(exps, 12)}")
    assert np.allclose(exps, [1, -1, -1, 1], atol=1e-10), "scaling exponents wrong"
print("ok (1) exponents 1, -1, -1, 1")

# a scale-invariant stand-in for the non-local term: mutual |x-y|^-2 integral between the curve and a shifted copy
G = vec(gam)
G2 = G + np.array([9.0, 1.0, 2.0])
dsb = base[6]


def mutual(mu):
    d2 = np.sum((mu * G[:, None, :] - mu * G2[None, :, :]) ** 2, axis=2)
    return (mu * dsb) @ (1 / d2) @ (mu * dsb)


assert abs(mutual(3.3) / mutual(1.0) - 1) < 1e-12
print("ok     the |x-y|^-2 double integral is scale invariant")

# (2) normal form
rng = np.random.default_rng(7)
for _ in range(5):
    aT, aK, ath, lam, aex = rng.uniform(0.2, 5, 5)
    l0, e0 = np.sqrt(aK / aT), np.sqrt(aT * aK)
    lhs = aT * base[0] + aK * base[1] + ath * base[2] + lam / 4 * base[3] + aex * mutual(1.0)
    s = local(1 / l0)
    rhs = e0 * (s[0] + s[1] + (ath / aK) * s[2] + (lam / aT) / 4 * s[3] + (aex / e0) * mutual(1 / l0))
    assert abs(lhs / rhs - 1) < 1e-11, "normal form fails"
print("ok (2) F^alpha[gamma, v] = eps0 F^(1,1,pi1,pi2,pi3)[gamma/l0, v] for 5 random coefficient sets")

# (3) local rotation
for beta in (sp.Rational(7, 10) * sp.sin(u) + sp.Rational(1, 5) * sp.cos(3 * u), sp.sin(2 * u) ** 2 - sp.cos(u)):
    rot = local(1.0, v0, beta)
    bp = num(beta.diff(u) / speed)
    pred = np.sum((2 * bp * base[4] + bp ** 2 * base[5]) * base[6])
    got = rot[2] - base[2]
    print(f"beta = {beta}: change of int|nabla v|^2 = {got:.12f}, formula {pred:.12f}")
    assert abs(got - pred) < 1e-9 * max(1, abs(pred)), "A4 formula fails"
    assert abs(rot[3] - base[3]) < 1e-10 and abs(rot[1] - base[1]) < 1e-10
const = local(1.0, v0, sp.Rational(13, 10) + 0 * u)
assert abs(const[2] - base[2]) < 1e-10
print("ok (3) Proposition A4 formula; constant rotation leaves F_C unchanged, variable rotation does not")

# j in a frame equals r^2 D_s theta with the sign fixed by T x e1 = e2: symbolic check on the circle of radius R
R, r0, Lk = sp.symbols("R r0 Lk", positive=True)
c = sp.Matrix([R * sp.cos(u), R * sp.sin(u), 0]); Tc = sp.Matrix([-sp.sin(u), sp.cos(u), 0])
e1 = sp.Matrix([0, 0, 1]); e2 = Tc.cross(e1)
vc = r0 * (sp.cos(Lk * u) * e1 + sp.sin(Lk * u) * e2)
Kc = Tc.diff(u) / R
covc = vc.diff(u) / R + vc.dot(Kc) * Tc
jc = sp.simplify(Tc.dot(vc.cross(covc)))
assert sp.simplify(jc - r0 ** 2 * Lk / R) == 0
print("ok     on the circle j = r0^2 Lk / R (symbolic)")

# (4) potential not homogeneous
ex_small = np.log(local(1.0, v0 / 4)[3] / local(1.0, v0 / 8)[3]) / np.log(2)
ex_large = np.log(local(1.0, 8 * v0)[3] / local(1.0, 4 * v0)[3]) / np.log(2)
print(f"effective exponent of the potential in nu: {ex_small:.4f} near nu = 1/8, {ex_large:.4f} near nu = 8")
assert abs(ex_small - ex_large) > 1.0, "the potential looks homogeneous"
print("ok (4) the potential term is not homogeneous in v")
print("verify_part_a.py: all checks passed")
