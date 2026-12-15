"""Numbers behind Part B of note.md (obstruction 2): the filament quantised by an ADDED postulate, in harmonic order.

What it is for: F_C scores static shapes. Part B of note.md adds, as modelling choices that F_C does not supply,
(1) a kinetic term T = (1/2) int ( mu |gamma_t^perp|^2 + nu |nabla_t^perp v|^2 ) ds (normal velocity of the curve and
normal-bundle covariant time derivative of v; MU = NU = 1 below), (2) the Lagrangian T - F_C at alpha_ex = 0, and
(3) canonical quantisation with a constant hbar supplied from outside. Everything printed here is conditional on
those three choices. The script computes, for the circles Lk = 0, +1, -1 at the declared parameters:

  Q1  (sympy, exact) the kinetic quadratic form at a circle in the polar chart of Proposition 4.5: the velocity of
      the curve is normal, |gamma_t|^2 = R^2 (u_t^2 + w_t^2), the normal part of v_t has square
      rho_t^2 + r0^2 theta_t^2, and its tangential part is -r0 (cos(Lk phi) u_t' + sin(Lk phi) w_t');
  Q2  the normal-mode frequencies omega_n: generalised eigenvalues of H_n (filament/minimality.py) against the mass
      matrix m = R diag(mu R^2, mu R^2, nu, nu r0^2), checked against closed forms for Lk = 0;
  Q3  the zero modes (kernels of H_0 and H_1) and the kinetic metric on them: translation masses, moment of
      inertia, phase inertia and the translation-tilt coupling, checked against closed forms;
  Q4  the coefficients of the collective (rotor and phase) spectrum that follows from Q3;
  Q5  the large-n expansion of s_n = sum of the four frequencies of mode n, the divergent part of the zero-point
      sum hbar [ (1/2) sum omega_0 + sum_{n=1}^N s_n ], and the finite remainder under a mode-number cut-off
      (mpmath, 50 digits; a floating-point computation, not a proof) it stops if a block has a negative
      eigenvalue (guard added at the verification of 14 December 2026);
  Q6  an upper estimate of the least WKB (Jacobi) action S = int sqrt(2 (F_C - E_1)) dl from X(+1) to the set
      F_C <= E_1 beyond the barrier, by minimising over discretised paths inside the planar circular family of
      filament/barrier.py. It is the action of one computed path: an upper estimate, in floating point, inside one
      family. No lower bound on S is computed.

What it reads: params/model.json (the declared coefficients and lambda), results/barrier.json (the barrier bracket
of Theorem 4.4, for a guard and a comparison) and the functions of filament/circle.py,
filament/minimality.py and filament/barrier.py. What it writes: its report to standard output (kept in run.txt).
How it is run: python proofs/obstructions/2-quantum/quantise.py     (about three minutes; numpy, scipy, sympy, mpmath)
Guards: each closed form in note.md is compared with the computed number and the script stops (SystemExit) on a
mismatch; it also stops if a block has a negative eigenvalue, if the kernels are not the expected six zero modes,
if the path of Q6 does not start at X(+1) and end below E_1, or if its highest energy is below the lower bound
of Theorem 4.4 (results/barrier.json).
No cited work is drawn on for any number here.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy
import scipy.linalg as sl
import sympy as sp
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from filament import circle, minimality          # noqa: E402
from filament.barrier import Ring                # noqa: E402

MU = 1.0   # modelling choice: mass per unit length of the curve (units: energy x time^2 / length^3 of the model)
NU = 1.0   # modelling choice: inertia per unit length of the normal field v


def stop(message: str) -> None:
    """Stop the script: a check has failed."""
    sys.exit(f"CHECK FAILED: {message}")


def near(value: float, target: float, tol: float, what: str) -> None:
    """Stop unless value is within tol of target."""
    if not abs(value - target) <= tol:
        stop(f"{what}: computed {value!r}, expected {target!r} (tolerance {tol:g})")


def declared() -> tuple[circle.Coefficients, float]:
    """The declared coefficients and lambda of params/model.json; stops if a value has no source."""
    record = json.loads((ROOT / "params" / "model.json").read_text(encoding="utf-8"))
    for key in ("alpha_T", "alpha_K", "alpha_theta", "lambda"):
        if "source" not in record[key] or "units" not in record[key]:
            stop(f"params/model.json: {key} has no source or units")
    return (circle.Coefficients(record["alpha_T"]["value"], record["alpha_K"]["value"],
                                record["alpha_theta"]["value"]), float(record["lambda"]["value"]))


def mass_matrix(radius: float, r0: float) -> np.ndarray:
    """m = R diag(mu R^2, mu R^2, nu, nu r0^2): the kinetic form per unit phi in the amplitudes (u, w, rho, theta)."""
    return radius * np.diag([MU * radius ** 2, MU * radius ** 2, NU, NU * r0 ** 2])


# ---------------------------------------------------------------------------------------------------------------- Q1
def q1_kinetic_form() -> None:
    """The kinetic quadratic form at a circle, by exact differentiation of the chart of Proposition 4.5."""
    phi, tau, big_r, r0, k = sp.symbols("phi tau R r_0 k", real=True, positive=True)
    f_u, f_w, f_rho, f_th = [sp.Function(name)(phi) for name in ("U", "W", "P", "Theta")]
    u, w, rho, theta = tau * f_u, tau * f_w, tau * f_rho, tau * f_th
    gamma = big_r * sp.Matrix([(1 + u) * sp.cos(phi), (1 + u) * sp.sin(phi), w])
    d_gamma = gamma.diff(phi)
    tangent = d_gamma / sp.sqrt(d_gamma.dot(d_gamma))
    ez = sp.Matrix([0, 0, 1])
    e2 = ez - ez.dot(tangent) * tangent
    e2 = e2 / sp.sqrt(e2.dot(e2))
    e1 = tangent.cross(e2)
    v = (r0 + rho) * (sp.cos(k * phi + theta) * e1 + sp.sin(k * phi + theta) * e2)
    at0 = lambda expr: sp.simplify(expr.subs(tau, 0).doit())                     # noqa: E731
    g_t = (gamma.diff(tau)).applyfunc(at0)
    v_t = (v.diff(tau)).applyfunc(at0)
    e_r, e_phi = sp.Matrix([sp.cos(phi), sp.sin(phi), 0]), sp.Matrix([-sp.sin(phi), sp.cos(phi), 0])
    n1 = sp.cos(k * phi) * e_r + sp.sin(k * phi) * ez
    n2 = -sp.sin(k * phi) * e_r + sp.cos(k * phi) * ez
    checks = {
        "gamma_t . T = 0 (the chart velocity is normal at the circle)": g_t.dot(e_phi),
        "|gamma_t|^2 = R^2 (U^2 + W^2)": g_t.dot(g_t) - big_r ** 2 * (f_u ** 2 + f_w ** 2),
        "v_t . n1 = P": v_t.dot(n1) - f_rho,
        "v_t . n2 = r0 Theta": v_t.dot(n2) - r0 * f_th,
        "v_t . T = -r0 (cos(k phi) U' + sin(k phi) W')":
            v_t.dot(e_phi) + r0 * (sp.cos(k * phi) * f_u.diff(phi) + sp.sin(k * phi) * f_w.diff(phi)),
    }
    for what, expr in checks.items():
        if sp.simplify(expr) != 0:
            stop(f"Q1: {what} fails; residual {sp.simplify(expr)}")
        print(f"Q1  exact: {what}")
    print("Q1  hence T_2 = (1/2) int [ mu R^2 (u_t^2 + w_t^2) + nu (rho_t^2 + r0^2 theta_t^2) ] R dphi for the "
          "covariant kinetic term;")
    print("    with the plain |v_t|^2 instead, the extra term nu r0^2 (cos(Lk phi) u_t' + sin(Lk phi) w_t')^2 "
          "depends on phi when Lk != 0")


# ---------------------------------------------------------------------------------------------------------------- Q2
def frequencies(c: circle.Coefficients, lk: int, lam: float, n: int) -> np.ndarray:
    """The four frequencies of mode n: square roots of the generalised eigenvalues of (H_n, m); zero modes give 0."""
    radius, r0 = circle.equilibrium(c, lk, lam)
    h = minimality.block(c, lk, lam, n)
    w2 = sl.eigh(h, mass_matrix(radius, r0), eigvals_only=True)
    scale = np.abs(w2).max()
    if w2.min() < -1e-9 * scale:
        stop(f"Q2: mode n = {n}, Lk = {lk} has a negative eigenvalue {w2.min():.3e}")
    w2[np.abs(w2) < 1e-9 * scale] = 0.0
    return np.sqrt(w2)


def q2_frequencies(c: circle.Coefficients, lam: float) -> dict[int, list[np.ndarray]]:
    """The table of frequencies for n = 0..6, with the closed forms of Lk = 0 as a guard."""
    table = {}
    for lk in (0, 1, -1):
        radius, r0 = circle.equilibrium(c, lk, lam)
        table[lk] = [frequencies(c, lk, lam, n) for n in range(0, 7)]
        if lk >= 0:
            print(f"Q2  Lk = {'+-1' if lk else '0'}: R_* = {radius:.10f}, r_0 = {r0:.10f}; omega_n (mu = nu = 1), "
                  f"each with multiplicity 2 for n >= 1, 1 for n = 0:")
            for n, row in enumerate(table[lk]):
                print(f"      n = {n}: " + "  ".join(f"{x:.6f}" for x in row))
    for n in range(0, 7):
        if np.abs(table[1][n] - table[-1][n]).max() > 1e-9:
            stop("Q2: Lk = +1 and Lk = -1 do not have the same frequencies")
        root = math.sqrt(n ** 4 - 2 * n ** 2 + 5)
        closed = sorted([abs(n * n - 1), math.sqrt(n * n + 2 * lam),
                         math.sqrt(max((n ** 4 + n ** 2 - n * n * root) / 2, 0.0)),
                         math.sqrt((n ** 4 + n ** 2 + n * n * root) / 2)])
        if np.abs(np.array(closed) - table[0][n]).max() > 1e-6:
            stop(f"Q2: the closed forms of Lk = 0 fail at n = {n}: {closed} against {table[0][n]}")
    print("Q2  guard passed: for Lk = 0 the frequencies are |n^2 - 1|, sqrt(n^2 + 2 lambda) and "
          "n sqrt((n^2 + 1 -+ sqrt(n^4 - 2 n^2 + 5))/2), n = 0..6; Lk = -1 equals Lk = +1")
    for lk in (0, 1):
        positive = sorted(x for row in table[lk] for x in row if x > 0)
        print(f"Q2  Lk = {'+-1' if lk else '0'}: lowest non-zero frequency = {positive[0]:.6f}")
    return table


# ---------------------------------------------------------------------------------------------------------------- Q3
def q3_zero_modes(c: circle.Coefficients, lam: float) -> dict[int, dict[str, float]]:
    """The kernels of H_0 and H_1 and the kinetic metric on them, against the closed forms of note.md."""
    out = {}
    for lk in (0, 1, -1):
        radius, r0 = circle.equilibrium(c, lk, lam)
        m = mass_matrix(radius, r0)
        h0, h1 = minimality.block(c, lk, lam, 0), minimality.block(c, lk, lam, 1)
        ev0, ev1 = np.linalg.eigvalsh(h0), np.linalg.eigvalsh(h1)
        if int((np.abs(ev0) < 1e-9 * ev0.max()).sum()) != 2 or int((np.abs(ev1) < 1e-9 * ev1.max()).sum()) != 2:
            stop(f"Q3: Lk = {lk}: the kernels of H_0 and H_1 are not two-dimensional each")
        # the kernel of H_0 is spanned by w (vertical translation) and theta (constant rotation of v)
        for index in (1, 3):
            e = np.zeros(4)
            e[index] = 1
            if np.abs(h0 @ e).max() > 1e-9:
                stop(f"Q3: Lk = {lk}: coordinate {index} is not a zero mode of H_0")
        # the kernel of H_1: translation k_T = (1, 0, 0, -i Lk), tilt k_R = (0, 1, 0, 1)
        k_t, k_r = np.array([1, 0, 0, -1j * lk]), np.array([0, 1, 0, 1], dtype=complex)
        if max(np.abs(h1 @ k_t).max(), np.abs(h1 @ k_r).max()) > 1e-9 * ev1.max():
            stop(f"Q3: Lk = {lk}: (1, 0, 0, -i Lk) and (0, 1, 0, 1) are not in the kernel of H_1")
        basis = np.array([k_t, k_r]).T
        gram = np.conj(basis).T @ m @ basis
        res = {
            "M_z": 2 * math.pi * m[1, 1] / radius ** 2,              # vertical translation, a = R w
            "I_theta": 2 * math.pi * m[3, 3],                        # constant rotation of v
            "M_par": math.pi * gram[0, 0].real / radius ** 2,        # in-plane translation, a = R c_T
            "I_perp": math.pi * gram[1, 1].real,                     # tilt about an in-plane axis
            "g": math.pi * gram[0, 1].imag / radius,                 # translation-tilt coupling (signed)
        }
        closed = {
            "M_z": 2 * math.pi * MU * radius,
            "I_theta": 2 * math.pi * NU * r0 ** 2 * radius,
            "M_par": math.pi * (MU * radius + NU * r0 ** 2 * lk ** 2 / radius),
            "I_perp": math.pi * (MU * radius ** 3 + NU * r0 ** 2 * radius),
            "g": math.pi * NU * r0 ** 2 * lk,
        }
        if abs(gram[0, 1].real) > 1e-12:
            stop("Q3: the translation-tilt coupling has a real part")
        for key in res:
            near(res[key], closed[key], 1e-10, f"Q3 closed form of {key} at Lk = {lk}")
        res["I_eff"] = res["I_perp"] - res["g"] ** 2 / res["M_par"]
        if res["I_eff"] <= 0:
            stop("Q3: I_eff is not positive")
        out[lk] = res
        print(f"Q3  Lk = {lk:+d}: M_z = {res['M_z']:.6f}  M_par = {res['M_par']:.6f}  I_perp = {res['I_perp']:.6f}  "
              f"g = {res['g']:+.6f}  I_theta = {res['I_theta']:.6f}  I_eff = I_perp - g^2/M_par = {res['I_eff']:.6f}")
    print("Q3  guard passed: kernels are w_0, theta_0 (n = 0) and (1, 0, 0, -i Lk), (0, 1, 0, 1) (n = 1); "
          "closed forms M_z = 2 pi mu R, M_par = pi (mu R + nu r0^2 Lk^2 / R), I_perp = pi (mu R^3 + nu r0^2 R), "
          "g = pi nu r0^2 Lk, I_theta = 2 pi nu r0^2 R")
    return out


# ---------------------------------------------------------------------------------------------------------------- Q4
def q4_collective(metric: dict[int, dict[str, float]]) -> None:
    """The coefficients of E = hbar^2 [ m^2/(2 I_theta) + (J(J+1) - Lk^2 m^2)/(2 I_eff) ] + P^2 terms, at P = 0."""
    for lk in (0, 1):
        r = metric[lk]
        a, b = 1 / (2 * r["I_theta"]), 1 / (2 * r["I_eff"])
        print(f"Q4  Lk = {'+-1' if lk else '0'}: E(J, m; P = 0)/hbar^2 = {a:.6f} m^2 + {b:.6f} [J(J+1) - "
              f"{lk * lk} m^2], J >= |Lk m|;  lowest excitations: "
              + ("(J, m) = (1, 0): " + f"{2 * b:.6f}" + ", (0, 1): " + f"{a:.6f}" if lk == 0 else
                 "(J, m) = (1, 0): " + f"{2 * b:.6f}" + ", (1, 1): " + f"{a + b:.6f}"))


# ---------------------------------------------------------------------------------------------------------------- Q5
def mp_frequency_sum(c: circle.Coefficients, lk: int, lam: float, n: int) -> mp.mpf:
    """s_n at 50 digits: the sum of the square roots of the generalised eigenvalues of (H_n, m)."""
    b = c.alpha_K + c.alpha_theta * lk ** 2
    disc = mp.mpf(b) ** 2 - mp.mpf(12) * c.alpha_T * c.alpha_theta ** 2 * lk ** 4 / mp.mpf(lam)
    r2 = (b + mp.sqrt(disc)) / (2 * mp.mpf(c.alpha_T))
    radius, r0 = mp.sqrt(r2), mp.sqrt(1 - 2 * mp.mpf(c.alpha_theta) * lk ** 2 / (mp.mpf(lam) * r2))
    a_t, a_k, a_th, lam_ = mp.mpf(c.alpha_T), mp.mpf(c.alpha_K), mp.mpf(c.alpha_theta), mp.mpf(lam)
    pot = lam_ * (r0 ** 2 - 1) ** 2
    h = mp.matrix(4, 4)
    j = mp.mpc(0, 1)
    h[0, 0] = (8 * lk ** 2 * a_th * r0 ** 2 - 4 * lk ** 2 * a_th * n ** 2 * r0 ** 2 + r2 * n ** 2 * (4 * a_t + pot)
               + 8 * a_k * n ** 4 - 20 * a_k * n ** 2 + 8 * a_k) / (4 * radius)
    h[0, 1] = -2 * j * lk * a_th * n * r0 ** 2 * (n ** 2 - 2) / radius
    h[0, 2] = r0 * (-2 * lk ** 2 * a_th + r2 * lam_ * (r0 ** 2 - 1)) / radius
    h[0, 3] = -2 * j * lk * a_th * n * r0 ** 2 / radius
    h[1, 1] = n ** 2 * (-4 * lk ** 2 * a_th * r0 ** 2 + r2 * (4 * a_t + pot) + 8 * a_k * n ** 2 - 12 * a_k
                        + 8 * a_th * r0 ** 2) / (4 * radius)
    h[1, 2] = 4 * j * lk * a_th * n * r0 / radius
    h[1, 3] = -2 * a_th * n ** 2 * r0 ** 2 / radius
    h[2, 2] = (2 * lk ** 2 * a_th + r2 * lam_ * (3 * r0 ** 2 - 1) + 2 * a_th * n ** 2) / radius
    h[2, 3] = 4 * j * lk * a_th * n * r0 / radius
    h[3, 3] = 2 * a_th * n ** 2 * r0 ** 2 / radius
    scale = [1 / mp.sqrt(radius * x) for x in (MU * r2, MU * r2, mp.mpf(NU), NU * r0 ** 2)]
    for p in range(4):
        for q in range(p + 1, 4):
            h[q, p] = mp.conj(h[p, q])
    for p in range(4):
        for q in range(4):
            h[p, q] = h[p, q] * scale[p] * scale[q]
    values = mp.eigh(h, eigvals_only=True)
    if min(values) < -mp.mpf(10) ** -25:
        stop(f"Q5: mode n = {n}, Lk = {lk} has a negative eigenvalue {mp.nstr(min(values), 5)}")
    return mp.fsum(mp.sqrt(x) if x > mp.mpf(10) ** -30 else mp.mpf(0) for x in values)


def q5_zero_point(c: circle.Coefficients, lam: float, table: dict[int, list[np.ndarray]]) -> None:
    """The expansion of s_n in 1/n, the divergent part of the zero-point sum and its finite remainder."""
    mp.mp.dps = 50
    order = 12
    for lk in (0, 1):
        radius, r0 = circle.equilibrium(c, lk, lam)
        # the 50-digit transcription of H_n must agree with filament/minimality.py
        for n in (0, 1, 2, 5):
            near(float(mp_frequency_sum(c, lk, lam, n)), float(table[lk][n].sum()), 1e-6,
                 f"Q5 transcription of H_n at n = {n}, Lk = {lk}")
        a2 = 2 * mp.sqrt(2 * mp.mpf(c.alpha_K) / MU) / mp.mpf(radius) ** 2
        a1 = 2 * mp.sqrt(2 * mp.mpf(c.alpha_theta) / NU) / mp.mpf(radius)
        if lk == 0:
            a2, a1 = mp.mpf(2), mp.mpf(2)
        else:
            b = c.alpha_K + c.alpha_theta
            r2 = (b + mp.sqrt(mp.mpf(b) ** 2 - mp.mpf(12) * c.alpha_T * c.alpha_theta ** 2 / mp.mpf(lam))) / (
                2 * mp.mpf(c.alpha_T))
            a2 = 2 * mp.sqrt(2 * mp.mpf(c.alpha_K) / MU) / r2
            a1 = 2 * mp.sqrt(2 * mp.mpf(c.alpha_theta) / NU) / mp.sqrt(r2)
        nodes = [400 + 100 * i for i in range(order + 1)]
        rhs = mp.matrix([mp_frequency_sum(c, lk, lam, n) - a2 * n ** 2 - a1 * n for n in nodes])
        vander = mp.matrix(order + 1, order + 1)
        for i, n in enumerate(nodes):
            for kk in range(order + 1):
                vander[i, kk] = mp.mpf(n) ** (-kk)
        coeff = mp.lu_solve(vander, rhs)                       # coeff[k] multiplies n^(-k)
        # guards on the fit: it must reproduce s_n at other n, and the Lk = 0 values a_0 = -1, a_{-1} = lambda - 1/2
        for n in (150, 250, 1000):
            fit = a2 * n ** 2 + a1 * n + mp.fsum(coeff[kk] * mp.mpf(n) ** (-kk) for kk in range(order + 1))
            near(float(fit - mp_frequency_sum(c, lk, lam, n)), 0.0, 1e-12, f"Q5 fit of s_n at n = {n}, Lk = {lk}")
        if lk == 0:
            near(float(coeff[0]), -1.0, 1e-12, "Q5 a_0 at Lk = 0")
            near(float(coeff[1]), lam - 0.5, 1e-10, "Q5 a_{-1} at Lk = 0")
        a0, am1 = coeff[0], coeff[1]

        def remainder(n0: int) -> mp.mpf:
            """C = lim [ sum_{n<=N} s_n - a2 sum n^2 - a1 sum n - a0 N - a_{-1} H_N ], with the tail from the fit."""
            head = mp.fsum(mp_frequency_sum(c, lk, lam, n) - a2 * n ** 2 - a1 * n - a0 - am1 / n
                           for n in range(1, n0 + 1))
            tail = mp.fsum(coeff[kk] * mp.zeta(kk, n0 + 1) for kk in range(2, order + 1))
            return head + tail

        c_200, c_300 = remainder(200), remainder(300)
        near(float(c_200 - c_300), 0.0, 1e-10, f"Q5 stability of the finite remainder, Lk = {lk}")
        half0 = mp.mpf(float(table[lk][0].sum())) / 2
        big_n = 300
        direct = half0 + mp.fsum(mp_frequency_sum(c, lk, lam, n) for n in range(1, big_n + 1))
        asym = (half0 + a2 * mp.mpf(big_n) * (big_n + 1) * (2 * big_n + 1) / 6 + a1 * mp.mpf(big_n) * (big_n + 1) / 2
                + a0 * big_n + am1 * mp.harmonic(big_n) + c_300
                - mp.fsum(coeff[kk] * mp.zeta(kk, big_n + 1) for kk in range(2, order + 1)))
        near(float(direct - asym), 0.0, 1e-10, f"Q5 asymptotic form of the zero-point sum at N = 300, Lk = {lk}")
        label = "+-1" if lk else "0"
        print(f"Q5  Lk = {label}: s_n = a2 n^2 + a1 n + a0 + a_-1 / n + a_-2 / n^2 + ... with")
        print(f"      a2 = 2 sqrt(2 alpha_K / mu) / R^2 = {float(a2):.10f},  a1 = 2 sqrt(2 alpha_theta / nu) / R = "
              f"{float(a1):.10f}")
        print(f"      a0 = {float(a0):.10f},  a_-1 = {float(am1):.10f},  a_-2 = {float(coeff[2]):.10f}")
        print(f"      zero-point sum / hbar at mode cut-off N:  (a2/3) N^3 + ((a2 + a1)/2) N^2 + (a2/6 + a1/2 + a0) N"
              f" + a_-1 (ln N + gamma) + C_fin + o(1)")
        print(f"      = {float(a2 / 3):.6f} N^3 + {float((a2 + a1) / 2):.6f} N^2 + {float(a2 / 6 + a1 / 2 + a0):.6f} N"
              f" + {float(am1):.6f} ln N + {float(am1 * mp.euler + c_300 + half0):.6f}")
        print(f"      [C = {float(c_300):.8f}; (1/2) sum omega_0 = {float(half0):.8f}; check at N = 300: direct "
              f"{float(direct):.6f}, asymptotic with its O(1/N) tail {float(asym):.6f}]")
        print(f"      in terms of a wavenumber cut-off Lambda = N / R:  N^3 term = {float(a2 / 3 * radius ** 3 / (2 * math.pi * radius)):.6f}"
              f" Lambda^3 L,  a1 N^2 / 2 = {float(a1 / 2 * radius ** 2 / (2 * math.pi * radius)):.6f} Lambda^2 L,  "
              f"a2 N^2 / 2 = {float(a2 / 2 * radius ** 2):.6f} Lambda^2 (not times L)   (L = 2 pi R)")
    print("Q5  the coefficients of Lambda^3 L and Lambda^2 L are the same for Lk = 0 and Lk = +-1: "
          "sqrt(2 alpha_K / mu) / (3 pi) and sqrt(2 alpha_theta / nu) / (2 pi); at order Lambda^2 there is also the "
          "length-independent term sqrt(2 alpha_K / mu) Lambda^2 of the sharp mode cut-off, the same in both sectors")
    near(math.sqrt(2 * c.alpha_K / MU) / (3 * math.pi), 0.1061032954, 1e-9, "Q5 Lambda^3 coefficient")


# ---------------------------------------------------------------------------------------------------------------- Q6
def q6_wkb(c: circle.Coefficients, lam: float, n_points: int = 128, n_images: int = 60, rounds: int = 40) -> None:
    """An upper estimate of the least Jacobi action from X(+1) across the barrier, inside the circular family.

    The family is that of filament/barrier.py: a planar circle of radius R with the normal field a complex function
    psi(phi) in the parallel frame. On it the kinetic term of the note is (1/2) [2 pi mu R R_t^2 + nu R int |psi_t|^2
    dphi], so dl^2 = R [2 pi mu dR^2 + nu int |d psi|^2 dphi]. The path is a polygon of n_images states from X(+1)
    to the Lk = 0 circle; the part of it where F_C > E_1 is what counts. The polygon is improved by L-BFGS on the
    midpoint rule and re-spaced by arc length; the action reported is then integrated along the polygon with 40
    points per edge.
    """
    ring = Ring(c, lam, n_points)
    weight = ring.weight
    radius1, r0 = circle.equilibrium(c, 1, lam)
    e1 = circle.energy(c, 1, lam)
    start = np.concatenate([[radius1], r0 * np.cos(ring.phi), r0 * np.sin(ring.phi)])
    end = np.concatenate([[1.0], -np.ones(n_points), np.zeros(n_points)])
    near(ring.energy(start) - e1, 0.0, 1e-9, "Q6 the path does not start at X(+1)")
    if np.abs(ring.gradient(start)).max() > 1e-9:
        stop("Q6: the start of the path is not a critical point of the discretised family")
    if ring.energy(end) - e1 >= 0:
        stop("Q6: the end of the path is not below E_1")

    def excess(z: np.ndarray) -> float:
        """F_C - E_1 at the state z."""
        return ring.energy(z) - e1

    def action(path: np.ndarray, sub: int = 40) -> tuple[float, float, float]:
        """The Jacobi action along the polygon, the highest excess on it, and the length of its part with excess > 0."""
        total, top, length = 0.0, -math.inf, 0.0
        for k in range(len(path) - 1):
            d = path[k + 1] - path[k]
            for j in range(sub):
                z = path[k] + (j + 0.5) / sub * d
                u = excess(z)
                dl = math.sqrt(z[0] * (2 * math.pi * MU * d[0] ** 2 + NU * weight * (d[1:] ** 2).sum())) / sub
                top = max(top, u)
                if u > 0:
                    total += math.sqrt(2 * u) * dl
                    length += dl
        return total, top, length

    def respace(path: np.ndarray) -> np.ndarray:
        """The same polygon with its vertices at equal steps of kinetic arc length."""
        d = np.diff(path, axis=0)
        mid_r = (path[1:, 0] + path[:-1, 0]) / 2
        seg = np.sqrt(mid_r * (2 * math.pi * MU * d[:, 0] ** 2 + NU * weight * (d[:, 1:] ** 2).sum(axis=1)))
        s = np.concatenate([[0.0], np.cumsum(seg)])
        t = np.linspace(0.0, s[-1], n_images)
        out = np.array([np.interp(t, s, path[:, i]) for i in range(path.shape[1])]).T
        out[0], out[-1] = path[0], path[-1]
        return out

    def objective(x: np.ndarray, path: np.ndarray) -> tuple[float, np.ndarray]:
        """The midpoint-rule Jacobi action of the polygon with interior vertices x, and its gradient."""
        full = np.vstack([path[0], x.reshape(n_images - 2, -1), path[-1]])
        d = np.diff(full, axis=0)
        mid = (full[1:] + full[:-1]) / 2
        grad = np.zeros_like(full)
        total = 0.0
        for k in range(n_images - 1):
            u = excess(mid[k])
            q = 2 * math.pi * MU * d[k, 0] ** 2 + NU * weight * (d[k, 1:] ** 2).sum()
            b = math.sqrt(mid[k, 0] * q)
            if u <= 1e-12 or b == 0.0:
                continue
            a = math.sqrt(2 * u)
            total += a * b
            g_mid = ring.gradient(mid[k]) / a * b
            g_mid[0] += a * q / (2 * b)
            g_d = np.concatenate([[2 * math.pi * MU * d[k, 0]], NU * weight * d[k, 1:]]) * mid[k, 0] / b * a
            grad[k] += g_mid / 2 - g_d
            grad[k + 1] += g_mid / 2 + g_d
        return total, grad[1:-1].ravel()

    path = np.array([start + (end - start) * t for t in np.linspace(0.0, 1.0, n_images)])
    path[0], path[-1] = start, end
    first = action(path)
    bounds = ([(0.3, 4.0)] + [(None, None)] * (2 * n_points)) * (n_images - 2)
    best, best_path = first, path
    for _ in range(rounds):
        result = minimize(objective, path[1:-1].ravel(), args=(path,), jac=True, method="L-BFGS-B", bounds=bounds,
                          options={"maxiter": 1000})
        path = respace(np.vstack([path[0], result.x.reshape(n_images - 2, -1), path[-1]]))
        now = action(path)
        if now[0] < best[0]:
            best, best_path = now, path
    if np.abs(best_path[0] - start).max() > 0 or np.abs(best_path[-1] - end).max() > 0:
        stop("Q6: the ends of the path moved")
    barrier = json.loads((ROOT / "results" / "barrier.json").read_text(encoding="utf-8"))
    saddle_barrier, proved_bound = barrier["saddle"]["barrier"], barrier["lower_bound"]["barrier_cutoff"]
    if best[1] < proved_bound:
        stop(f"Q6: the path's highest excess {best[1]:.4f} is below the lower bound of Theorem 4.4, {proved_bound:.4f}")
    if not 2.0 < best[0] < first[0]:
        stop(f"Q6: the action {best[0]:.4f} is not below that of the straight path, {first[0]:.4f}, or is implausibly small")
    print(f"Q6  circular family, N = {n_points} points, {n_images} vertices, {rounds} rounds of L-BFGS and re-spacing")
    print(f"      straight path X(+1) -> X(0):  S = {first[0]:.3f}, highest F_C - E_1 = {first[1]:.3f}")
    print(f"      improved path:                S = {best[0]:.3f}, highest F_C - E_1 = {best[1]:.3f} "
          f"(saddle of the family: {saddle_barrier:.3f}), kinetic length under the barrier = {best[2]:.3f}")
    print(f"      so, within this family and with mu = nu = 1, the least action is at most about {best[0]:.2f} "
          f"(the action of one computed path, in floating point; no lower bound is computed)")
    print(f"      S scales as sqrt(kappa) when (mu, nu) -> kappa (mu, nu); WKB amplitude ~ exp(-S/hbar), "
          f"rate ~ exp(-2S/hbar)")


def main() -> None:
    """Run the six parts in order."""
    print("quantise.py: numbers for Part B of note.md; all conditional on an added kinetic term, a Lagrangian "
          "T - F_C and an external hbar")
    print(f"python {sys.version.split()[0]}, numpy {np.__version__}, scipy {scipy.__version__}, sympy "
          f"{sp.__version__}, mpmath {mp.__version__};  MU = {MU}, NU = {NU}")
    c, lam = declared()
    print(f"declared: alpha_T = {c.alpha_T}, alpha_K = {c.alpha_K}, alpha_theta = {c.alpha_theta}, lambda = {lam}, "
          f"alpha_ex = 0")
    q1_kinetic_form()
    table = q2_frequencies(c, lam)
    metric = q3_zero_modes(c, lam)
    q4_collective(metric)
    q5_zero_point(c, lam, table)
    q6_wkb(c, lam)
    print("all checks of quantise.py passed")


if __name__ == "__main__":
    main()
