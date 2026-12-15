"""Independent check of Part B of ../note.md: kinetic form, frequencies and zero-mode inertias from first principles.

What it is for: the adversarial verification of obstruction 2. It does NOT use filament/minimality.py or the
attempt's quantise.py. It builds F_C (alpha_ex = 0) and the kinetic term (M1) of the note directly in R^3 on a
spectral grid, in the frame-free forms
    F = int [ a_T + a_K |K|^2 + a_th (|d_s v|^2 - (d_s v . T)^2) + lam/4 (|v|^2 - 1)^2 ] ds,
    T = 1/2 int [ mu |g_t - (g_t.T)T|^2 + nu |P_perp( v_t - (g_t.T) d_s v )|^2 ] ds      (normal gauge),
maps the chart (u, w, rho, theta) of Proposition 4.5 into (gamma, v), and takes second differences of F and the
exact quadratic form of T along the eight real directions of each Fourier mode n. The generalised eigenvalues give
the frequencies, which are compared with the table of note.md B2; the kinetic form on rigid motions (built as true
rigid motions of R^3, not in the chart) is compared with the closed forms of note.md B4.

Reads: nothing. Writes: its report to standard output. Run: python verify_b_modes.py   (about a minute; numpy, scipy)
Guards: stops with SystemExit when a number of the note is not reproduced to the stated tolerance.
"""
import math
import sys

import numpy as np
import scipy.linalg as sl

A_T = A_K = A_TH = 0.5
LAM = 20.0
MU = NU = 1.0
N = 96
PHI = 2 * np.pi * np.arange(N) / N
WAVE = np.fft.fftfreq(N, 1 / N)
W = 2 * np.pi / N


def stop(msg):
    sys.exit("VERIFY FAILED: " + msg)


def dphi(f):
    """Spectral derivative along the first axis."""
    return np.real(np.fft.ifft(1j * WAVE[:, None] * np.fft.fft(f, axis=0), axis=0))


def equilibrium(lk):
    """R_*, r_0 from equation (16) of the paper."""
    b = A_K + A_TH * lk ** 2
    disc = b * b - 12 * A_T * A_TH ** 2 * lk ** 4 / LAM
    r2 = (b + math.sqrt(disc)) / (2 * A_T)
    return math.sqrt(r2), math.sqrt(1 - 2 * A_TH * lk ** 2 / (LAM * r2))


def chart(x, lk):
    """(gamma, v) in R^3 from chart coordinates x = (u, w, rho, theta), each an array on the grid."""
    radius, r0 = equilibrium(lk)
    u, w, rho, th = x
    g = radius * np.stack([(1 + u) * np.cos(PHI), (1 + u) * np.sin(PHI), w], axis=1)
    dg = dphi(g)
    t = dg / np.linalg.norm(dg, axis=1)[:, None]
    ez = np.array([0.0, 0.0, 1.0])
    e2 = ez[None, :] - t[:, 2:3] * t
    e2 /= np.linalg.norm(e2, axis=1)[:, None]
    e1 = np.cross(t, e2)
    ang = lk * PHI + th
    v = (r0 + rho)[:, None] * (np.cos(ang)[:, None] * e1 + np.sin(ang)[:, None] * e2)
    return g, v


def energy(g, v):
    """F_C at alpha_ex = 0, frame-free."""
    dg = dphi(g)
    sp = np.linalg.norm(dg, axis=1)
    t = dg / sp[:, None]
    k = dphi(t) / sp[:, None]
    dv = dphi(v) / sp[:, None]
    cov2 = (dv ** 2).sum(1) - ((dv * t).sum(1)) ** 2
    dens = A_T + A_K * (k ** 2).sum(1) + A_TH * cov2 + LAM / 4 * ((v ** 2).sum(1) - 1) ** 2
    return float((dens * sp).sum() * W)


def kinetic_pair(g, v, gt1, vt1, gt2, vt2):
    """The bilinear form of (M1) at (g, v) on two velocities given as material derivatives (g_t, v_t)."""
    dg = dphi(g)
    sp = np.linalg.norm(dg, axis=1)
    t = dg / sp[:, None]
    dsv = dphi(v) / sp[:, None]

    def parts(gt, vt):
        tang = (gt * t).sum(1)
        gn = gt - tang[:, None] * t
        vn = vt - tang[:, None] * dsv            # normal gauge: remove the sliding along the curve
        vn = vn - (vn * t).sum(1)[:, None] * t   # covariant: remove the tangential part
        return gn, vn

    g1, v1 = parts(gt1, vt1)
    g2, v2 = parts(gt2, vt2)
    return float(((MU * (g1 * g2).sum(1) + NU * (v1 * v2).sum(1)) * sp).sum() * W)


def chart_velocity(direction, lk, h=1e-6):
    """Material velocity (g_t, v_t) of the chart map along a chart direction, by central differences."""
    gp, vp = chart(h * direction, lk)
    gm, vm = chart(-h * direction, lk)
    return (gp - gm) / (2 * h), (vp - vm) / (2 * h)


def mode_directions(n):
    """The real chart directions of Fourier mode n: cos and sin in each of (u, w, rho, theta)."""
    out = []
    for comp in range(4):
        for f in ([np.ones(N)] if n == 0 else [np.cos(n * PHI), np.sin(n * PHI)]):
            d = np.zeros((4, N))
            d[comp] = f
            out.append(d)
    return out


def mode_frequencies(n, lk, h=2e-4):
    dirs = mode_directions(n)
    m = len(dirs)
    g0, v0 = chart(np.zeros((4, N)), lk)
    e0 = energy(g0, v0)
    hess = np.zeros((m, m))
    for i in range(m):
        for j in range(i, m):
            if i == j:
                ep = energy(*chart(h * dirs[i], lk))
                em = energy(*chart(-h * dirs[i], lk))
                hess[i, i] = (ep - 2 * e0 + em) / h ** 2
            else:
                pp = energy(*chart(h * (dirs[i] + dirs[j]), lk))
                pm = energy(*chart(h * (dirs[i] - dirs[j]), lk))
                mp_ = energy(*chart(h * (-dirs[i] + dirs[j]), lk))
                mm = energy(*chart(-h * (dirs[i] + dirs[j]), lk))
                hess[i, j] = hess[j, i] = (pp - pm - mp_ + mm) / (4 * h ** 2)
    vel = [chart_velocity(d, lk) for d in dirs]
    mass = np.array([[kinetic_pair(g0, v0, *vel[i], *vel[j]) for j in range(m)] for i in range(m)])
    # T = 1/2 q' M q', F = F0 + 1/2 q H q
    w2 = sl.eigh(hess, mass, eigvals_only=True)
    w2[np.abs(w2) < 2e-5] = 0.0
    if w2.min() < 0:
        stop(f"negative squared frequency {w2.min()} at n = {n}, Lk = {lk}")
    return np.sqrt(w2), mass


NOTE_TABLE = {
    0: {0: [0, 0, 1.000000, 6.324555], 1: [0, 0, 1.414214, 6.403124], 2: [1.669999, 3.000000, 4.148627, 6.633250],
        3: [2.809279, 7.000000, 8.000000, 9.061344], 4: [3.864975, 7.483315, 15.000000, 16.033152]},
    1: {0: [0, 0, 0.706851, 6.244512], 1: [0, 0, 0.981019, 6.288405], 2: [0.806222, 1.731889, 2.220597, 6.418776],
        3: [1.866179, 3.712530, 4.969832, 6.637878], 4: [2.662413, 6.715391, 7.115896, 8.809154]},
}


def check_frequencies():
    worst = 0.0
    for lk in (0, 1, -1):
        radius, r0 = equilibrium(lk)
        for n in range(5):
            freq, mass = mode_frequencies(n, lk)
            got = freq if n == 0 else freq[::2]          # each frequency is doubled for n >= 1
            if n >= 1 and np.abs(freq[::2] - freq[1::2]).max() > 2e-3:
                stop(f"frequencies of n = {n}, Lk = {lk} are not doubly degenerate: {freq}")
            want = np.array(NOTE_TABLE[abs(lk)][n])
            err = np.abs(got - want).max()
            worst = max(worst, err)
            # the mass matrix against Lemma B1: pi (2 pi for n = 0) R diag(mu R^2, mu R^2, nu, nu r0^2)
            diag = radius * np.array([MU * radius ** 2, MU * radius ** 2, NU, NU * r0 ** 2])
            want_m = np.diag(np.repeat(diag, 1 if n == 0 else 2)) * (2 * np.pi if n == 0 else np.pi)
            merr = np.abs(mass - want_m).max()
            print(f"  Lk = {lk:+d} n = {n}: omega = " + " ".join(f"{x:.6f}" for x in got)
                  + f"   |diff from note| = {err:.1e}; |mass - Lemma B1| = {merr:.1e}")
            if err > 5e-4:
                stop(f"note's frequencies not reproduced at n = {n}, Lk = {lk}: {got} vs {want}")
            if merr > 1e-6:
                stop(f"Lemma B1 mass matrix not reproduced at n = {n}, Lk = {lk}")
    print(f"frequencies of note.md B2 reproduced from first principles; worst difference {worst:.1e}")


def check_rigid_inertias():
    """Kinetic form (M1) on true rigid motions of R^3 and the phase rotation, against the closed forms of B4."""
    for lk in (0, 1, -1):
        radius, r0 = equilibrium(lk)
        g, v = chart(np.zeros((4, N)), lk)
        dg = dphi(g)
        t = dg / np.linalg.norm(dg, axis=1)[:, None]
        ex, ey, ez = np.eye(3)
        zero = np.zeros_like(g)

        def trans(a):
            return np.tile(a, (N, 1)), zero

        def rot(a):
            return np.cross(a[None, :], g), np.cross(a[None, :], v)

        phase = (zero, np.cross(t, v))          # d/d theta of a rotation of v in the normal plane (e1 -> e2 sense)
        k = lambda a, b: kinetic_pair(g, v, *a, *b)   # noqa: E731
        got = {
            "M_z": k(trans(ez), trans(ez)), "M_par": k(trans(ex), trans(ex)), "M_par_y": k(trans(ey), trans(ey)),
            "I_perp": k(rot(ex), rot(ex)), "g": k(trans(ex), rot(ex)), "g_cross": k(trans(ex), rot(ey)),
            "I_theta": k(phase, phase), "I_33": k(rot(ez), rot(ez)), "I_3theta": k(rot(ez), phase),
            "M_zx": k(trans(ez), trans(ex)), "tz_rot": k(trans(ez), rot(ex)),
        }
        want = {
            "M_z": 2 * np.pi * MU * radius, "M_par": np.pi * (MU * radius + NU * r0 ** 2 * lk ** 2 / radius),
            "M_par_y": np.pi * (MU * radius + NU * r0 ** 2 * lk ** 2 / radius),
            "I_perp": np.pi * (MU * radius ** 3 + NU * r0 ** 2 * radius),
            "I_theta": 2 * np.pi * NU * r0 ** 2 * radius,
            "I_33": lk ** 2 * 2 * np.pi * NU * r0 ** 2 * radius,       # from (theta_t - Lk Omega_3)^2
            "g_cross": 0.0, "M_zx": 0.0, "tz_rot": 0.0,
        }
        for key, val in want.items():
            if abs(got[key] - val) > 1e-9:
                stop(f"Lk = {lk}: {key} = {got[key]} but the note's closed form gives {val}")
        if abs(abs(got["g"]) - np.pi * NU * r0 ** 2 * abs(lk)) > 1e-9:
            stop(f"Lk = {lk}: |g| = {abs(got['g'])} not pi nu r0^2 |Lk|")
        if abs(abs(got["I_3theta"]) - abs(lk) * want["I_theta"]) > 1e-9:
            stop(f"Lk = {lk}: rotation-phase coupling {got['I_3theta']} not Lk I_theta in size")
        i_eff = got["I_perp"] - got["g"] ** 2 / got["M_par"]
        print(f"  Lk = {lk:+d}: M_z = {got['M_z']:.6f} M_par = {got['M_par']:.6f} I_perp = {got['I_perp']:.6f} "
              f"g = {got['g']:+.6f} I_theta = {got['I_theta']:.6f} I_eff = {i_eff:.6f}; "
              f"I_33 = {got['I_33']:.6f}, I_3theta = {got['I_3theta']:+.6f} "
              f"(isotropy: I_33 I_theta - I_3theta^2 = {got['I_33'] * got['I_theta'] - got['I_3theta'] ** 2:.1e})")
    print("inertias of note.md B4 reproduced from true rigid motions of R^3 (sign of g and of the "
          "rotation-phase coupling are conventions)")


if __name__ == "__main__":
    print("verify_b_modes.py: first-principles check of note.md B1, B2, B4 (no use of filament/minimality.py)")
    for lk in (0, 1):
        print(f"  equilibrium Lk = {lk}: R, r0 = {equilibrium(lk)}")
    check_rigid_inertias()
    check_frequencies()
    print("all checks of verify_b_modes.py passed")
