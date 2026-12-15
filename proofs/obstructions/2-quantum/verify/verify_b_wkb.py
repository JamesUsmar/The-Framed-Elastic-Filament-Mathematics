"""Independent re-evaluation of the Jacobi action of the path of ../quantise.py Q6 (note.md B5).

What it is for: the adversarial verification of obstruction 2. The note reports S of about 3.75 for one optimised
path in the planar circular family and calls it an upper estimate of that family's least action. An upper estimate
needs only (i) a genuine path from X(+1) to beyond the barrier and (ii) an accurate integral along it. This script
obtains the attempt's path (by running the body of its q6_wkb with one added line that returns the path; the
attempt's file is not changed), saves it to wkb_path.npy, and then re-evaluates with its OWN energy and metric:
  - the energy of the circular family written afresh with FFT derivatives,
        F = 2 pi (a_T R + a_K / R) + int [ a_th |psi'|^2 / R + lam R (|psi|^2 - 1)^2 / 4 ] dphi ;
  - the continuum energy of the same band-limited psi on a 4-times finer grid (the 128-point sum of the quartic
    term is not exact for a trigonometric polynomial of degree 63);
  - the kinetic length dl^2 = R [2 pi mu dR^2 + nu int |d psi|^2 dphi] (exact on the grid for band-limited psi);
  - Gauss-Legendre quadrature with 8 nodes on each of 400 sub-intervals per edge on the edges under the barrier
    (coarser elsewhere), and the action up to the FIRST exit from F > E_1 as well as over all of F > E_1;
  - whether the path meets psi = 0 (it must, to change Lk) and the winding number of psi along it.
Reads: ../quantise.py, params/model.json, filament/. Writes: wkb_path.npy beside this file; standard output.
Run: python verify_b_wkb.py   (about four minutes the first time; reuses wkb_path.npy afterwards)
Guards: SystemExit if the path does not start at X(+1), does not end with Lk = 0 below E_1, or if the
re-evaluated action differs from the note's 3.75 by more than 0.05.
"""
import importlib.util
import inspect
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT))
A_T = A_K = A_TH = 0.5
LAM = 20.0
MU = NU = 1.0


def stop(msg):
    sys.exit("VERIFY FAILED: " + msg)


def get_path():
    target = HERE / "wkb_path.npy"
    if target.exists():
        return np.load(target)
    spec = importlib.util.spec_from_file_location("attempt_quantise", HERE.parent / "quantise.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    src = inspect.getsource(mod.q6_wkb).replace("def q6_wkb(", "def q6_capture(", 1)
    src = src.rstrip() + "\n    return best_path\n"
    exec(compile(src, "q6_capture", "exec"), mod.__dict__)
    c, lam = mod.declared()
    path = mod.__dict__["q6_capture"](c, lam)
    np.save(target, path)
    return path


def refine(psi, factor=4):
    """The same trigonometric polynomial on a grid factor times finer."""
    n = len(psi)
    f = np.fft.fft(psi)
    big = np.zeros(n * factor, dtype=complex)
    half = n // 2
    big[:half] = f[:half]
    big[-half + 1:] = f[-half + 1:]
    big[half] = f[half] / 2
    big[-half] = f[half] / 2
    return np.fft.ifft(big) * factor


def energy(radius, psi, fine=True):
    """F of the circular family for complex psi on a uniform grid; with fine, on the 4-times refined grid."""
    if fine:
        psi = refine(psi)
    n = len(psi)
    wave = np.fft.fftfreq(n, 1 / n)
    dpsi = np.fft.ifft(1j * wave * np.fft.fft(psi))
    w = 2 * np.pi / n
    return float(2 * np.pi * (A_T * radius + A_K / radius)
                 + w * (A_TH * (np.abs(dpsi) ** 2).sum() / radius + LAM * radius / 4 * ((np.abs(psi) ** 2 - 1) ** 2).sum()))


def winding(psi):
    ph = np.unwrap(np.angle(refine(psi, 8)))
    return (ph[-1] - ph[0] + np.angle(refine(psi, 8)[0] / refine(psi, 8)[-1])) / (2 * np.pi)


def main():
    print("verify_b_wkb.py: independent re-evaluation of the action of the path of quantise.py Q6")
    path = get_path()
    n = (path.shape[1] - 1) // 2
    radii = path[:, 0]
    psis = path[:, 1:n + 1] + 1j * path[:, n + 1:]
    b = 1.0
    r1 = math.sqrt((b + math.sqrt(b * b - 12 * 0.5 * 0.25 / LAM)) / 1.0)
    r0 = math.sqrt(1 - 1 / (LAM * r1 * r1))
    e1 = 2 * math.pi * (A_T * r1 + (A_K + A_TH * r0 * r0) / r1 + LAM * r1 / 4 * (r0 * r0 - 1) ** 2)
    phi = 2 * np.pi * np.arange(n) / n
    if abs(radii[0] - r1) > 1e-9 or np.abs(psis[0] - r0 * np.exp(1j * phi)).max() > 1e-9:
        stop("the path does not start at X(+1)")
    if abs(energy(radii[0], psis[0]) - e1) > 1e-9:
        stop("my energy of X(+1) is not E_1")
    if abs(radii[-1] - 1) > 0 or np.abs(psis[-1] + 1).max() > 0 or energy(radii[-1], psis[-1]) >= e1:
        stop("the path does not end at the Lk = 0 circle below E_1")
    wind = [winding(p) for p in psis]
    min_mod = [np.abs(refine(p, 8)).min() for p in psis]
    print(f"  {len(path)} vertices, N = {n}; winding number of psi at the vertices: first {wind[0]:+.3f}, last "
          f"{wind[-1]:+.3f}; smallest |psi| over all vertices = {min(min_mod):.4f} at vertex {int(np.argmin(min_mod))}")
    if round(wind[0]) != 1 or round(wind[-1]) != 0:
        stop("the path does not join winding 1 to winding 0")
    nodes, weights = np.polynomial.legendre.leggauss(8)
    w = 2 * np.pi / n
    vertex_excess = [energy(radii[k], psis[k]) - e1 for k in range(len(path))]

    def integrate(fine):
        total_all, total_first, top, length, exited = 0.0, 0.0, -math.inf, 0.0, False
        for k in range(len(path) - 1):
            d_r, d_psi = radii[k + 1] - radii[k], psis[k + 1] - psis[k]
            q = 2 * math.pi * MU * d_r ** 2 + NU * w * (np.abs(d_psi) ** 2).sum()
            near_barrier = max(vertex_excess[k], vertex_excess[k + 1]) > -0.5
            sub = 400 if near_barrier else 4
            for j in range(sub):
                for x, wt in zip(nodes, weights):
                    t = (j + (x + 1) / 2) / sub
                    radius = radii[k] + t * d_r
                    u = energy(radius, psis[k] + t * d_psi, fine) - e1
                    top = max(top, u)
                    dl = math.sqrt(radius * q) * wt / (2 * sub)
                    if u > 0:
                        total_all += math.sqrt(2 * u) * dl
                        length += dl
                        if not exited:
                            total_first += math.sqrt(2 * u) * dl
                    elif total_first > 1e-6:
                        exited = True
        return total_all, total_first, top, length

    for fine in (False, True):
        s_all, s_first, top, length = integrate(fine)
        print(f"  {'continuum energy of the band-limited path (4x grid)' if fine else 'energy on the 128-point grid'}: "
              f"S over all of F > E_1 = {s_all:.4f}; S up to the first exit = {s_first:.4f}; highest F - E_1 = {top:.4f}; "
              f"kinetic length under the barrier = {length:.4f}")
        if abs(s_all - 3.75) > 0.05 or s_first > s_all + 1e-9:
            stop(f"the action {s_all} does not reproduce the note's 3.75")
    print("  the note's S of about 3.75 is the action of a genuine path of the circular family joining winding 1 to "
          "winding 0; it is an upper estimate of that family's least action and nothing more")
    print("all checks of verify_b_wkb.py passed")


if __name__ == "__main__":
    main()
