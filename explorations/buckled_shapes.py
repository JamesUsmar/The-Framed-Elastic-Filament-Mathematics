"""The exploration of 20 December 2026: shapes that the circles of Theorem 4.1 give way to when they buckle.

What it is for: the author asked on 20 December 2026 for the shapes after the Michell instability to be computed for
F_C (thread "Compute shapes after the circle buckles"). This script runs the computations of
``filament/buckled.py`` and writes their numbers and the final shapes into
``explorations/2026-12-20-buckled-shapes/``. Its record, with what the numbers do and do not show, is
``docs/reviews/2026-12-20-buckled-shapes.md``. Remark 4.2 names this script, but ``python -m filament build`` does not run it.

What it reads: params/model.json (alpha_T, alpha_K, alpha_theta, the paper's authored values). The other settings,
the numbers of vertices, the strengths of self-repulsion alpha_ex = 0.02 and 0.04 and the size of the first
nudge, are Claude's choices for the exploration (proposals, not the author's values); they are written into the
output beside the results.

What it writes: explorations/2026-12-20-buckled-shapes/<part>.json, one file per part, each with the commit it
ran on, descents/<name>.json for each descent, and shapes/<name>.json, the vertices and field of every final shape, for drawing later.

How it is run (needs JAX: pip install -r requirements-explore.txt):

    BUCKLED_OUT=<folder> writes elsewhere (so that the commit recorded is clean), to be copied in afterwards.

    python explorations/buckled_shapes.py thresholds
    python explorations/buckled_shapes.py onset
    python explorations/buckled_shapes.py saddles
    python explorations/buckled_shapes.py descent <i>     (one descent, i = 0 to 7, in a process of its own)
    python explorations/buckled_shapes.py descents        (runs those not yet run and gathers them)

Each part takes from a few minutes to about half an hour on four processor cores.

Guards: those of ``filament.buckled`` (Newton's method converged, Wr + Tw at its integer, |psi| away from zero,
the polygon circle near the closed form); a part that a guard stops writes what it found before it and the reason.
"""
from __future__ import annotations

import json
import os
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scipy.optimize import brentq  # noqa: E402

from filament import params  # noqa: E402
from filament.buckled import (BranchStopped, Model, Settings, descend, discrete_circle, follow,  # noqa: E402
                              linking, min_self_distance, unpack)
from filament.circle import Coefficients, equilibrium  # noqa: E402
from filament.paths import git_commit, write_json  # noqa: E402

OUT = Path(os.environ.get("BUCKLED_OUT", ROOT / "explorations" / "2026-12-20-buckled-shapes"))
SETTINGS = {
    "alpha_ex_values": {"value": [0.0, 0.02, 0.04], "source": "proposed: Claude, 20 Dec 2026, below the threshold "
                        "0.0567 above which the Lk = 2 circle has no upper loss of stability (Remark 4.2)"},
    "nudge": {"value": 0.05, "source": "proposed: Claude; the first step off the circle, times sqrt(N)"},
}


def coefficients() -> Coefficients:
    """alpha_T, alpha_K and alpha_theta from the paper's parameter record."""
    m = params.model()
    return Coefficients(m["alpha_T"], m["alpha_K"], m["alpha_theta"])


def downhill(model: Model, z, lam, aex) -> int:
    """The number of downhill directions of the Hessian outside the symmetries."""
    vals, _ = model.reduced_spectrum(z, lam, aex)
    return int(np.sum(vals < -1e-9))


def circle_index(model: Model, lk, lam, aex) -> int:
    """The number of downhill directions of the polygon circle with winding lk."""
    return downhill(model, discrete_circle(model, lk, lam, aex), lam, aex)


def bisect(fun, a, b, steps=40):
    """The point in [a, b] where the integer-valued fun changes from its value at a, by bisection."""
    fa = fun(a)
    for _ in range(steps):
        mid = 0.5 * (a + b)
        if fun(mid) == fa:
            a = mid
        else:
            b = mid
    return 0.5 * (a + b)


def michell_margin(c: Coefficients, lk, lam, aex, n):
    """[k(n - 1/n) + h][k n + h] - (alpha_theta r0^2 Lk)^2, with h = pi R alpha_ex / 3: the proof of Theorem 4.1."""
    radius, r0 = equilibrium(c, lk, lam)
    h = math.pi * radius * aex / 3
    return (c.alpha_K * (n - 1 / n) + h) * (c.alpha_K * n + h) - (c.alpha_theta * r0 ** 2 * lk) ** 2


def save_shape(name, z, n, lam, aex, how):
    """Write a final shape's vertices and field to shapes/<name>.json."""
    x, psi = unpack(z, n)
    write_json(OUT / "shapes" / f"{name}.json", {
        "lambda": lam, "alpha_ex": aex, "how_it_ended": how, "vertices": np.asarray(x).round(10).tolist(),
        "psi_real": np.real(np.asarray(psi)).round(10).tolist(), "psi_imag": np.imag(np.asarray(psi)).round(10).tolist()})


def part_thresholds():
    """Thresholds of the polygon circles against the closed forms of Theorem 4.1, at N = 64 and 128, extrapolated."""
    c = coefficients()
    out = {"lk2_lambda": {}, "lk3_alpha_ex_at_lambda_20": {}, "index_at_lambda_20": {}}
    for aex in SETTINGS["alpha_ex_values"]["value"]:
        rows = {}
        for n in (64, 128):
            model = Model(Settings(c, n=n))
            low = bisect(lambda lam: circle_index(model, 2, lam, aex), 3.9, 5.0)
            high = bisect(lambda lam: circle_index(model, 2, lam, aex), 5.0, 40.0)
            rows[n] = (low, high)
        theory_high = brentq(lambda lam: michell_margin(c, 2, lam, aex, 2), 4.0, 200.0)
        out["lk2_lambda"][str(aex)] = {
            "low_N64": rows[64][0], "low_N128": rows[128][0], "low_extrapolated": (4 * rows[128][0] - rows[64][0]) / 3,
            "high_N64": rows[64][1], "high_N128": rows[128][1],
            "high_extrapolated": (4 * rows[128][1] - rows[64][1]) / 3, "high_closed_form": theory_high}
    for mode in (2, 3):
        rows = {}
        for n in (128, 256):
            model = Model(Settings(c, n=n))
            target = 2 if mode == 2 else 4
            rows[n] = bisect(lambda a: min(circle_index(model, 3, 20.0, a), target) >= target, 0.0, 0.4, steps=25)
        theory = brentq(lambda a: michell_margin(c, 3, 20.0, a, mode), 0.0, 1.0)
        out["lk3_alpha_ex_at_lambda_20"][f"n{mode}"] = {
            "N128": rows[128], "N256": rows[256], "extrapolated": (4 * rows[256] - rows[128]) / 3,
            "closed_form": theory}
    for n in (64, 128, 256):
        model = Model(Settings(c, n=n))
        out["index_at_lambda_20"][str(n)] = {str(lk): circle_index(model, lk, 20.0, 0.0) for lk in (0, 1, 2, 3)}
    return out


def part_onset():
    """Whether the Lk = 2 circle gives way gently or suddenly: the family leaving it at the top of its window."""
    c = coefficients()
    model = Model(Settings(c, n=128))
    out = {}
    for aex in SETTINGS["alpha_ex_values"]["value"]:
        lam_c = bisect(lambda lam: circle_index(model, 2, lam, aex), 5.0, 40.0)
        zc = discrete_circle(model, 2, lam_c, aex)
        vals, vecs = model.reduced_spectrum(zc, lam_c, aex)
        try:
            pts = follow(model, zc, lam_c, aex, "lam", vecs[:, 0], 0.03, 14, lambda p: p.amplitude > 0.15, 2, zc,
                         pin=vecs[:, 1], pin_steps=3, max_ds=0.05)
            reason = "amplitude 0.15 reached"
        except BranchStopped as stopped:
            pts, reason = stopped.points, stopped.reason
        amp = np.array([p.amplitude for p in pts])
        dlam = np.array([p.param - lam_c for p in pts])
        sel = amp < 0.08
        coef = float(np.sum(dlam[sel] * amp[sel] ** 2) / np.sum(amp[sel] ** 4)) if sel.any() else float("nan")
        out[str(aex)] = {"lambda_c": lam_c, "points": [[p.param, p.amplitude, p.energy, p.index, p.wr] for p in pts],
                         "coefficient_dlambda_over_amplitude_squared": coef,
                         "gives_way": "suddenly (subcritical)" if coef < 0 else "gently (supercritical)",
                         "ended": reason}
    return out


def part_saddles():
    """The family leaving the Lk = 2 circle followed down through its stability window, alpha_ex = 0, N = 64 and 128."""
    c = coefficients()
    out = {}
    for n, max_ds in ((64, 0.3), (128, 0.3)):
        model = Model(Settings(c, n=n))
        lam_c = bisect(lambda lam: circle_index(model, 2, lam, 0.0), 5.0, 40.0)
        zc = discrete_circle(model, 2, lam_c, 0.0)
        _, vecs = model.reduced_spectrum(zc, lam_c, 0.0)
        try:
            pts = follow(model, zc, lam_c, 0.0, "lam", vecs[:, 0], 0.05, 300, lambda p: p.param < 4.0, 2, zc,
                         pin=vecs[:, 1], pin_steps=3, max_ds=max_ds)
            reason = "lambda 4.0 reached"
        except BranchStopped as stopped:
            pts, reason = stopped.points, stopped.reason
        rows = []
        for p in pts:
            try:
                e_circle = float(model.f(discrete_circle(model, 2, p.param, 0.0), p.param, 0.0))
            except Exception:  # noqa: BLE001 - the circle need not exist below lambda = 3.84
                e_circle = float("nan")
            rows.append([p.param, p.energy, p.energy - e_circle, p.index, p.wr, p.tw, p.amplitude, p.min_dist])
        out[str(n)] = {"lambda_c": lam_c, "columns": ["lambda", "energy", "energy above circle", "downhill directions",
                                                      "Wr", "Tw", "amplitude", "least self-distance"],
                       "rows": rows, "ended": reason}
        if pts:
            save_shape(f"saddle_lk2_N{n}_lambda{pts[-1].param:.2f}", pts[-1].z, n, pts[-1].param, 0.0, "saddle")
    return out


CASES = [(2, 20.0, 0.02, 0), (2, 25.0, 0.04, 0), (2, 20.0, 0.0, 0),
         (3, 20.0, 0.02, 0), (3, 20.0, 0.002, 0), (3, 20.0, 0.002, 2), (3, 20.0, 0.0, 0), (3, 20.0, 0.0, 2)]


def case_name(lk, lam, aex, mode) -> str:
    """The name of one descent: winding, lambda, alpha_ex and the mode it was nudged along."""
    return f"lk{lk}_lambda{lam:g}_aex{aex:g}_mode{'n2' if mode == 0 else 'n3'}"


def descent_case(i: int) -> dict:
    """One descent of CASES (N = 128): the circle nudged along an unstable mode, the energy lowered until it stops."""
    lk, lam, aex, mode = CASES[i]
    n = 128
    model = Model(Settings(coefficients(), n=n))
    zc = discrete_circle(model, lk, lam, aex)
    vals, vecs = model.reduced_spectrum(zc, lam, aex)
    z0 = zc + SETTINGS["nudge"]["value"] * math.sqrt(n) * vecs[:, mode]
    row = {"circle_energy": float(model.f(zc, lam, aex)), "circle_eigenvalue_used": float(vals[mode]),
           "_ran_on": git_commit()}
    try:
        z, how = descend(model, z0, lam, aex, lk, max_iter=4000)
    except BranchStopped as stopped:
        row["ended"] = stopped.reason
        return row
    wr, tw, lk_sum = linking(z, n)
    x, psi = unpack(z, n)
    x = np.asarray(x)
    row.update({"energy": float(model.f(z, lam, aex)), "ended": how,
                "downhill_directions": downhill(model, z, lam, aex) if how == "critical point" else None,
                "Wr": wr, "Tw": tw, "Wr_plus_Tw": lk_sum, "least_self_distance": min_self_distance(z, n),
                "least_abs_psi": float(np.min(np.abs(np.asarray(psi)))),
                "length": float(np.sum(np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1))),
                "principal_spreads": np.linalg.svd(x - x.mean(axis=0), compute_uv=False).round(6).tolist()})
    save_shape(case_name(*CASES[i]), z, n, lam, aex, how)
    return row


def part_descents():
    """Every descent of CASES, each run in a process of its own (``descent <i>``) and gathered here."""
    out = {}
    for i, case in enumerate(CASES):
        path = OUT / "descents" / f"{case_name(*case)}.json"
        if not path.exists():
            write_json(path, descent_case(i))
        out[case_name(*case)] = json.loads(path.read_text())
    return out


PARTS = {"thresholds": part_thresholds, "onset": part_onset, "saddles": part_saddles, "descents": part_descents}


def main(argv):
    """Run the named parts and write each one's JSON."""
    if argv[:1] == ["descent"]:
        i = int(argv[1])
        write_json(OUT / "descents" / f"{case_name(*CASES[i])}.json", descent_case(i))
        return
    for name in argv or list(PARTS):
        data = PARTS[name]()
        data["_ran_on"] = git_commit()
        data["_settings"] = SETTINGS
        write_json(OUT / f"{name}.json", data)
        print(f"wrote explorations/2026-12-20-buckled-shapes/{name}.json")


if __name__ == "__main__":
    main(sys.argv[1:])
