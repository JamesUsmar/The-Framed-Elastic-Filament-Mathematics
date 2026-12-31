"""The shapes between the circle with Lk = 2 and the loop of Figure 12, for the website.

What it is for: ``explorations/buckled_shapes.py`` kept only the two ends of its descent. The site shows the shapes
between them, so this script runs the same descent again, from the same circle and the same first nudge, and keeps a
selection of the states it passes. They are the steps of one way of lowering the energy, in order. They are not a
motion, and another way of lowering the energy would pass other shapes.

What it reads: ``params/model.json`` and the recorded end, ``results/buckled_shape.json``. What it writes:
``explorations/2026-12-29-route-to-eight/route.json``: for each state its energy, writhe and twist, the polygon's
vertices and the field on its edges as vectors in space. How it is run (needs JAX, ``requirements-explore.txt``; a few
minutes): ``python explorations/route_to_eight.py``.

Guards. It stops with a ``GuardError``, and writes nothing, if the descent does not end at a critical point, if its
energy ever rises, if Wr + Tw leaves 2, or if its end is not the recorded shape of Figure 12, in energy and writhe.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "explorations"))

import buckled_shapes as earlier  # noqa: E402
from filament.buckled import Model, Settings, descend, discrete_circle, linking, unpack  # noqa: E402
from filament.framed_polygon import field  # noqa: E402
from filament.paths import GuardError, git_commit, write_json  # noqa: E402

OUT = ROOT / "explorations" / "2026-12-29-route-to-eight" / "route.json"
CASE, KEPT, AGREE = 0, 48, 1e-6          # the case of Figure 12 in the earlier list, the states kept, and how closely the end must match


def main() -> None:
    """Run the descent, check it and write the selection."""
    lk, lam, aex, mode = earlier.CASES[CASE]
    recorded = json.loads((ROOT / "results" / "buckled_shape.json").read_text())
    n = recorded["N"]
    model = Model(Settings(earlier.coefficients(), n=n))
    circle = discrete_circle(model, lk, lam, aex)
    _, vecs = model.reduced_spectrum(circle, lam, aex)
    trail: list = [circle]
    end, how = descend(model, circle + earlier.SETTINGS["nudge"]["value"] * math.sqrt(n) * vecs[:, mode], lam, aex, lk,
                       max_iter=4000, trail=trail)
    if how != "critical point":
        raise GuardError(f"the descent ended as {how!r}")
    energy = np.array([float(model.f(z, lam, aex)) for z in trail])
    if np.diff(energy).max() > 1e-9:
        raise GuardError("the energy rises on the way down")
    if abs(energy[-1] - recorded["energy"]) > AGREE or abs(linking(end, n)[0] - recorded["Wr"]) > AGREE:
        raise GuardError("the descent does not end at the recorded shape of Figure 12")
    moved = np.r_[0, np.cumsum([np.linalg.norm(b[:3 * n] - a[:3 * n]) for a, b in zip(trail, trail[1:])])]
    chosen = sorted({int(np.abs(moved - s).argmin()) for s in np.linspace(0, moved[-1], KEPT)} | {0, len(trail) - 1})
    states = []
    for k in chosen:
        x, psi = unpack(trail[k], n)
        wr, tw, total = linking(trail[k], n)
        if abs(total - lk) > 1e-6:
            raise GuardError(f"Wr + Tw = {total} at step {k}")
        states.append({"step": k, "energy": energy[k], "Wr": wr, "Tw": tw, "vertices": np.asarray(x).round(5).tolist(),
                       "field": field(np.asarray(x), np.asarray(psi)).round(5).tolist()})
    OUT.parent.mkdir(parents=True, exist_ok=True)
    write_json(OUT, {"case": recorded["case"], "Lk": lk, "N": n, "lambda": lam, "alpha_ex": aex, "steps": len(trail) - 1,
                     "states": states, "_ran_on": git_commit()})
    print(len(trail), "states,", len(states), "kept", [round(s["energy"], 3) for s in states[::6]])


if __name__ == "__main__":
    main()
