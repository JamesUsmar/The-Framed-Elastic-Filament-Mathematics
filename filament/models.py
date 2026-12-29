"""The website's illustrative and nudged shapes, computed once and stored, so that the site's build needs no Blender.

What it is for: seven screens of the explainer site draw shapes that the paper's figures draw. This module takes each
from the script of its figure, or computes it with the paper's code, checks it, and writes ``site/models.json``, which
``filament/website.py`` reads. How it is run: ``python -m filament.models``. It needs ``requirements-render.txt``,
because the figures' scripts import Blender's module; it renders nothing.

What it reads: the shapes of Figures 1, 3, 7 and 18 from ``figures/``; ``params/model.json``; ``filament/circle.py`` and
``filament/hessian.py`` for the nudged rings. What it writes: ``site/models.json``, with the SHA-256 of every file it
used, so that the site's build stops when one of them has changed.

The shapes:

* ``bend``: a ring with one turn, stretched and bent towards a figure of eight without crossing itself. Its writhe and
  twist are computed at every step and must add to 1. An illustration, as Figure 5 is.
* ``object``, ``costs``, ``knots`` and ``cages``: Figures 1, 3, 7 and 18, with fewer points.
* ``nudges``: the circles with one and two turns, moved along the least stable direction of their bending mode n = 2,
  with the change of energy at each amount, measured on the shape itself and not from the second variation.
"""
from __future__ import annotations

import hashlib
import json
import sys

import numpy as np

from . import circle, hessian, params
from .paths import GuardError, ROOT

OUT = ROOT / "site" / "models.json"
SOURCES = ["figures/fig01_framed_filament.py", "figures/fig03_five_costs.py", "figures/fig07_knot_classes.py",
           "figures/fig18_twisted_cages.py", "figures/geometry.py", "filament/models.py", "filament/circle.py",
           "filament/hessian.py", "params/model.json"]
BENDS, POINTS = 33, 480                 # the steps of the bending, and the points its writhe is computed with
STRETCH, ACROSS, APART = 0.30, 0.55, 0.20         # the last shape: how much longer, how wide a figure of eight, half its gap
MOST, AMOUNTS = 0.18, 13                # the largest nudge, a fraction of the radius drawn large to be seen, and how many are measured
LINKED = 0.01                           # how closely writhe and twist must add to a whole number


def stamp() -> dict[str, str]:
    """The SHA-256 of every file the shapes come from, with line endings made one, so that a checkout does not change it."""
    return {name: hashlib.sha256((ROOT / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() for name in SOURCES}


def thin(values: np.ndarray, count: int) -> list:
    """Every so many rows of an array, so that ``count`` are left, rounded for the page."""
    if len(values) % count:
        raise GuardError(f"{len(values)} points cannot be thinned to {count}")
    return (np.round(values[::len(values) // count], 4) + 0.0).tolist()


def bend(geometry) -> list[dict]:
    """The ring with one turn as it is stretched and bent. Stops unless its writhe and twist add to 1 at every step."""
    phi, out = geometry.angles(POINTS), []
    for t in np.linspace(0, 1, BENDS):
        curve = np.stack([(1 - t) * np.cos(phi) - geometry.hand() * t * ACROSS * np.sin(2 * phi),
                          (1 + STRETCH * t) * np.sin(phi), t * APART * np.cos(phi)], axis=1)
        _, a, b = geometry.transport_frames(curve)
        found = []
        for k in range(-3, 4):
            psi = k * phi + np.pi
            field = np.cos(psi)[:, None] * a + np.sin(psi)[:, None] * b
            writhe, twist = geometry.writhe(curve), geometry.twist(curve, field)
            if abs(writhe + twist - 1) < LINKED:
                found.append((field, writhe, twist))
        if len(found) != 1:
            raise GuardError(f"{len(found)} fields give the bent ring one turn at t = {t:.2f}")
        field, writhe, twist = found[0]
        geometry.require_linking(curve, field, 1)
        out.append({"points": thin(curve, 160), "field": thin(field, 160), "Wr": round(writhe, 4) + 0.0, "Tw": round(twist, 4)})
    return out


def energy(geometry, curve: np.ndarray, field: np.ndarray, c: circle.Coefficients, lam: float) -> float:
    """F_C without its self-repulsion, equation (4) at alpha_ex = 0, measured on a curve and its normal field."""
    speed = np.linalg.norm(geometry.deriv(curve), axis=1)
    density = (c.alpha_T + c.alpha_K * (geometry.curvature(curve) ** 2).sum(1)
               + c.alpha_theta * (geometry.covariant_derivative(curve, field) ** 2).sum(1)
               + lam / 4 * ((field ** 2).sum(1) - 1) ** 2)
    return float((density * speed).sum() * 2 * np.pi / len(curve))


def nudges(geometry, c: circle.Coefficients, lam: float) -> list[dict]:
    """The rings with one and two turns, bent a little along the softest direction of the mode n = 2.

    Stops unless the energy of the unbent ring is the closed form of Theorem 4.1, and unless bending raises the energy
    of the ring that passes the Michell test and lowers that of the ring that fails it.
    """
    phi, out = geometry.angles(320), []
    for lk in (1, 2):
        radius, size = circle.equilibrium(c, lk, lam)
        values, vectors = np.linalg.eigh(hessian.mode_hessian(hessian.Grid(64), c, 2, lk, lam))
        vector = vectors[:, 0] * np.sign(vectors[np.abs(vectors[:, 0]).argmax(), 0])
        states = []
        for amount in np.linspace(-MOST, MOST, AMOUNTS):
            u, w, rho, theta = amount * (np.outer(vector[0::2], np.cos(2 * phi)) + np.outer(vector[1::2], np.sin(2 * phi)))
            curve = geometry.chart(radius, u, w, n=len(phi))
            field = geometry.normal_field(curve, size + rho, lk * phi + theta)
            states.append({"amount": round(float(amount), 5), "energy": energy(geometry, curve, field, c, lam),
                           "points": thin(curve, 160), "field": thin(field, 160)})
        rest = states[AMOUNTS // 2]["energy"]
        if abs(rest - circle.energy(c, lk, lam)) > 1e-8:
            raise GuardError(f"the unbent ring with {lk} turns has energy {rest}, not that of Theorem 4.1")
        for one in states:
            one["change"] = round(one.pop("energy") - rest, 6) + 0.0
        passes = circle.michell_margin(c, lk, lam) > 0
        changes = [one["change"] for one in states if one["amount"]]
        if passes != (values[0] > 0) or not all((change > 0) == passes for change in changes):
            raise GuardError(f"bending the ring with {lk} turns does not change its energy as the test says")
        out.append({"turns": lk, "passes": bool(passes), "states": states})
    return out


def compute() -> dict:
    """Every stored shape."""
    sys.path.insert(0, str(ROOT / "figures"))
    import fig01_framed_filament as object_figure
    import fig03_five_costs as cost_figure
    import fig07_knot_classes as knot_figure
    import fig18_twisted_cages as cage_figure
    import geometry
    m = params.model()
    c = circle.Coefficients(m["alpha_T"], m["alpha_K"], m["alpha_theta"])
    curve, field = object_figure.filament()
    costly, arrows, density, _ = cost_figure.measured()
    middle = lambda x: x - x.mean(axis=0)                                    # noqa: E731
    knots = [{"name": name, "crossings": crossings, "points": thin(knot_figure.stood(knot_figure.shape(name), size, roll, turn), 240)}
             for (name, crossings, _), size, roll, turn in zip(knot_figure.KNOTS, knot_figure.SIZES, knot_figure.ROLLS, knot_figure.TURNS)]
    cages = []
    for k, n in enumerate(cage_figure.CAGES):
        lines = [line[::6] for line in cage_figure.cage(n, np.array([1.5 * (k - 1), 0.0]))["strands"]]
        cages.append({"strands": n, "lines": [np.round(line - [0, 0, cage_figure.PLATE[1] + cage_figure.HEIGHT / 2], 4).tolist() for line in lines]})
    return {"_made_from": stamp(), "bend": bend(geometry),
            "object": {"points": thin(middle(curve), 160), "field": thin(field, 160)},
            "costs": {"points": thin(middle(costly), 238), "field": thin(arrows, 238),
                      "densities": [{"name": name, "values": (np.round((v[::2] - v.min()) / (np.ptp(v) or 1), 3) + 0.0).tolist()}
                                    for name, v in density.items()]},
            "knots": knots, "cages": cages, "nudges": nudges(geometry, c, m["lambda"])}


if __name__ == "__main__":
    made = compute()
    OUT.write_text(json.dumps(made, separators=(",", ":"), allow_nan=False) + "\n", encoding="utf-8", newline="\n")
    print(f"wrote {OUT.relative_to(ROOT)}: writhe {[one['Wr'] for one in made['bend']]}, "
          f"nudges {[[one['change'] for one in ring['states']] for ring in made['nudges']]}")
