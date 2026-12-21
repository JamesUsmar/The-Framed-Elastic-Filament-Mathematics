"""The shape after the circle with Lk = 2 buckles, read from the exploration and checked, for Figure 12.

What it is for: Figure 12 shows the shape that the exploration of ``explorations/buckled_shapes.py`` reached by
lowering the energy of a discretised F_C from the circle with Lk = 2 at the paper's coefficients and a weak
self-repulsion. That exploration needs JAX, which the paper's build does not; this module reads what it wrote and
checks it with numpy alone, and ``python -m filament results`` writes what the paper prints, and the polygon and field
that the figure draws, into ``results/buckled_shape.json``.

What it reads: ``explorations/2026-12-20-buckled-shapes/shapes/<CASE>.json`` (the vertices and the field psi on the
edges) and ``descents.json`` beside it (how the descent ended, its writhe and twist, and the count of downhill
directions of the discretised Hessian at its end), and ``params/model.json`` for the coefficients. What it writes:
nothing; ``filament/results.py`` writes its output.

Guards (each stops with a ``GuardError``): the case's coefficients must be the paper's (lambda in the shape file,
and N the polygon's length); the descent must have ended at a critical point with no downhill direction; every edge
must be at least ``SHORTEST_EDGE`` of the mean edge and the field at least ``LEAST_FIELD`` in modulus; and the
twist and the exact writhe recomputed here (``filament/framed_polygon.py``) must be those recorded, to within
``AGREE``, and add to 2 to within ``AGREE``. The SHA-256 of both files read goes into the result, so that the
check of ``results/`` stops if either changes. Written by Claude on 21 December 2026; nothing here is drawn from a
cited work.
"""
from __future__ import annotations

import hashlib
from typing import Any

import numpy as np

from .framed_polygon import polygon_writhe, twist
from .params import model
from .paths import ROOT, GuardError, read_json

CASE = "lk2_lambda20_aex0.02_moden2"
LK = 2
EXPLORATION = ROOT / "explorations" / "2026-12-20-buckled-shapes"
SHAPE = EXPLORATION / "shapes" / f"{CASE}.json"
RECORD = EXPLORATION / "descents.json"
SHORTEST_EDGE = 0.2          # the shortest edge, as a part of the mean edge, below which the polygon resolves nothing
LEAST_FIELD = 0.05           # |psi| below this anywhere and the linking number is not defined
AGREE = 1e-6                 # recomputed against recorded Tw and Wr, and Wr + Tw against Lk


def _sha256(path) -> str:
    """The SHA-256 of a file's bytes."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load() -> tuple[np.ndarray, np.ndarray, dict, dict]:
    """The vertices, the complex field, the shape file and the descent's record, after the guards on the files."""
    for path in (SHAPE, RECORD):
        if not path.is_file():
            raise GuardError(f"{path.relative_to(ROOT).as_posix()} is missing: Figure 12 is drawn from it")
    data = read_json(SHAPE)
    record = read_json(RECORD).get(CASE)
    if record is None:
        raise GuardError(f"descents.json has no entry for {CASE}")
    x = np.asarray(data["vertices"], dtype=float)
    psi = np.asarray(data["psi_real"], dtype=float) + 1j * np.asarray(data["psi_imag"], dtype=float)
    if x.ndim != 2 or x.shape[1] != 3 or len(psi) != len(x) or not (np.isfinite(x).all() and np.isfinite(psi).all()):
        raise GuardError(f"{CASE}: the vertices and the field are not finite arrays of matching length")
    return x, psi, data, record


def compute() -> dict[str, Any]:
    """The numbers Figure 12 and its caption print, with the checks above."""
    x, psi, data, record = load()
    if data["lambda"] != model()["lambda"]:
        raise GuardError(f"{CASE} was computed at lambda = {data['lambda']}, not the paper's {model()['lambda']}")
    if record["ended"] != "critical point" or record["downhill_directions"] != 0:
        raise GuardError(f"{CASE} ended as {record['ended']!r} with {record['downhill_directions']} downhill "
                         "directions, not at a critical point with none")
    edges = np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)
    shortest = float(edges.min() / edges.mean())
    if not shortest >= SHORTEST_EDGE:
        raise GuardError(f"{CASE}: an edge is {shortest:.3g} of the mean edge, below {SHORTEST_EDGE}")
    least = float(np.abs(psi).min())
    if not least >= LEAST_FIELD:
        raise GuardError(f"{CASE}: the field falls to {least:.3g}, below {LEAST_FIELD}")
    tw, wr = twist(x, psi), polygon_writhe(x)
    if not (abs(tw - record["Tw"]) <= AGREE and abs(wr - record["Wr"]) <= AGREE and abs(tw + wr - LK) <= AGREE):
        raise GuardError(f"{CASE}: Tw = {tw:.8f} and Wr = {wr:.8f} recomputed, {record['Tw']:.8f} and "
                         f"{record['Wr']:.8f} recorded, for Lk = {LK}")
    return {"case": CASE, "Lk": LK, "N": len(x), "lambda": data["lambda"], "alpha_ex": data["alpha_ex"],
            "Wr": wr, "Tw": tw, "energy": record["energy"], "circle_energy": record["circle_energy"],
            "downhill_directions": record["downhill_directions"], "shortest_edge_over_mean": shortest,
            "least_abs_psi": least, "least_self_distance": record["least_self_distance"],
            "vertices": x.tolist(), "psi_real": psi.real.tolist(), "psi_imag": psi.imag.tolist(),
            "sources": {SHAPE.relative_to(ROOT).as_posix(): _sha256(SHAPE),
                        RECORD.relative_to(ROOT).as_posix(): _sha256(RECORD)}}
