"""Photographs, in Blender, the shapes the exploration of 20 December 2026 found after the circle buckles.

What it is for: the author asked on 21 December 2026 to see the computed shapes rendered. Each picture shows one end
point of a descent of ``explorations/buckled_shapes.py``: the filament as a steel tube and its normal field as a
ribbon, green on the face towards T x v and purple on the other, so that the field's turning round the loop (the
twist) can be seen beside the loop's coiling (the writhe). The pictures are for looking at. They are not figures of
the paper, carry no lettering, and claim nothing beyond the record ``docs/reviews/2026-12-20-buckled-shapes.md``.

What it reads: ``explorations/2026-12-20-buckled-shapes/shapes/<case>.json`` (the polygon's vertices and the complex
field psi on its edges, in the parallel-transported frame of ``filament/buckled.py``) and ``descents.json`` beside it
(the writhe, twist and ending recorded for each case).

What it writes: with ``FILAMENT_RENDER=final`` (the default), ``explorations/2026-12-20-buckled-shapes/renders/
<case>.jpg`` for each case and ``renders/record.json``, which names the shape file and its SHA-256, the commit, the
version of Blender, the device, the samples and the size of each picture; with ``FILAMENT_RENDER=draft``, small
pictures in ``build/drafts/buckled/`` and nothing else. ``FILAMENT_DEVICE`` is ``CPU`` or ``GPU``, as for the paper's
figures (``figures/studio.py``).

How it is run (on the author's PC, in the clone, with the render environment of ``docs/local-pc.md``)::

    $env:FILAMENT_RENDER = "draft"; & $py explorations\\render_buckled_shapes.py      # quick drafts
    Remove-Item Env:FILAMENT_RENDER; & $py explorations\\render_buckled_shapes.py     # the pictures and the record
    & $py explorations\\render_buckled_shapes.py lk2_lambda20_aex0.02_moden2          # one case only

The field. On edge j, v_j = Re(psi_j) u_j + Im(psi_j) w_j, with (u_j, w_j, t_j) the frame carried from edge to edge by
discrete parallel transport from u_0, the vertical projected onto the normal plane of edge 0, as in
``filament/buckled.py``; this script repeats that construction in numpy so that it runs without JAX. The ribbon runs
from each edge's midpoint along v_j / |v_j|.

Guards (each stops the script with a ``FigureError`` before anything is written): a case must be one of ``CASES``
and its shape file and its entry in ``descents.json`` must exist; the vertices and the field must be finite, of
matching length, no edge shorter than ``SHORTEST_EDGE`` of the mean edge, and the field nowhere smaller than
``LEAST_FIELD``; and the twist computed here from psi, added to the writhe recorded in ``descents.json``, must give
the linking number the case is named for, to within ``LK_TOLERANCE``, and the twist must agree with the twist
recorded there to within ``TW_TOLERANCE``, so that a shape file and its record cannot be mismatched. The case with
Lk = 3, alpha_ex = 0.02 is left out: two of its vertices coincide (see the record). Written by Claude on 21 December
2026; nothing here is drawn from a cited work.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "figures"))

import common                                                     # noqa: E402  (figures/ is put on the path above)

RESULTS = ROOT / "explorations" / "2026-12-20-buckled-shapes"
SHAPES = RESULTS / "shapes"
OUT = RESULTS / "renders"
DRAFTS = ROOT / "build" / "drafts" / "buckled"
CASES = {                                                         # the end points photographed, and what each is
    "lk2_lambda20_aex0.02_moden2": "Lk = 2, lambda = 20, alpha_ex = 0.02: a critical point with no downhill direction",
    "lk2_lambda25_aex0.04_moden2": "Lk = 2, lambda = 25, alpha_ex = 0.04: a critical point with no downhill direction",
    "lk2_lambda20_aex0_moden2": "Lk = 2, lambda = 20, no repulsion: where the descent reached self-contact",
    "lk3_lambda20_aex0.002_moden2": "Lk = 3, lambda = 20, alpha_ex = 0.002, from the n = 2 mode: self-contact",
    "lk3_lambda20_aex0.002_moden3": "Lk = 3, lambda = 20, alpha_ex = 0.002, from the n = 3 mode: self-contact",
}
SHORTEST_EDGE = 0.2          # an edge shorter than this part of the mean edge: the polygon no longer resolves the shape
LEAST_FIELD = 0.05            # |psi| below this anywhere and the linking number is not defined
LK_TOLERANCE = 0.05           # Tw (computed) + Wr (recorded) against the integer Lk
TW_TOLERANCE = 1e-6           # Tw computed here against Tw recorded
# The look of the pictures, in units of the shape's extent (the largest distance of a vertex from the centroid).
TUBE = 0.022                  # the radius of the steel tube
RIBBON = 0.16                 # the width of the ribbon
LIFT = 0.30                   # the lowest point of the shape stands this far above the floor
AZIMUTH, ELEVATION, LENS = 25.0, 38.0, 75.0     # the camera, in degrees round and above, and its lens in mm
ASPECT = 4 / 3                # the width of each picture over its height


class FigureError(common.FigureError):
    """A guard of this script has failed; nothing has been written."""


def _transport(v: np.ndarray, t_from: np.ndarray, t_to: np.ndarray) -> np.ndarray:
    """Discrete parallel transport of v from the normal plane of t_from to that of t_to (as ``filament/buckled.py``)."""
    c = float(t_from @ t_to)
    b = np.cross(t_from, t_to)
    return v * c + np.cross(b, v) + b * float(b @ v) / (1.0 + c)


def frames(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Unit tangents t_j, transported frames u_j, w_j on the edges of the closed polygon x, and the holonomy Phi."""
    e = np.roll(x, -1, axis=0) - x
    t = e / np.linalg.norm(e, axis=1)[:, None]
    up = np.array([0.0, 0.0, 1.0])
    u = np.empty_like(t)
    u[0] = up - (up @ t[0]) * t[0]
    u[0] /= np.linalg.norm(u[0])
    for j in range(1, len(t)):
        a = _transport(u[j - 1], t[j - 1], t[j])
        a -= (a @ t[j]) * t[j]
        u[j] = a / np.linalg.norm(a)
    w = np.cross(t, u)
    back = _transport(u[-1], t[-1], t[0])
    return t, u, w, math.atan2(float(back @ w[0]), float(back @ u[0]))


def twist(x: np.ndarray, psi: np.ndarray) -> float:
    """Tw: the turning of psi relative to parallel transport round the loop, over 2 pi (as ``buckled.linking``)."""
    _, _, _, phi = frames(x)
    before = np.roll(psi, 1)
    before[0] = np.exp(1j * phi) * psi[-1]
    return float(np.sum(np.angle(psi * np.conj(before))) / (2 * math.pi))


def load(case: str) -> dict:
    """The vertices, the field on the edges as 3-vectors, the midpoints and the record of one case, after the guards."""
    if case not in CASES:
        raise FigureError(f"{case!r} is not one of the cases photographed: {', '.join(CASES)}")
    path = SHAPES / f"{case}.json"
    if not path.is_file():
        raise FigureError(f"the shape file {path.relative_to(ROOT)} is missing")
    record = json.loads((RESULTS / "descents.json").read_text(encoding="utf-8")).get(case)
    if record is None:
        raise FigureError(f"descents.json has no entry for {case}")
    data = json.loads(path.read_text(encoding="utf-8"))
    x = np.asarray(data["vertices"], dtype=float)
    psi = np.asarray(data["psi_real"], dtype=float) + 1j * np.asarray(data["psi_imag"], dtype=float)
    if x.ndim != 2 or x.shape[1] != 3 or len(psi) != len(x):
        raise FigureError(f"{case}: {x.shape} vertices do not match {len(psi)} values of the field")
    if not (np.isfinite(x).all() and np.isfinite(psi).all()):
        raise FigureError(f"{case}: the shape file holds numbers that are not finite")
    edges = np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)
    if not edges.min() >= SHORTEST_EDGE * edges.mean():
        raise FigureError(f"{case}: an edge is {edges.min() / edges.mean():.3g} of the mean edge, below "
                          f"{SHORTEST_EDGE}; the polygon does not resolve this shape")
    if not np.abs(psi).min() >= LEAST_FIELD:
        raise FigureError(f"{case}: the field falls to {np.abs(psi).min():.3g}, below {LEAST_FIELD}")
    lk = int(case[2])
    tw = twist(x, psi)
    if not abs(tw - record["Tw"]) <= TW_TOLERANCE:
        raise FigureError(f"{case}: the twist computed here, {tw:.6f}, is not the recorded {record['Tw']:.6f}")
    if not abs(tw + record["Wr"] - lk) <= LK_TOLERANCE:
        raise FigureError(f"{case}: Tw + Wr = {tw + record['Wr']:.4f}, not the linking number {lk}")
    _, u, w, _ = frames(x)
    field = psi.real[:, None] * u + psi.imag[:, None] * w
    middle = 0.5 * (x + np.roll(x, -1, axis=0))
    return {"x": x, "field": field, "middle": middle, "record": record, "lk": lk, "tw": tw,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "file": path.relative_to(ROOT).as_posix()}


def placed(shape: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """The shape turned so that its flattest direction is vertical, centred, and lifted above the floor.

    Returns the vertices, the midpoints, the field turned with them, and the extent. A rotation does not change the
    linking number, writhe or twist; a reflection would, so the turn is made proper.
    """
    x, middle, field = shape["x"], shape["middle"], shape["field"]
    centre = x.mean(axis=0)
    _, _, axes = np.linalg.svd(x - centre)                       # rows: directions of most to least spread
    if np.linalg.det(axes) < 0:
        axes[2] *= -1
    turn = lambda p: (p - centre) @ axes.T                        # noqa: E731
    x2, m2, f2 = turn(x), turn(middle), field @ axes.T
    extent = float(np.linalg.norm(x2, axis=1).max())
    lift = np.array([0.0, 0.0, LIFT * extent - (x2[:, 2].min() - RIBBON * extent)])
    return x2 + lift, m2 + lift, f2, extent


def commit() -> str:
    """The commit the script runs on, with '+dirty' if the working tree has changes."""
    try:
        head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                              check=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True).stdout
        return head + ("+dirty" if dirty.strip() else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def photograph(case: str, shape: dict) -> dict:
    """Build the scene of one case in the studio, render it, and return what the record says of the picture."""
    import bpy                                                    # only here: the guards above run without Blender
    import studio

    x, middle, field, extent = placed(shape)
    stage = studio.Stage(__file__, extent, aspect=ASPECT)
    stage.tube(x, TUBE * extent, stage.metal(), closed=True, name="Filament")
    stage.ribbon(middle, field, RIBBON * extent, stage.enamel(studio.GREEN), stage.enamel(studio.PURPLE),
                 closed=True, name="Normal field")
    hat = field / np.linalg.norm(field, axis=1)[:, None]
    stage.camera(AZIMUTH, ELEVATION, fit=np.concatenate([x, middle + RIBBON * extent * hat]), lens=LENS)
    final = stage.mode == "final"
    out = (OUT if final else DRAFTS) / f"{case}.jpg"
    out.parent.mkdir(parents=True, exist_ok=True)
    scene = bpy.context.scene
    scene.render.image_settings.file_format = "JPEG"
    scene.render.image_settings.quality = 92
    scene.render.filepath = str(out)
    bpy.ops.render.render(write_still=True)
    print(f"{out.relative_to(ROOT)} ({stage.mode})", file=sys.stderr)
    return {"picture": out.relative_to(ROOT).as_posix(), "what": CASES[case], "shape_file": shape["file"],
            "shape_sha256": shape["sha256"], "Lk": shape["lk"], "Tw": shape["tw"], "Wr": shape["record"]["Wr"],
            "ended": shape["record"]["ended"], "blender": bpy.app.version_string, "device": stage.device,
            "samples": scene.cycles.samples, "width": scene.render.resolution_x,
            "height": scene.render.resolution_y}


def main(asked: list[str]) -> None:
    """Load and check every case asked for (all by default) before rendering any; then render, and record."""
    cases = asked or list(CASES)
    ran_on = commit()                                             # before anything is written, so the pictures do not count
    shapes = {case: load(case) for case in cases}
    pictures = [photograph(case, shape) for case, shape in shapes.items()]
    if os.environ.get("FILAMENT_RENDER", "final") == "final":
        record = {"_about": "Pictures of the end points of the descents of explorations/buckled_shapes.py, made by "
                            "explorations/render_buckled_shapes.py; not figures of the paper.",
                  "_ran_on": ran_on, "pictures": pictures}
        path = OUT / "record.json"
        if path.is_file():                                        # keep the pictures of cases not rendered this time
            kept = json.loads(path.read_text(encoding="utf-8"))["pictures"]
            made = {picture["picture"] for picture in pictures}
            record["pictures"] = [old for old in kept if old["picture"] not in made] + pictures
        path.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main(sys.argv[1:])
