"""Figure 12: the shape reached from the circle with Lk = 2 beyond the upper end of its window (Section 4, Remark 4.2).

What it is for: Remark 4.2 says that a numerical exploration of a discretisation of F_C, a computation and not a
proof, finds that lowering the energy from the circle X_*^(2) beyond the upper end of its window leads towards a
figure-of-eight loop in which part of the twist has become writhe. This figure shows that loop as it was computed,
with a weak self-repulsion, at the coefficients of the paper's parameter record: the polygon as a blue tube, and the
normal field as a band from the polygon along v / |v|, deep blue on the face towards T x v and sand-coloured on the
other, as in Figures 4 and 5. It is a plot of computed numbers: every vertex and every value of the field is read
from ``results/buckled_shape.json``, which ``filament/buckled_shape.py`` reads from the exploration and checks.

What it reads: ``results/buckled_shape.json`` and ``params/model.json``, through ``figures/common.py``. What it
writes: through ``figures/studio.py``, ``fig12_buckled_shape.jpg``, ``.blend`` and ``.json`` beside this script
(or, with ``FILAMENT_RENDER=draft``, a small picture in ``build/drafts/``). It carries no lettering: the caption
says what it shows. It is rendered on the author's PC (``docs/local-pc.md``).

The placing. The loop is turned by a proper rotation so that its direction of least spread is vertical, centred
over the origin, and lifted so that its lowest point, band included, stands ``LIFT`` of its extent above the floor.
A rotation changes no term of F_C, nor the writhe, twist or linking number.

Guards (each stops the script with a ``FigureError`` before anything is rendered or written): those of
``figures/common.py`` and ``figures/studio.py``; the field drawn must be the field of the result, rebuilt in the
frame of ``filament/framed_polygon.py`` and turned with the loop, so that its twist recomputed after the turn is the
twist recorded, to within ``AGREE``; the polygon's edge lengths must be unchanged by the turn; the loop and its band
must stand above the floor; and the band must nowhere run through the tube of another stretch of the loop (sampled
across its width, it keeps ``CLEAR`` of every tube more than ``NEAR`` vertices away along the loop), nor the tube
through itself.
Written by Claude on 21 December 2026; nothing here is drawn from a cited work.
"""
from __future__ import annotations

import numpy as np

import common
import studio

from filament.framed_polygon import field, frames, twist

RESULT = "buckled_shape.json"
TUBE = 0.012                 # the radius of the tube, in extents of the loop (its largest distance from its centroid)
WIDTH = 0.07                 # the width of the band, in extents: narrow enough to clear the other strand
THICKNESS = 0.006            # the thickness of the band, in extents
FRONT, BACK = "#46679e", "#e4b68c"   # the two faces of the band, as in Figures 4 and 5
LIFT = 0.30                  # the lowest point stands this many extents above the floor
AZIMUTH, ELEVATION, LENS = 205.0, 30.0, 75.0    # the camera, in degrees round and above (the side the author chose), and its lens in mm
ASPECT = 16 / 9              # the width of the picture over its height
MARGIN = 1.05                # the camera's margin about the model
AGREE = 1e-9                 # the twist after the turn against the twist recorded
NEAR = 6                     # vertices this close along the loop are neighbours, not another stretch
CLEAR = 0.0                  # the band's points keep more than this beyond the tube of another stretch, in extents


def loaded() -> dict:
    """The loop and its field from the result file, with the checks of the result itself."""
    data = common.result(RESULT)
    x = np.asarray(data["vertices"], dtype=float)
    psi = np.asarray(data["psi_real"], dtype=float) + 1j * np.asarray(data["psi_imag"], dtype=float)
    if len(x) != data["N"] or len(psi) != data["N"]:
        raise common.FigureError(f"results/{RESULT} holds {len(x)} vertices and {len(psi)} values, not N = {data['N']}")
    return {"x": x, "psi": psi, "record": data}


def placed(x: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """The loop turned flat, centred and lifted; its field turned with it; the edge midpoints; and its extent."""
    centre = x.mean(axis=0)
    _, _, axes = np.linalg.svd(x - centre)
    if np.linalg.det(axes) < 0:
        axes[2] *= -1
    turned, field_turned = (x - centre) @ axes.T, v @ axes.T
    extent = float(np.linalg.norm(turned, axis=1).max())
    middle = 0.5 * (turned + np.roll(turned, -1, axis=0))
    hat = field_turned / np.linalg.norm(field_turned, axis=1)[:, None]
    lowest = min(turned[:, 2].min() - TUBE * extent, (middle + WIDTH * extent * hat)[:, 2].min())
    lift = np.array([0.0, 0.0, LIFT * extent - lowest])
    return turned + lift, field_turned, middle + lift, extent


def require_same_loop(loop: dict, x: np.ndarray, v: np.ndarray) -> float:
    """Stop unless the turned loop has the edges of the original and the turned field the twist recorded."""
    before = np.linalg.norm(np.roll(loop["x"], -1, axis=0) - loop["x"], axis=1)
    after = np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)
    if not np.allclose(before, after, rtol=0, atol=1e-12):
        raise common.FigureError("the turn that lays the loop flat changed the length of an edge")
    _, u, w, _ = frames(x)
    psi = np.einsum("ij,ij->i", v, u) + 1j * np.einsum("ij,ij->i", v, w)
    tw = twist(x, psi)
    if not abs(tw - loop["record"]["Tw"]) <= AGREE:
        raise common.FigureError(f"the field drawn has the twist {tw!r}, and results/{RESULT} records "
                                 f"{loop['record']['Tw']!r}")
    return tw


def require_above_floor(x: np.ndarray, middle: np.ndarray, v: np.ndarray, extent: float) -> float:
    """Stop unless the tube and the band stand above the floor; returns the least height, in extents."""
    hat = v / np.linalg.norm(v, axis=1)[:, None]
    least = min(x[:, 2].min() - TUBE * extent, middle[:, 2].min(), (middle + WIDTH * extent * hat)[:, 2].min())
    if not least > 0:
        raise common.FigureError(f"the loop or its band reaches {least:.4f} below the floor")
    return least / extent


def require_band_clear(x: np.ndarray, middle: np.ndarray, v: np.ndarray, extent: float) -> float:
    """Stop if the band passes through the tube of a stretch of the loop that is not its neighbour.

    The band is sampled across its width at steps of half the tube's radius; returns the least clearance, in extents, between a sampled
    point and the surface of such a tube.
    """
    hat = v / np.linalg.norm(v, axis=1)[:, None]
    n = len(x)
    least = np.inf
    for part in np.linspace(0.0, 1.0, int(np.ceil(2 * WIDTH / TUBE)) + 1)[1:]:
        points = middle + part * WIDTH * extent * hat
        for j in range(n):
            offsets = np.abs(np.arange(n) - j)
            apart = np.minimum(offsets, n - offsets) > NEAR
            gap = np.linalg.norm(x[apart] - points[j], axis=1).min() - TUBE * extent
            least = min(least, gap / extent)
    if not least > CLEAR:
        raise common.FigureError(f"the band passes {-least:.4f} extents inside the tube of another stretch")
    return float(least)


def require_tubes_apart(x: np.ndarray, extent: float) -> float:
    """Stop if the tube of one stretch of the loop runs into the tube of another; returns the least gap, in extents."""
    n = len(x)
    least = np.inf
    for j in range(n):
        offsets = np.abs(np.arange(n) - j)
        apart = np.minimum(offsets, n - offsets) > NEAR
        least = min(least, np.linalg.norm(x[apart] - x[j], axis=1).min() - 2 * TUBE * extent)
    if not least > CLEAR:
        raise common.FigureError(f"two stretches of the tube overlap by {-least / extent:.4f} extents")
    return float(least / extent)


def main() -> None:
    """Read the loop, check it, place it, photograph it."""
    loop = loaded()
    v = field(loop["x"], loop["psi"])
    x, v_turned, middle, extent = placed(loop["x"], v)
    tw = require_same_loop(loop, x, v_turned)
    floor = require_above_floor(x, middle, v_turned, extent)
    clear = require_band_clear(x, middle, v_turned, extent)
    gap = require_tubes_apart(x, extent)

    stage = studio.Stage(__file__, extent=extent, aspect=ASPECT)
    stage.tube(x, TUBE * extent, stage.enamel(common.BLUE), closed=True, name="The loop gamma")
    stage.ribbon(middle, v_turned, WIDTH * extent, stage.material("satin", FRONT), stage.material("satin", BACK),
                 thickness=THICKNESS * extent, closed=True, name="The normal field v, as a band")
    hat = v_turned / np.linalg.norm(v_turned, axis=1)[:, None]
    stage.camera(azimuth=AZIMUTH, elevation=ELEVATION, fit=np.concatenate([x, middle + WIDTH * extent * hat]),
                 lens=LENS, margin=MARGIN)
    stage.computed.update({
        "twist of the field drawn, after the turn": tw, "writhe recorded": loop["record"]["Wr"],
        "extent of the loop": extent, "radius of the tube, in extents": TUBE, "width of the band, in extents": WIDTH,
        "least height above the floor, in extents": round(floor, 6),
        "least clearance of the band from another stretch's tube, in extents": round(clear, 6),
        "least gap between the tubes of two stretches, in extents": round(gap, 6),
        "camera, in degrees round the model and above it": [AZIMUTH, ELEVATION]})
    stage.finish([RESULT], "plot of computed numbers")


if __name__ == "__main__":
    main()
