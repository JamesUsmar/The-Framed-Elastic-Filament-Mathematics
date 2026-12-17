"""Figure 1: a framed filament, the one object the paper studies (Section 1).

What it is for: a rendered model of a pair (gamma, v): a closed curve gamma in space, shown as a blue tube, and a
field v of vectors normal to it, shown as orange arrows that turn about the tube and change length along it. It
introduces the object before Section 2 defines it. The shape is chosen for illustration: it is the curve
R((1 + u) cos phi, (1 + u) sin phi, w) with a few harmonics in u and w, the field turns once in the frame of
``figures/geometry.py`` and its length varies gently. It is not a minimiser of F_C and no number is read from it.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig01_framed_filament.jpg``, ``.blend`` and ``.json``.

Guards: those of ``figures/studio.py``; the field drawn must be normal to the curve and must wind once
(``geometry.require_normal`` and ``geometry.require_linking``), or nothing is written.

How it is run: ``python figures/fig01_framed_filament.py`` from the repository's root; with ``FILAMENT_RENDER=draft``
it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import numpy as np

import common
import geometry
import studio

POINTS = 480                 # points of the curve
ARROWS = 40                  # arrows drawn along it
HEIGHT = 0.46                # the height of the loop's middle above the floor
LENGTH = 0.44                # the drawn length of a vector of modulus one (v has no unit of length of its own)


def filament() -> tuple[np.ndarray, np.ndarray]:
    """The curve and its normal field: a ring with a few harmonics, and a field that turns once and varies in length."""
    phi = geometry.angles(POINTS)
    curve = geometry.chart(1.0, 0.13 * np.cos(2 * phi) + 0.04 * np.sin(3 * phi), 0.20 * np.sin(2 * phi + 0.6),
                           n=POINTS)
    field = geometry.normal_field(curve, 0.82 + 0.18 * np.cos(phi - 2.4), phi + 0.9)
    geometry.require_normal(curve, field)
    geometry.require_linking(curve, field, 1)
    return curve + np.array([0.0, 0.0, HEIGHT]), field


def main() -> None:
    """Build the model, photograph it and letter it."""
    stage = studio.Stage(__file__, extent=1.5, aspect=2.0)
    curve, field = filament()
    stage.tube(curve, 0.040, stage.enamel(common.BLUE), name="Filament gamma")
    chosen = np.arange(0, POINTS, POINTS // ARROWS)
    stage.arrows(curve[chosen], LENGTH * field[chosen], stage.enamel(common.ORANGE), shaft=0.016, full=LENGTH,
                 name="Normal field v")
    tips = curve[chosen] + LENGTH * field[chosen]
    stage.camera(azimuth=-24, elevation=27, fit=np.concatenate([curve, tips]), lens=80, margin=1.12)
    at = chosen[14]
    stage.label(r"the curve $\gamma$", curve[chosen[24]], offset=(-30, -26), ha="right", leader=True)
    stage.label(r"the normal field $v$", curve[at] + 0.55 * LENGTH * field[at], offset=(-34, 30), ha="right", leader=True)
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
