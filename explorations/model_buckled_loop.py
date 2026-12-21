"""A smooth model, in Blender, of the loop of Figure 12, to be turned round and looked at from every side.

What it is for: on 21 December 2026 the author asked, of Figure 12, whether a place where the band seems to fold is a
"twist in twist", and asked for the loop to be built properly in 3D in Blender. Figure 12 draws the computed polygon
as it is: 128 straight pieces of tube, and a band made of 128 flat strips, one on each edge. This script builds the
same loop as a smooth curve with a smooth band, saves it as a Blender scene that can be opened and turned, photographs
it from several sides, and can make a turntable picture of it. It is for looking at: it is not a figure of the paper
and changes nothing in it.

How the smooth model is made. The curve is the periodic cubic spline through the 128 vertices of
``results/buckled_shape.json``, in their order, with the length along the polygon as its parameter; it passes through
every vertex. The field, a unit vector v / |v| at the middle of each edge (built as ``filament/framed_polygon.py``
builds it), is carried along the curve by a periodic cubic spline of its three components through those middles, and
at each point of the curve it is made normal to the curve and of unit length. Each edge is cut into ``SUBDIVIDE``
pieces. Smoothing is a drawing choice, not part of the computation; the guards below show that it changes the loop by
less than the tube's radius and leaves its writhe, twist and linking number as they were computed.

What it reads: ``results/buckled_shape.json`` and ``params/model.json``, through ``figures/common.py``. What it
writes, with ``FILAMENT_RENDER=final`` (the default), in ``explorations/2026-12-20-buckled-shapes/model/``:
``loop.blend``, the scene, self-contained, with the loop on a turntable that turns once in ``FRAMES`` frames (press
play in Blender); ``view_<name>.jpg`` for each view of ``VIEWS``; with ``--turntable``, ``turntable.gif``; and
``record.json``. With ``FILAMENT_RENDER=draft`` it writes small pictures in ``build/drafts/model/`` and nothing else.

How it is run (on the author's PC, in the clone, with the render environment of ``docs/local-pc.md``)::

    $env:FILAMENT_RENDER = "draft"; & $py explorations\\model_buckled_loop.py              # quick drafts
    Remove-Item Env:FILAMENT_RENDER; & $py explorations\\model_buckled_loop.py --turntable # the model, views, record

Guards (each stops the script with a ``FigureError`` before anything is rendered or written): those of
``figures/common.py`` (the result file must match ``results/MANIFEST.json``); a view asked for must be one of
``VIEWS``; the smooth curve must stay within ``DEVIATE`` of the tube's radius of the polygon; the smooth band's twist
and the smooth curve's writhe, computed on the fine polygon, must each agree with the values recorded to within
``AGREE``, and add up to the linking number 2 to within ``LK_AGREE``; the loop and its band must stand above the
floor; the band must nowhere pass through the tube of another stretch of the loop, nor the tube through itself.
Written by Claude on 21 December 2026; nothing here is drawn from a cited work.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "figures")]

import common                                                     # noqa: E402  (figures/ is put on the path above)
from filament.framed_polygon import field, frames, polygon_writhe, twist      # noqa: E402

RESULT = "buckled_shape.json"
OUT = ROOT / "explorations" / "2026-12-20-buckled-shapes" / "model"
DRAFTS = ROOT / "build" / "drafts" / "model"
LK = 2                       # the linking number of the loop and its band
SUBDIVIDE = 8                # pieces of the smooth curve for each edge of the polygon
DEVIATE = 0.5                # the smooth curve keeps within this part of the tube's radius of the polygon
AGREE = 1e-3                 # the smooth model's writhe and twist against those recorded
LK_AGREE = 1e-6              # their sum against the linking number
NEAR = 6 * SUBDIVIDE         # points this close along the loop are neighbours, not another stretch
CLEAR = 0.0                  # the band keeps more than this beyond the tube of another stretch, in extents
# The look, in extents of the loop (its largest distance from its centroid), as in Figure 12 but a little bolder.
TUBE = 0.014                 # the radius of the tube
WIDTH = 0.08                 # the width of the band
THICKNESS = 0.006            # the thickness of the band
FRONT, BACK = "#46679e", "#e4b68c"   # the band's face towards T x v, and its other face, as in Figures 4, 5 and 12
LIFT = 0.30                  # the lowest point stands this many extents above the floor
LENS, ASPECT, MARGIN = 75.0, 16 / 9, 1.06
VIEWS = {                    # name: (degrees round the model, degrees above it); the first is Figure 12's view
    "as-in-figure-12": (25.0, 38.0),
    "from-above": (0.0, 88.0),
    "from-the-right": (115.0, 18.0),
    "from-behind": (205.0, 30.0),
    "from-the-left": (295.0, 18.0),
}
FRAMES = 72                  # frames for one turn of the turntable
TURNTABLE = dict(width=720, samples=32, elevation=25.0, milliseconds=70)


class FigureError(common.FigureError):
    """A guard of this script has failed; nothing has been written."""


def loaded() -> dict:
    """The loop, its field as 3-vectors on the edges, and the record, from the result file."""
    data = common.result(RESULT)
    x = np.asarray(data["vertices"], dtype=float)
    psi = np.asarray(data["psi_real"], dtype=float) + 1j * np.asarray(data["psi_imag"], dtype=float)
    if len(x) != data["N"] or len(psi) != data["N"]:
        raise FigureError(f"results/{RESULT} holds {len(x)} vertices and {len(psi)} values, not N = {data['N']}")
    return {"x": x, "v": field(x, psi), "record": data}


def smooth(x: np.ndarray, v: np.ndarray, pieces: int = SUBDIVIDE) -> tuple[np.ndarray, np.ndarray]:
    """The smooth curve through the vertices, ``pieces`` points for each edge, and the unit field along it."""
    n = len(x)
    edges = np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)
    knots = np.concatenate([[0.0], np.cumsum(edges)])
    total = knots[-1]
    curve = CubicSpline(knots, np.vstack([x, x[:1]]), bc_type="periodic")
    hat = v / np.linalg.norm(v, axis=1)[:, None]
    middles = knots[:-1] + edges / 2
    carried = CubicSpline(np.concatenate([middles, [middles[0] + total]]), np.vstack([hat, hat[:1]]),
                          bc_type="periodic")
    s = (knots[:-1, None] + edges[:, None] * np.arange(pieces)[None, :] / pieces).ravel()
    points, tangent = curve(s), curve(s, 1)
    tangent /= np.linalg.norm(tangent, axis=1)[:, None]
    u = carried(np.where(s < middles[0], s + total, s))
    u -= np.einsum("ij,ij->i", u, tangent)[:, None] * tangent
    return points, u / np.linalg.norm(u, axis=1)[:, None]


def require_close(x: np.ndarray, points: np.ndarray, extent: float, pieces: int = SUBDIVIDE) -> float:
    """Stop unless every point of the smooth curve is within DEVIATE of the tube's radius of its edge of the polygon."""
    a = np.repeat(x, pieces, axis=0)
    b = np.repeat(np.roll(x, -1, axis=0), pieces, axis=0)
    d = b - a
    along = np.clip(np.einsum("ij,ij->i", points - a, d) / np.einsum("ij,ij->i", d, d), 0.0, 1.0)
    gap = float(np.linalg.norm(points - (a + along[:, None] * d), axis=1).max())
    if not gap <= DEVIATE * TUBE * extent:
        raise FigureError(f"the smooth curve strays {gap / (TUBE * extent):.3f} of the tube's radius from the "
                          f"polygon, more than {DEVIATE}")
    return gap / extent


def require_same_topology(points: np.ndarray, u: np.ndarray, record: dict) -> tuple[float, float]:
    """Stop unless the smooth model's twist and writhe are those recorded and add up to the linking number."""
    _, e1, e2, _ = frames(points)
    tw = twist(points, np.einsum("ij,ij->i", u, e1) + 1j * np.einsum("ij,ij->i", u, e2))
    wr = polygon_writhe(points)
    if not (abs(tw - record["Tw"]) <= AGREE and abs(wr - record["Wr"]) <= AGREE):
        raise FigureError(f"the smooth model has Tw = {tw:.5f} and Wr = {wr:.5f}; results/{RESULT} records "
                          f"Tw = {record['Tw']:.5f} and Wr = {record['Wr']:.5f}")
    if not abs(tw + wr - LK) <= LK_AGREE:
        raise FigureError(f"the smooth model has Tw + Wr = {tw + wr:.8f}, not the linking number {LK}")
    return tw, wr


def placed(points: np.ndarray, u: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """The model turned so that its flattest direction is vertical (a proper turn), centred, and lifted."""
    centre = points.mean(axis=0)
    _, _, axes = np.linalg.svd(points - centre)
    if np.linalg.det(axes) < 0:
        axes[2] *= -1
    turned, u_turned = (points - centre) @ axes.T, u @ axes.T
    extent = float(np.linalg.norm(turned, axis=1).max())
    lowest = min(turned[:, 2].min() - TUBE * extent, (turned + WIDTH * extent * u_turned)[:, 2].min())
    return turned + np.array([0.0, 0.0, LIFT * extent - lowest]), u_turned, extent


def require_clear(points: np.ndarray, u: np.ndarray, extent: float) -> tuple[float, float, float]:
    """Stop unless the model stands above the floor, the band clears the tube of every other stretch, and the tube
    clears itself; returns the least height, the band's least clearance and the tubes' least gap, in extents."""
    floor = min(points[:, 2].min() - TUBE * extent, (points + WIDTH * extent * u)[:, 2].min()) / extent
    if not floor > 0:
        raise FigureError(f"the model reaches {-floor:.4f} extents below the floor")
    n = len(points)
    offsets = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])
    apart = np.minimum(offsets, n - offsets) > NEAR
    distance = np.linalg.norm(points[:, None, :] - points[None, :, :], axis=2)
    tubes = float(np.where(apart, distance, np.inf).min() / extent - 2 * TUBE)
    if not tubes > CLEAR:
        raise FigureError(f"two stretches of the tube overlap by {-tubes:.4f} extents")
    band = np.inf
    for part in np.linspace(0.0, 1.0, int(np.ceil(2 * WIDTH / TUBE)) + 1)[1:]:
        sample = points + part * WIDTH * extent * u
        gaps = np.linalg.norm(sample[:, None, :] - points[None, :, :], axis=2)
        band = min(band, float(np.where(apart, gaps, np.inf).min() / extent - TUBE))
    if not band > CLEAR:
        raise FigureError(f"the band passes {-band:.4f} extents inside the tube of another stretch")
    return floor, band, tubes


def model() -> dict:
    """Everything the pictures and the scene are built from, after every guard."""
    loop = loaded()
    points, u = smooth(loop["x"], loop["v"])
    extent0 = float(np.linalg.norm(loop["x"] - loop["x"].mean(axis=0), axis=1).max())
    deviation = require_close(loop["x"], points, extent0)
    tw, wr = require_same_topology(points, u, loop["record"])
    points, u, extent = placed(points, u)
    floor, band, tubes = require_clear(points, u, extent)
    return {"points": points, "u": u, "extent": extent, "record": loop["record"],
            "checks": {"points of the smooth curve": len(points),
                       "largest distance of the smooth curve from the polygon, in extents": round(deviation, 6),
                       "twist of the smooth band": round(tw, 6), "writhe of the smooth curve": round(wr, 6),
                       "twist and writhe recorded": [loop["record"]["Tw"], loop["record"]["Wr"]],
                       "least height above the floor, in extents": round(floor, 6),
                       "least clearance of the band from another stretch's tube, in extents": round(band, 6),
                       "least gap between the tubes of two stretches, in extents": round(tubes, 6)}}


def views(asked: list[str]) -> list[str]:
    """The views asked for, all by default; stop on a name that is not in VIEWS."""
    for name in asked:
        if name not in VIEWS:
            raise FigureError(f"{name!r} is not one of the views: {', '.join(VIEWS)}")
    return asked or list(VIEWS)


def commit() -> str:
    """The commit the script runs on, with '+dirty' if the working tree has changes."""
    try:
        head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                              check=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True).stdout
        return head + ("+dirty" if dirty.strip() else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def build(shape: dict, azimuth: float, elevation: float, turntable: bool = False):
    """The studio with the smooth loop on a turntable, photographed from the given side; returns the stage and the
    turntable (an empty at the loop's centre, on the floor, to which the tube and the band are parented)."""
    import bpy                                                    # only here: the guards above run without Blender
    import studio

    points, u, extent = shape["points"], shape["u"], shape["extent"]
    stage = studio.Stage(__file__, extent=extent, aspect=ASPECT)
    tube = stage.tube(points, TUBE * extent, stage.enamel(common.BLUE), closed=True, name="The loop, smoothed")
    band = stage.ribbon(points, u, WIDTH * extent, stage.material("satin", FRONT), stage.material("satin", BACK),
                        thickness=THICKNESS * extent, closed=True, name="The normal field, as a band")
    table = bpy.data.objects.new("Turntable", None)
    table.empty_display_size = 0.2 * extent
    stage.scene.collection.objects.link(table)
    for part in (tube, band):
        part.parent = table
    reach = np.concatenate([points, points + WIDTH * extent * u])
    if turntable:                                                 # fit every side the turntable will show
        turns = [np.array([[math.cos(a), -math.sin(a), 0.0], [math.sin(a), math.cos(a), 0.0], [0.0, 0.0, 1.0]])
                 for a in np.linspace(0.0, 2 * math.pi, 24, endpoint=False)]
        reach = np.concatenate([reach @ turn.T for turn in turns])
    stage.camera(azimuth=azimuth, elevation=elevation, fit=reach, lens=LENS, margin=MARGIN)
    return stage, table


def photograph(stage, path: Path) -> dict:
    """Render the stage's scene as a JPEG at ``path``; returns what the record says of the picture."""
    import bpy

    scene = stage.scene
    path.parent.mkdir(parents=True, exist_ok=True)
    scene.render.image_settings.file_format = "JPEG"
    scene.render.image_settings.quality = 92
    scene.render.filepath = str(path)
    bpy.ops.render.render(write_still=True)
    print(f"{path.relative_to(ROOT)} ({stage.mode})", file=sys.stderr)
    return {"picture": path.relative_to(ROOT).as_posix(), "samples": scene.cycles.samples,
            "width": scene.render.resolution_x, "height": scene.render.resolution_y}


def spin(stage, table, folder: Path, gif: Path | None) -> None:
    """Animate the turntable once round in FRAMES frames; with a path, render every frame and make a looping GIF."""
    import bpy
    from PIL import Image

    scene = stage.scene
    bpy.context.preferences.edit.keyframe_new_interpolation_type = "LINEAR"
    scene.frame_start, scene.frame_end = 1, FRAMES
    table.rotation_euler = (0.0, 0.0, 0.0)
    table.keyframe_insert("rotation_euler", index=2, frame=1)
    table.rotation_euler = (0.0, 0.0, 2 * math.pi)
    table.keyframe_insert("rotation_euler", index=2, frame=FRAMES + 1)
    if gif is None:
        return
    folder.mkdir(parents=True, exist_ok=True)
    keep = (scene.render.resolution_x, scene.render.resolution_y, scene.cycles.samples)
    scene.render.resolution_x = TURNTABLE["width"]
    scene.render.resolution_y = int(round(TURNTABLE["width"] / ASPECT / 2)) * 2
    scene.cycles.samples = TURNTABLE["samples"]
    scene.render.image_settings.file_format = "PNG"
    frames_made = []
    for frame in range(1, FRAMES + 1):
        scene.frame_set(frame)
        scene.render.filepath = str(folder / f"{frame:03d}.png")
        bpy.ops.render.render(write_still=True)
        frames_made.append(Image.open(folder / f"{frame:03d}.png").convert("RGB"))
    palette = frames_made[0].quantize(colors=255, method=Image.Quantize.MEDIANCUT)
    gif.parent.mkdir(parents=True, exist_ok=True)
    pictures = [picture.quantize(palette=palette, dither=Image.Dither.NONE) for picture in frames_made]
    pictures[0].save(gif, save_all=True, append_images=pictures[1:], duration=TURNTABLE["milliseconds"], loop=0,
                     optimize=True)
    scene.render.resolution_x, scene.render.resolution_y, scene.cycles.samples = keep
    scene.frame_set(1)
    print(f"{gif.relative_to(ROOT)} ({FRAMES} frames)", file=sys.stderr)


def save(stage, blend: Path) -> None:
    """Save the scene, self-contained and holding no path of this machine, with a note on what it is."""
    import bpy
    import studio

    note = bpy.data.texts.new("About this file")
    note.write("A smooth model of the loop of Figure 12 of the paper, built by explorations/model_buckled_loop.py\n"
               "from results/buckled_shape.json; running that script builds it again. The curve is the periodic\n"
               "cubic spline through the 128 computed vertices, and the band the computed field carried along it.\n"
               "Press play to turn the loop once round; orbit with the middle mouse button. Not a figure of the paper.\n")
    stage._forget_paths(blend.stem)
    bpy.context.preferences.filepaths.save_version = 0
    blend.parent.mkdir(parents=True, exist_ok=True)
    bpy.ops.wm.save_as_mainfile(filepath=str(blend), compress=True, check_existing=False)
    try:
        studio.require_no_paths(blend)
    except common.FigureError:
        blend.unlink(missing_ok=True)
        raise


def main(arguments: list[str]) -> None:
    """Check everything, then photograph each view, build the scene on its turntable, and in the final mode save it."""
    turntable = "--turntable" in arguments
    names = views([a for a in arguments if a != "--turntable"])
    ran_on = commit()                                             # before anything is written
    shape = model()
    import bpy

    final = os.environ.get("FILAMENT_RENDER", "final") == "final"
    folder = OUT if final else DRAFTS
    pictures = []
    for name in names:
        stage, _ = build(shape, *VIEWS[name])
        pictures.append({"view": name, "degrees round and above": list(VIEWS[name]),
                         **photograph(stage, folder / f"view_{name}.jpg")})
    stage, table = build(shape, 0.0, TURNTABLE["elevation"], turntable=True)
    gif = folder / "turntable.gif" if turntable else None
    spin(stage, table, ROOT / "build" / "render" / "turntable", gif)
    if final:
        save(stage, OUT / "loop.blend")
        record = {"_about": "A smooth model of the loop of Figure 12, made by explorations/model_buckled_loop.py; "
                            "not a figure of the paper.",
                  "_ran_on": ran_on, "result": f"results/{RESULT}", "result_sha256": common.sha256_file(
                      common.RESULTS / RESULT),
                  "blender": bpy.app.version_string, "device": stage.device, "checks": shape["checks"],
                  "views": pictures, "scene": "explorations/2026-12-20-buckled-shapes/model/loop.blend",
                  "turntable": None if gif is None else {"picture": gif.relative_to(ROOT).as_posix(),
                                                         "frames": FRAMES, **TURNTABLE}}
        (OUT / "record.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main(sys.argv[1:])
