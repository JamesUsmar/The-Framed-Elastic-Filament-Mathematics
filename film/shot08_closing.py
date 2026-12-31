"""Shot 8 of the film, "the band closes": ten seconds along the paper's route, in which one arrow shrinks to nothing.

What it is for: the film of the explainer site. The shot is a schematic picture of computed shapes: it goes through
the states of the unwinding route of Figure 13 in order, from a ring with one turn, over the greatest energy, through
the state where the field is zero at one point, to a ring with none. The order is the route's; the pace is the
director's. It is not a motion in time, because the paper has no law of motion.

What it reads: ``results/barrier.json`` and ``params/model.json``, through ``filament.website.route``, which runs the
route again and stops if any number differs from the recorded one.

What it writes, and how it is run (Blender's module is needed: ``requirements-render.txt``):

* ``python film/shot08_closing.py scene`` builds the scene and saves ``film/shot08_closing.blend``, which plays when
  it is opened, and ``film/shot08_closing.json``, its record. It renders nothing.
* ``python film/shot08_closing.py stills FOLDER`` renders four frames at half size, to look at.
* ``python film/shot08_closing.py frames FOLDER`` renders all the frames as PNG files, skipping those that are there
  already, and ``FOLDER/times.json``, the seconds each one took.
* ``python film/shot08_closing.py clip FOLDER CLIP.mp4`` joins the frames into a silent clip.

``FILAMENT_DEVICE=GPU`` renders on the graphics card. Rendering is done on James's PC only.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "figures")]
import common  # noqa: E402
from filament import params, website  # noqa: E402
from filament.circle import Coefficients  # noqa: E402

RATE, LAST = 24, 240                 # frames a second, and the last frame: ten seconds
TOP, CLOSED = 84, 150                # the frames of the greatest energy and of the vanishing arrow
BEFORE, AFTER = -1.0, 1.0            # where the shot starts and ends on the route, in its arc length from the top
EVERY = 5                            # a shape is stored at every fifth frame; between two, points move straight
FINER = 6                            # points of the drawn curves for each point of the computed state
SIZE, SAMPLES, THRESHOLD = (1920, 1080), 160, 0.02
BAND, STRING, EDGE = 0.42, 0.026, 0.015      # width of the band for an arrow of length one; radii of the two tubes
SIDES = 20
LENS, SHIFT = 70.0, -0.025           # the camera's lens in mm, on a sensor 36 mm wide, and its upward shift in picture widths
STRIP, MARGIN = 136, 24              # the height kept at the foot for the lettering, and the least clear space, in pixels
WIDE, FULL = 1.25, 0.5               # the white arrow's length against its arrow's, and the length at which it is full size
BLUE, ORANGE, FRONT, BACK, WHITE = "#2a78d6", "#eb6834", "#2e6fc4", "#e79a72", "#f4f6fa"


class FilmError(common.FigureError):
    """A guard of this script has failed; nothing has been written."""


def places(vanish: float) -> PchipInterpolator:
    """Where on the route each frame is: a smooth pace that never goes backwards and meets both events on their frames."""
    if not BEFORE < 0 < vanish < AFTER:
        raise FilmError(f"the field vanishes at {vanish} on the route, which is not after the top and inside the shot")
    return PchipInterpolator([0, TOP, CLOSED, LAST], [BEFORE, 0.0, vanish, AFTER])


def fine(values: np.ndarray) -> np.ndarray:
    """A closed row of values at FINER times as many places, by the trigonometric curve through them."""
    n = len(values)
    padded = np.zeros(n * FINER, dtype=complex)
    spectrum = np.fft.fft(values)
    half = n // 2
    padded[:half], padded[-half + 1:] = spectrum[:half], spectrum[-half + 1:]
    padded[half] = padded[-half] = spectrum[half] / 2
    return np.fft.ifft(padded) * FINER


def shapes() -> dict:
    """The stored shapes: for every fifth frame the string, the arrows, the energy and the turns; and where the arrow vanishes.

    Stops unless the least arrow is the first one, at angle zero, wherever it is markedly short, because the camera
    and the white arrow stand there; and unless it is exactly zero at the frame of the closing.
    """
    model, recorded = params.model(), common.result("barrier.json")
    path = website.route(recorded, Coefficients(model["alpha_T"], model["alpha_K"], model["alpha_theta"]), model["lambda"])
    vanish = recorded["descent"]["vanishing"]["arc"]
    at, s = places(vanish), np.array([one["s"] for one in path])
    psi = np.array([np.asarray(one["re"]) + 1j * np.asarray(one["im"]) for one in path])
    for one, field in zip(path, psi):
        if one["least"] < 0.9 and abs(field[0]) > np.abs(field).min() + 1e-9:
            raise FilmError(f"the shortest arrow is not at angle zero at s = {one['s']}")
    out = []
    for frame in range(0, LAST + 1, EVERY):
        here = vanish if frame == CLOSED else float(at(frame))
        k = int(np.clip(np.searchsorted(s, here), 1, len(s) - 1))
        t = float((here - s[k - 1]) / (s[k] - s[k - 1]))
        mix = lambda name: (1 - t) * path[k - 1][name] + t * path[k][name]      # noqa: E731
        field, radius = fine((1 - t) * psi[k - 1] + t * psi[k]), mix("radius")
        phi = 2 * np.pi * np.arange(len(field)) / len(field)
        inward = -np.stack([np.cos(phi), np.sin(phi), 0 * phi], axis=1)
        arrows = BAND * (field.real[:, None] * inward + field.imag[:, None] * np.array([0.0, 0.0, 1.0]))
        out.append(dict(frame=frame, s=here, radius=radius, excess=mix("excess"), least=float(abs(field[0])),
                        turns=None if frame == CLOSED else 1 if here < vanish else 0,
                        points=-radius * inward, arrows=arrows))
    closing = next(one for one in out if one["frame"] == CLOSED)
    if np.linalg.norm(closing["arrows"][0]) > 1e-9:
        raise FilmError("the arrow is not zero at the frame where the band closes")
    return {"states": out, "vanish": vanish}


def tube(points: np.ndarray, radius: float) -> np.ndarray:
    """The points of a closed tube, by a frame that depends only on the curve's direction, so it is steady from frame to frame."""
    along = np.roll(points, -1, axis=0) - np.roll(points, 1, axis=0)
    along /= np.linalg.norm(along, axis=1)[:, None]
    if np.abs(along[:, 2]).max() > 0.95:
        raise FilmError("a tube stands upright somewhere, where its frame is not defined")
    a = np.cross(along, [0.0, 0.0, 1.0])
    a /= np.linalg.norm(a, axis=1)[:, None]
    b = np.cross(a, along)
    w = 2 * np.pi * np.arange(SIDES) / SIDES
    return (points[:, None] + radius * (np.cos(w)[None, :, None] * a[:, None] + np.sin(w)[None, :, None] * b[:, None])).reshape(-1, 3)


def tube_faces(n: int) -> list[tuple[int, ...]]:
    """The faces of ``tube``."""
    return [(i * SIDES + j, i * SIDES + (j + 1) % SIDES, (i + 1) % n * SIDES + (j + 1) % SIDES, (i + 1) % n * SIDES + j)
            for i in range(n) for j in range(SIDES)]


def view(frame: float) -> dict:
    """The camera at a frame, high and in front of the place where the band closes, so that the band there is seen from
    its broad side and its width can be read: it comes nearer, with the whole band in the picture, waits while the band closes, and draws back.
    """
    near = float(PchipInterpolator([0, TOP - 10, CLOSED - 12, CLOSED + 14, LAST], [0.0, 0.36, 1.0, 1.0, 0.12])(frame))
    turn = float(PchipInterpolator([0, LAST], [80.0, 100.0])(frame))
    return dict(azimuth=turn, elevation=42.0, distance=10.1 - 1.4 * near, near=near)


def aim(look: dict, radius: float) -> tuple[np.ndarray, np.ndarray]:
    """The point the camera looks at, a little towards the place where the band closes, and the direction back to it."""
    az, el = math.radians(look["azimuth"]), math.radians(look["elevation"])
    return (np.array([0.15 * radius, 0.0, 0.0]),
            np.array([math.sin(az) * math.cos(el), -math.cos(az) * math.cos(el), math.sin(el)]))


def seen(points: np.ndarray, look: dict, radius: float) -> np.ndarray:
    """Where points of the shot fall in the picture, in pixels from its top left corner."""
    target, back = aim(look, radius)
    right = np.array([math.cos(math.radians(look["azimuth"])), math.sin(math.radians(look["azimuth"])), 0.0])
    from_camera = points - (target + look["distance"] * back)
    size = LENS / 36 * SIZE[0] / -(from_camera @ back)
    return np.stack([SIZE[0] / 2 + size * (from_camera @ right),
                     SIZE[1] / 2 - size * (from_camera @ np.cross(back, right)) + SHIFT * SIZE[0]], axis=1)


def require_in_frame(states: list[dict]) -> None:
    """Stop unless the whole band and the white arrow stay inside the picture and above the lettering, all through the shot."""
    for one in states:
        points = np.concatenate([one["points"], one["points"] + one["arrows"], one["points"][:1] + WIDE * one["arrows"][:1]])
        at = seen(points, view(one["frame"]), one["radius"])
        if at.min() < MARGIN or at[:, 0].max() > SIZE[0] - MARGIN or at[:, 1].max() > SIZE[1] - STRIP - MARGIN:
            raise FilmError(f"the band leaves the picture at frame {one['frame']}")


def require_width_seen(states: list[dict]) -> None:
    """Stop unless the arrow that vanishes is seen from the side all through, so that its shrinking is not foreshortened away."""
    for one in states:
        length = float(np.linalg.norm(one["arrows"][0]))
        _, back = aim(view(one["frame"]), one["radius"])
        if length > 1e-9 and abs(float(one["arrows"][0] @ back)) / length > 0.8:
            raise FilmError(f"the arrow that vanishes points at the camera at frame {one['frame']}")


def thickness(size: float) -> float:
    """How thick the white arrow and its collar are for an arrow of a length: full size, then in proportion, down to nothing."""
    return min(1.0, size / FULL)


def scene():
    """Build the scene in an empty Blender: the band, the white arrow, the lights in a dark room and the moving camera."""
    import bpy
    import studio
    from mathutils import Vector

    data = shapes()
    states = data["states"]
    require_in_frame(states)
    require_width_seen(states)
    os.environ["FILAMENT_RENDER"] = "final"
    stage = studio.Stage(__file__, extent=1.6, light=1.7, world=0.0, exposure=0.6)
    s = stage.scene
    s.render.resolution_x, s.render.resolution_y = SIZE
    s.cycles.samples, s.cycles.adaptive_threshold = SAMPLES, THRESHOLD
    s.render.fps, s.frame_start, s.frame_end = RATE, 1, LAST
    s.render.use_motion_blur = False                                  # a route through shapes is not a motion in time
    s.render.use_persistent_data = True
    bpy.data.objects.remove(bpy.data.objects["Backdrop"], do_unlink=True)      # nothing stands behind the band

    band = stage.material("enamel", FRONT, roughness=0.36)
    tree = band.node_tree
    shader = next(n for n in tree.nodes if n.bl_idname == "ShaderNodeBsdfPrincipled")
    side, mix = tree.nodes.new("ShaderNodeNewGeometry"), tree.nodes.new("ShaderNodeMix")
    mix.data_type = "RGBA"
    colour = {n.identifier: n for n in mix.inputs}
    colour["A_Color"].default_value, colour["B_Color"].default_value = studio.linear(FRONT), studio.linear(BACK)
    tree.links.new(side.outputs["Backfacing"], colour["Factor_Float"])
    tree.links.new(next(o for o in mix.outputs if o.identifier == "Result_Color"), shader.inputs["Base Color"])

    def sheet(one: dict) -> np.ndarray:
        """The band's two edges: the string and the tips of the arrows."""
        return np.concatenate([one["points"], one["points"] + one["arrows"]])

    solid, solid_faces = studio._lathe([(0, 0), (0.030, 0), (0.030, 0.58), (0.078, 0.58), (0, 1.0)], 24)

    def white(one: dict) -> np.ndarray:
        """The white arrow, as long as the arrow it stands for and made smaller with it, so that it vanishes with it."""
        v = WIDE * one["arrows"][0]
        size = float(np.linalg.norm(v))
        if size < 1e-9:
            return np.repeat(one["points"][:1], len(solid), axis=0)
        return studio._place(solid * [thickness(size), thickness(size), size], one["points"][0], v)

    ring, collar_faces = studio._lathe([(0.8 * STRING, -0.020), (1.45 * STRING, -0.016), (1.45 * STRING, 0.016),
                                        (0.8 * STRING, 0.020)], 48)

    def collar(one: dict) -> np.ndarray:
        """The white foot of the arrow, a collar round the string, which sinks into the string as the arrow vanishes."""
        size = thickness(WIDE * float(np.linalg.norm(one["arrows"][0])))
        return studio._place(ring * [size, size, 1.0], one["points"][0], [0.0, 1.0, 0.0])

    n = len(states[0]["points"])
    parts = [("String", lambda one: tube(one["points"], STRING), tube_faces(n), stage.enamel(BLUE)),
             ("Edge", lambda one: tube(one["points"] + one["arrows"], EDGE), tube_faces(n), stage.enamel(ORANGE)),
             ("Band", sheet, [(i, (i + 1) % n, n + (i + 1) % n, n + i) for i in range(n)], band),
             ("White collar", collar, collar_faces, stage.enamel(WHITE)),
             ("White arrow", white, solid_faces, stage.enamel(WHITE))]
    for name, make, faces, material in parts:
        made = stage._object(name, make(states[0]), faces, material, sharp=40.0 if name.startswith("White") else None)
        for one in states:
            made.shape_key_add(name=f"frame {one['frame']}", from_mix=False).data.foreach_set("co", make(one).ravel())
        keys = made.data.shape_keys
        keys.use_relative = False
        for block in keys.key_blocks:
            block.interpolation = "KEY_LINEAR"
        first, last = keys.key_blocks[0].frame, keys.key_blocks[-1].frame
        for frame, value in ((0, first), (LAST, last)):
            keys.eval_time = value
            keys.keyframe_insert("eval_time", frame=frame)
        straight(keys)

    place = bpy.data.objects.new("Where the band closes", None)
    s.collection.objects.link(place)
    start = view(0)
    stage.camera(start["azimuth"], start["elevation"], distance=start["distance"], lens=LENS, fstop=2.2)
    camera = stage._camera
    camera.data.shift_y = SHIFT                                       # room below the band for the words
    camera.data.dof.focus_object = place
    for frame in range(LAST + 1):                                      # a key on every frame, so that nothing is smoothed
        look = view(frame)
        point = np.array([np.interp(frame, [one["frame"] for one in states], [one["radius"] for one in states]), 0.0, 0.0])
        target, back = aim(look, point[0])
        camera.location = Vector(target + look["distance"] * back)
        camera.rotation_mode = "QUATERNION"
        camera.rotation_quaternion = Vector(-back).to_track_quat("-Z", "Y")
        place.location = Vector(point)
        for what, field in ((camera, "location"), (camera, "rotation_quaternion"), (place, "location")):
            what.keyframe_insert(field, frame=frame)
    s.frame_set(1)
    return stage, data


def straight(owner) -> None:
    """Make an animation keep one pace between its keys."""
    for layer in owner.animation_data.action.layers:
        for strip in layer.strips:
            for bag in strip.channelbags:
                for curve in bag.fcurves:
                    for key in curve.keyframe_points:
                        key.interpolation = "LINEAR"


def save() -> Path:
    """Save the scene as a Blender file with no path of this machine in it, and its record."""
    import bpy
    import studio
    stage, data = scene()
    note = bpy.data.texts.new("About this file")
    note.write("Shot 8 of the film: the band closes. Built by film/shot08_closing.py; running it builds it again.\n"
               "Computed shapes of the paper's route, in order. A route through shapes, not a motion in time.\n")
    stage._forget_paths("shot08_closing")
    bpy.context.preferences.filepaths.save_version = 0
    blend = Path(__file__).with_suffix(".blend")
    bpy.ops.wm.save_as_mainfile(filepath=str(blend), compress=True, check_existing=False)
    try:
        studio.require_no_paths(blend)
    except common.FigureError:
        blend.unlink(missing_ok=True)
        raise
    log = [{k: one[k] for k in ("frame", "s", "excess", "least", "turns")} for one in data["states"]]
    common.write_record(__file__, ["barrier.json"], "schematic",
                        extra=[ROOT / "filament" / "website.py", common.FIGURES / "studio.py", ROOT / "params" / "model.json"],
                        more={"frames": LAST, "rate": RATE, "size": SIZE, "samples": SAMPLES, "states": log})
    return blend


def frames(folder: Path, chosen: list[int], half: bool = False) -> None:
    """Render the chosen frames into a folder, one PNG each, and note how long each took. Frames already there are kept."""
    import bpy
    stage, _ = scene()
    folder.mkdir(parents=True, exist_ok=True)
    stage.scene.render.resolution_percentage = 50 if half else 100
    log = folder / "times.json"
    times = json.loads(log.read_text()) if log.exists() else {"device": stage.device, "samples": SAMPLES, "seconds": {}}
    for frame in chosen:
        out = folder / f"{frame:04d}.png"
        if out.exists():
            continue
        began = time.perf_counter()
        stage.scene.frame_set(frame)
        part = folder / f"part-{frame:04d}.png"
        stage.scene.render.filepath = str(part)
        bpy.ops.render.render(write_still=True)
        part.replace(out)                                             # a frame that was cut short is never kept
        times["seconds"][str(frame)] = round(time.perf_counter() - began, 2)
        log.write_text(json.dumps(times, indent=1) + "\n", newline="\n")
        print(f"frame {frame}: {times['seconds'][str(frame)]} s", flush=True)


def clip(folder: Path, out: Path) -> None:
    """Join the frames into a silent clip of high quality. Stops if a frame is missing."""
    missing = [k for k in range(1, LAST + 1) if not (folder / f"{k:04d}.png").exists()]
    if missing:
        raise FilmError(f"{len(missing)} frames are missing, the first is {missing[0]}")
    try:
        import imageio_ffmpeg
        tool = imageio_ffmpeg.get_ffmpeg_exe()
    except ImportError:
        tool = "ffmpeg"
    out.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([tool, "-y", "-loglevel", "error", "-framerate", str(RATE), "-i", str(folder / "%04d.png"), "-c:v",
                    "libx264", "-crf", "12", "-preset", "slow", "-pix_fmt", "yuv420p", "-movflags", "+faststart",
                    str(out)], check=True)


def main(asked: list[str]) -> None:
    """Do what the command line asks; see the head of this file."""
    if asked[:1] == ["scene"] and len(asked) == 1:
        print(common.rel(save()))
    elif asked[:1] == ["stills"] and len(asked) == 2:
        frames(Path(asked[1]), [1, TOP, CLOSED, LAST], half=True)
    elif asked[:1] == ["frames"] and len(asked) == 2:
        frames(Path(asked[1]), list(range(1, LAST + 1)))
    elif asked[:1] == ["clip"] and len(asked) == 3:
        clip(Path(asked[1]), Path(asked[2]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
