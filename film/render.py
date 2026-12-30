"""Build the film's shots in Blender, and render them.

What it is for: turning the shapes, cameras and events of ``film/shots.py`` into Blender scenes with the look of the
closing shot of ``film/shot08_closing.py``: enamel models in a dark room, lit from softboxes that go round with the
camera, with nothing behind them and no blur, because a route through shapes is not a motion in time.

What it reads: ``film/shots.py`` and, through it, the paper's results. What it writes, and how it is run (Blender's module is
needed: ``requirements-render.txt``):

* ``python film/render.py scenes [NUMBER ...]`` saves each shot as ``film/scenes/shotNN.blend``, which plays when it is
  opened, and its record as ``film/scenes/shotNN.json``. It renders nothing.
* ``python film/render.py frames FOLDER rough|final [NUMBER ...]`` renders the shots into ``FOLDER/shotNN/FFFF.png``, skipping
  frames that are there, with the seconds each took in ``times.json``. ``rough`` is half size, noisy, and every second frame.

``FILAMENT_DEVICE=GPU`` renders on the graphics card. Rendering is done on James's PC only.

Guards: those of ``film/shots.py``; the camera in Blender must see the shot where ``shots.Look`` says it does; frames of one
quality are never mixed with those of another; a saved scene holds no path of the machine.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

import shots

closing, common = shots.closing, shots.closing.common
SCENES = Path(__file__).resolve().parent / "scenes"
QUALITY = {"final": dict(percent=100, samples=closing.SAMPLES, threshold=closing.THRESHOLD, step=1),
           "rough": dict(percent=50, samples=24, threshold=0.10, step=2)}
AGREE = 1.5                              # pixels by which Blender's camera may differ from ``shots.Look``


def _painted(stage, part: shots.Part, material) -> None:
    """Colour a part by its costs: each cost is stored at the mesh's points, and its strength is keyed."""
    import studio
    tree = material.node_tree
    shader = next(n for n in tree.nodes if n.bl_idname == "ShaderNodeBsdfPrincipled")
    total = None
    for k in range(len(part.heat)):
        stored, strength = tree.nodes.new("ShaderNodeAttribute"), tree.nodes.new("ShaderNodeValue")
        stored.attribute_name, strength.name = f"cost{k}", f"Strength {k}"
        product = tree.nodes.new("ShaderNodeMath")
        product.operation = "MULTIPLY"
        tree.links.new(stored.outputs["Fac"], product.inputs[0])
        tree.links.new(strength.outputs[0], product.inputs[1])
        for frame, weights in part.lit.items():
            strength.outputs[0].default_value = weights[k]
            strength.outputs[0].keyframe_insert("default_value", frame=frame)
        if total is None:
            total = product
        else:
            both = tree.nodes.new("ShaderNodeMath")
            tree.links.new(total.outputs[0], both.inputs[0])
            tree.links.new(product.outputs[0], both.inputs[1])
            total = both
    _two_colours(tree, shader, total.outputs[0], studio.linear(shots.COOL), studio.linear(shots.ORANGE))


def _two_colours(tree, shader, factor, low, high) -> None:
    """The surface's colour as a mixture of two, by a factor from 0 to 1."""
    mix = tree.nodes.new("ShaderNodeMix")
    mix.data_type = "RGBA"
    inputs = {n.identifier: n for n in mix.inputs}
    inputs["A_Color"].default_value, inputs["B_Color"].default_value = low, high
    tree.links.new(factor, inputs["Factor_Float"])
    tree.links.new(next(o for o in mix.outputs if o.identifier == "Result_Color"), shader.inputs["Base Color"])


def _material(stage, part: shots.Part):
    """A part's own material, with its two faces, its costs and its fading where it has them."""
    import studio
    two = isinstance(part.colour, tuple)
    made = stage.enamel(part.colour[0] if two else shots.COOL if part.heat is not None else part.colour, **({"roughness": 0.36} if two else {})).copy()
    made.name = part.name
    tree = made.node_tree
    shader = next(n for n in tree.nodes if n.bl_idname == "ShaderNodeBsdfPrincipled")
    if two:
        side = tree.nodes.new("ShaderNodeNewGeometry")
        _two_colours(tree, shader, side.outputs["Backfacing"], studio.linear(part.colour[0]), studio.linear(part.colour[1]))
    if part.heat is not None:
        _painted(stage, part, made)
    if part.alpha is not None:
        for frame, value in part.alpha.items():
            shader.inputs["Alpha"].default_value = value
            shader.inputs["Alpha"].keyframe_insert("default_value", frame=frame)
    if tree.animation_data:
        closing.straight(tree)
    return made


def _mesh(stage, part: shots.Part) -> None:
    """A part as a mesh whose points go from one stored shape to the next in straight lines."""
    at = sorted(part.keys)
    made = stage._object(part.name, part.keys[at[0]], part.faces, _material(stage, part), sharp=part.sharp)
    if part.heat is not None:
        for k, values in enumerate(part.heat):
            made.data.attributes.new(f"cost{k}", "FLOAT", "POINT").data.foreach_set("value", values.astype(np.float32))
    if len(at) > 1:
        for frame in at:
            made.shape_key_add(name=f"frame {frame}", from_mix=False).data.foreach_set("co", part.keys[frame].astype(np.float32).ravel())
        keys = made.data.shape_keys
        keys.use_relative = False
        for block in keys.key_blocks:
            block.interpolation = "KEY_LINEAR"
        for frame, block in zip(at, keys.key_blocks):
            keys.eval_time = block.frame
            keys.keyframe_insert("eval_time", frame=frame)
        closing.straight(keys)
    if part.alpha is not None:                                        # what cannot be seen is not traced
        faint = [(f, shots.opacity(part, f) <= 0) for f in range(max(part.alpha) + 1)]
        for k, (frame, gone) in enumerate(faint):
            if k == 0 or gone != faint[k - 1][1]:
                made.hide_render = gone
                made.keyframe_insert("hide_render", frame=frame)


def scene(number: int, quality: str = "final"):
    """One shot in an empty Blender: its models, its lights and its moving camera."""
    import bpy
    import studio
    from bpy_extras.object_utils import world_to_camera_view
    from mathutils import Vector

    one, setting = shots.shot(number), QUALITY[quality]
    os.environ["FILAMENT_RENDER"] = "final"
    start = one.look(0)
    cut = one.extra.get("cut")
    reach = max(start.distance, one.look(cut).distance if cut else 0)
    stage = studio.Stage(__file__, extent=1.6 * reach / 9.4, light=1.7, world=0.0, exposure=0.6)
    s = stage.scene
    s.name = f"Shot {number}"
    s.render.resolution_x, s.render.resolution_y = shots.SIZE
    s.render.resolution_percentage = setting["percent"]
    s.cycles.samples, s.cycles.adaptive_threshold = setting["samples"], setting["threshold"]
    s.render.fps, s.frame_start, s.frame_end = shots.RATE, 1, one.frames
    s.render.use_motion_blur, s.render.use_persistent_data = False, True
    bpy.data.objects.remove(bpy.data.objects["Backdrop"], do_unlink=True)
    for part in one.parts:
        _mesh(stage, part)

    stage.camera(start.azimuth, start.elevation, distance=start.distance, lens=closing.LENS)
    camera = stage._camera
    camera.data.shift_y = closing.SHIFT
    camera.data.clip_end = 1000.0
    camera.rotation_mode = "QUATERNION"
    rig = bpy.data.objects.new("Lights", None)                        # the softboxes go round with the camera
    s.collection.objects.link(rig)
    for lamp in [o for o in s.collection.objects if o.type == "LIGHT"]:
        lamp.parent = rig
    for frame in range(one.frames + 1):                                # a key on every frame, so that nothing is smoothed
        look = one.look(frame)
        camera.location = Vector(look.target + look.distance * look.back())
        camera.rotation_quaternion = Vector(-look.back()).to_track_quat("-Z", "Y")
        rig.rotation_euler = (0, 0, np.radians(look.azimuth - start.azimuth))
        camera.keyframe_insert("location", frame=frame)
        camera.keyframe_insert("rotation_quaternion", frame=frame)
        rig.keyframe_insert("rotation_euler", index=2, frame=frame)
    for frame in (1, one.frames // 2, one.frames):
        s.frame_set(frame)
        points = np.concatenate([shots.corners(p, frame)[:2] for p in one.parts])
        for point, (x, y) in zip(points, one.look(frame).seen(points)):
            at = world_to_camera_view(s, camera, Vector(point))
            if abs(at.x * shots.SIZE[0] - x) > AGREE or abs((1 - at.y) * shots.SIZE[1] - y) > AGREE:
                raise shots.FilmError(f"Blender's camera does not see shot {number} as it was planned at frame {frame}")
    s.frame_set(1)
    return stage, one


def save(numbers: list[int]) -> None:
    """Save shots as Blender files with no path of this machine in them, and each one's record."""
    import bpy
    import studio
    SCENES.mkdir(exist_ok=True)
    for number in numbers:
        stage, one = scene(number)
        note = bpy.data.texts.new("About this file")
        kind = shots.narration.shots()[number - 1]["label"]
        note.write(f"Shot {number} of the film: {one.title}. Built by film/render.py; running it builds it again.\n"
                   f"It is {kind}. A picture of shapes in an order, not a motion in time.\n")
        stage._forget_paths(f"shot{number:02d}")
        bpy.context.preferences.filepaths.save_version = 0
        blend = SCENES / f"shot{number:02d}.blend"
        bpy.ops.wm.save_as_mainfile(filepath=str(blend), compress=True, check_existing=False)
        try:
            studio.require_no_paths(blend)
        except common.FigureError:
            blend.unlink(missing_ok=True)
            raise
        blend.with_suffix(".json").write_text(json.dumps({"number": number, "title": one.title, "label": kind, "frames": one.frames, "events": one.events,
                                                           "size": shots.SIZE, "rate": shots.RATE, "made_from": made_from()}, indent=1) + "\n", newline="\n")
        print(common.rel(blend), round(blend.stat().st_size / 1e6, 1), "MB", flush=True)


def made_from() -> dict[str, str]:
    """The hashes of the files the scenes come from."""
    import hashlib
    here = Path(__file__).resolve().parent
    names = [here / name for name in ("shots.py", "render.py", "shot08_closing.py", "narration.json", "narration_times.json", "cues.json")]
    names += [shots.ROOT / "filament" / "website.py", shots.ROOT / "site" / "models.json", shots.ROOT / "figures" / "studio.py"]
    return {p.relative_to(shots.ROOT).as_posix(): hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest() for p in names}


def frames(folder: Path, quality: str, numbers: list[int]) -> None:
    """Render shots into a folder. Frames that are there are kept; a folder made from other scenes or at another quality is refused."""
    import bpy
    folder.mkdir(parents=True, exist_ok=True)
    mark, wanted = folder / "made_from.json", {"quality": quality, "files": made_from()}
    if mark.exists() and json.loads(mark.read_text()) != wanted:
        raise shots.FilmError(f"{folder.name} holds frames of other scenes or of another quality: use a new folder")
    mark.write_text(json.dumps(wanted, indent=1) + "\n", newline="\n")
    for number in numbers:
        place = folder / f"shot{number:02d}"
        place.mkdir(exist_ok=True)
        ask = [f for f in range(1, shots.shot(number).frames + 1, QUALITY[quality]["step"]) if not (place / f"{f:04d}.png").exists()]
        if not ask:
            continue
        stage, one = scene(number, quality)
        log = place / "times.json"
        times = json.loads(log.read_text()) if log.exists() else {"device": stage.device, "seconds": {}}
        for frame in ask:
            began, part = time.perf_counter(), place / f"part-{frame:04d}.png"
            stage.scene.frame_set(frame)
            stage.scene.render.filepath = str(part)
            bpy.ops.render.render(write_still=True)
            part.replace(place / f"{frame:04d}.png")                  # a frame that was cut short is never kept
            times["seconds"][str(frame)] = round(time.perf_counter() - began, 2)
            log.write_text(json.dumps(times, indent=1) + "\n", newline="\n")
        took = list(times["seconds"].values())
        print(f"shot {number} {one.title}: {len(ask)} frames, {np.mean(took):.2f} s each on {stage.device}", flush=True)


def main(asked: list[str]) -> None:
    """Do what the command line asks; see the head of this file."""
    chosen = lambda rest: [int(k) for k in rest] or list(range(1, len(shots.SHOTS) + 1))                 # noqa: E731
    if asked[:1] == ["scenes"]:
        save(chosen(asked[1:]))
    elif asked[:1] == ["frames"] and len(asked) >= 3 and asked[2] in QUALITY:
        frames(Path(asked[1]), asked[2], chosen(asked[3:]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
