"""The studio in which the rendered figures are photographed: the stage, the lights, the materials, the models and the lettering.

What it is for: the figures that show a three-dimensional model are rendered with Blender, each by its own script,
``figures/figNN_topic.py``, which runs on its own. This module holds what those scripts share, so that each of them
is about its model: an empty stage with a seamless backdrop and three softboxes (``Stage``), the materials the models
are made of, the builders that turn arrays of numbers into meshes (a tube swept along a curve, arrows, a ribbon, a
relief, a sheet, turned solids, shells, boxes), the camera, and the lettering. It contains no model of its own.

How a picture is made. The scene is path traced by Cycles and written as a PNG; the lettering is then laid over it
with matplotlib in Nimbus Sans, the face of the paper's other figures, at the points to which the camera projects
the labelled points of the scene, so that the letters are sharp at any size and are the size of the paper's text.
Words are plain dark ink on the bare backdrop, with no outline, and a leader is ink where it crosses something light
and white where it crosses something dark.

What it reads: ``params/model.json`` and the result files a figure asks for, through ``figures/common.py``, and the
environment variable ``FILAMENT_RENDER``: ``final`` (the default) renders at the size of the paper, and ``draft``
renders a small, quick picture into ``build/drafts/`` and writes nothing else.

``FILAMENT_DEVICE`` says what renders it: ``CPU`` (the default) or ``GPU``, the first kind of graphics card of
``CARDS`` that this machine has.

What it writes: through ``Stage.finish``, beside the figure's script, ``figNN_topic.jpg`` for the PDF and the LaTeX,
``figNN_topic.blend``, the Blender file of the scene as it was photographed, and ``figNN_topic.json``, the record of
what the figure was made from. The Blender file is self-contained (every material is procedural and no picture or
other file is linked), holds an empty at each labelled point and a text block that says which script made it, and
opens in the version of Blender named in ``requirements-render.txt`` or a later one. It holds no path of the machine
that made it: Blender keeps a path in a text field of fixed length and writes the whole field, so a shorter path set
over a longer one would keep the end of the longer one; before the file is saved, its output path and the folder of
every file browser of the start-up interface are therefore filled to the end and then set, the output path to beside
the file itself and the folder to nothing (``_forget_paths``).

Guards (each stops the script with a ``FigureError`` and writes nothing): those of ``figures/common.py`` on the
lettering and on the results read; a figure is a schematic or a plot of computed numbers and nothing else; a mesh
must be made of finite numbers; a label must point inside the picture, its words must not run off the picture, the
words of two labels must not overlap, and no words may lie over a model, unless the label names that model as their
place (``_words_clear``, which looks at a mask of the models rendered with the same camera); a camera must have been
placed; the render mode and the device must be among those above, with a graphics card present if one is asked for;
and the saved Blender file must hold no path of this machine, neither its home folder, nor the folder of the
repository, nor the folder where the pictures are rendered (``require_no_paths``; the Blender file is then deleted
and no record is written).
What a script letters through ``overlay`` is held to the same rules as a label. Nothing drawn over the picture, a
leader, the dot at its end, or a rule, hook, arrow or frame that an overlay draws, may cross any words
(``common.require_clear_words`` with no margin, which looks at what is drawn over the photograph and not at the
photograph itself).

How it is used: a script opens ``Stage(__file__, ...)``, builds its models with the stage's methods, places the
camera, adds its labels and ends with ``stage.finish(names, kind)``. It needs the package ``bpy`` of
``requirements-render.txt``, which the paper's build does not: the build uses the pictures already made.
"""
from __future__ import annotations

import io
import math
import os
import sys
from pathlib import Path
from typing import Callable, Sequence

import numpy as np

import common
import geometry

try:
    import bpy
    from bpy_extras.object_utils import world_to_camera_view
    from mathutils import Vector
except ImportError as error:                                    # pragma: no cover - a machine without Blender
    raise common.FigureError("the rendered figures need Blender's Python module (pip install -r "
                             "requirements-render.txt)") from error

from matplotlib import pyplot as plt                            # noqa: E402
from matplotlib.collections import LineCollection              # noqa: E402
from matplotlib.text import Text                                # noqa: E402

BUILD = common.ROOT / "build"
MODES = {"final": dict(width=2000, samples=256, threshold=0.015), "draft": dict(width=880, samples=40, threshold=0.08)}
CARDS = ("OPTIX", "CUDA", "HIP", "ONEAPI", "METAL")   # the kinds of graphics card, in the order they are tried
BACKDROP, STEEL, GLASS = "#eceae6", "#c5c8cd", "#dfe9f5"
GREEN, PURPLE, YELLOW = "#1f9d6e", "#8760c4", "#e2aa1f"
JPEG = dict(quality=93, subsampling=0, optimize=True)
FIELD = 4096                 # longer than any text field of a path in Blender, which cuts what is set to its own length
ZSTD = b"\x28\xb5\x2f\xfd"   # how a Blender file compressed with Zstandard begins
CLEAR_PT = 1.5               # the bare backdrop kept round all words, in printer's points
DARK = 0.10                  # the relative luminance below which a leader is drawn in white and not in ink


def mode() -> str:
    """The render mode asked for by ``FILAMENT_RENDER``: ``final`` or ``draft``. Stops on anything else."""
    asked = os.environ.get("FILAMENT_RENDER", "final")
    if asked not in MODES:
        raise common.FigureError(f"FILAMENT_RENDER is 'final' or 'draft', not {asked!r}")
    return asked


def device() -> str:
    """What is to render, as ``FILAMENT_DEVICE`` asks: ``CPU`` (the default) or ``GPU``. Stops on anything else."""
    asked = os.environ.get("FILAMENT_DEVICE", "CPU")
    if asked not in ("CPU", "GPU"):
        raise common.FigureError(f"FILAMENT_DEVICE is 'CPU' or 'GPU', not {asked!r}")
    return asked


def use_card() -> str:
    """Set Cycles to the first kind of graphics card in ``CARDS`` that has one; returns the kind and the card's name.

    Only graphics cards are switched on, not the processor beside them. Stops if the machine has none.
    """
    preferences = bpy.context.preferences.addons["cycles"].preferences
    for kind in CARDS:
        try:
            found = [one for one in preferences.get_devices_for_type(kind) if one.type == kind]
            if found:
                preferences.compute_device_type = kind
        except (TypeError, ValueError):                               # a kind this build of Blender does not know
            continue
        if found:
            for one in preferences.devices:
                one.use = one.type == kind
            return f"{kind}: {', '.join(one.name for one in found)}"
    raise common.FigureError("FILAMENT_DEVICE is 'GPU', but Blender finds no graphics card it can use")


def require_no_paths(blend: Path) -> None:
    """Stop unless a saved Blender file holds no path of this machine.

    The file is read back, unpacked if it is compressed, and searched for the home folder of whoever runs the script,
    the folder of the repository, its name, and the folder where the pictures are rendered, each in the way of
    writing paths of this machine and with forward slashes.
    """
    data = blend.read_bytes()
    if data.startswith(ZSTD):
        import zstandard                                              # installed with Blender's module
        data = zstandard.ZstdDecompressor().stream_reader(io.BytesIO(data), read_across_frames=True).read()
    home, render = Path.home(), BUILD / "render"
    marks = {str(home), home.as_posix(), str(common.ROOT), common.ROOT.as_posix(), common.ROOT.name, str(render),
             render.as_posix(), "build/render", "build\\render"}
    found = sorted(mark for mark in marks if mark and mark.encode("utf-8") in data)
    if found:
        raise common.FigureError(f"the Blender file {blend.name} keeps a path of this machine: {found[0]!r}")


def _runs(mask: np.ndarray) -> list[tuple[int, int]]:
    """The stretches of equal values of a sequence of booleans, as pairs of the first index and the one after the last."""
    turns = [0, *(np.flatnonzero(np.diff(mask.astype(np.int8))) + 1), len(mask)]
    return list(zip(turns[:-1], turns[1:]))


def linear(colour: str | Sequence[float]) -> tuple[float, float, float, float]:
    """A colour as the linear RGBA that Blender's shaders take, from an sRGB hex string or an sRGB triple in [0, 1]."""
    if isinstance(colour, str):
        colour = [int(colour.lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4)]
    c = np.asarray(colour[:3], dtype=float)
    out = np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    return float(out[0]), float(out[1]), float(out[2]), 1.0


def ramp(values, low: str, high: str, least: float | None = None, most: float | None = None) -> np.ndarray:
    """Linear RGBA colours, one for each value, running from one sRGB colour at the least value to another at the most."""
    values = np.asarray(values, dtype=float)
    least = float(values.min()) if least is None else least
    most = float(values.max()) if most is None else most
    t = np.clip((values - least) / max(most - least, 1e-300), 0, 1)[..., None]
    a = np.array([int(low.lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4)])
    b = np.array([int(high.lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4)])
    srgb = (1 - t) * a + t * b
    lin = np.where(srgb <= 0.04045, srgb / 12.92, ((srgb + 0.055) / 1.055) ** 2.4)
    return np.concatenate([lin, np.ones(lin.shape[:-1] + (1,))], axis=-1)


def _basis(axis) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """A right-handed orthonormal triple whose third vector is the given axis."""
    k = np.asarray(axis, dtype=float)
    k = k / np.linalg.norm(k)
    helper = np.array([0.0, 0.0, 1.0]) if abs(k[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    i = np.cross(helper, k)
    i /= np.linalg.norm(i)
    return i, np.cross(k, i), k


def _lathe(profile: Sequence[tuple[float, float]], sides: int) -> tuple[np.ndarray, list[tuple[int, ...]]]:
    """A solid of revolution about the z-axis from a profile of (radius, height) points; a radius of zero is an apex."""
    alpha = 2 * np.pi * np.arange(sides) / sides
    verts: list[tuple[float, float, float]] = []
    rings: list[list[int]] = []
    for radius, height in profile:
        if radius <= 1e-12:
            rings.append([len(verts)])
            verts.append((0.0, 0.0, float(height)))
        else:
            rings.append(list(range(len(verts), len(verts) + sides)))
            verts.extend((float(radius * np.cos(a)), float(radius * np.sin(a)), float(height)) for a in alpha)
    faces: list[tuple[int, ...]] = []
    for lower, upper in zip(rings[:-1], rings[1:]):
        for j in range(sides):
            jn = (j + 1) % sides
            if len(lower) == 1 and len(upper) == 1:
                continue
            if len(lower) == 1:
                faces.append((lower[0], upper[jn], upper[j]))
            elif len(upper) == 1:
                faces.append((lower[j], lower[jn], upper[0]))
            else:
                faces.append((lower[j], lower[jn], upper[jn], upper[j]))
    return np.array(verts), faces


def _place(verts: np.ndarray, origin, axis) -> np.ndarray:
    """Local coordinates (z along the axis) carried to the world: the origin plus x i + y j + z k."""
    i, j, k = _basis(axis)
    return np.asarray(origin, dtype=float) + verts[:, 0:1] * i + verts[:, 1:2] * j + verts[:, 2:3] * k


def _open_frames(points: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The tangent and a frame carried without twisting along an open polyline."""
    unit = np.gradient(points, axis=0)
    unit /= np.linalg.norm(unit, axis=1)[:, None]
    i, _, _ = _basis(unit[0])
    first = np.zeros_like(points)
    first[0] = i
    for n in range(1, len(points)):
        carried = first[n - 1] - (first[n - 1] @ unit[n]) * unit[n]
        first[n] = carried / np.linalg.norm(carried)
    return unit, first, np.cross(unit, first)


class Stage:
    """An empty photographic stage in a new Blender scene, and everything a figure's script does on it.

    ``extent`` is the radius of the models to be photographed, in the units the script works in: the backdrop and
    the softboxes are sized and placed by it, so that a scene looks the same whatever its units. ``aspect`` is the
    width of the picture over its height. The floor is the plane z = 0 and the models stand about the origin.
    """

    def __init__(self, script: str, extent: float, aspect: float = 16 / 9, backdrop: str = BACKDROP,
                 light: float = 1.0, world: float = 0.16, look: str = "AgX - Punchy",
                 exposure: float = 0.45):
        """Empty Blender, set up Cycles for the mode asked for, and build the backdrop and the lights."""
        self.script = Path(script).resolve()
        self.extent = float(extent)
        self.mode = mode()
        common.lettering()
        bpy.ops.wm.read_factory_settings(use_empty=True)
        self.scene = bpy.context.scene
        self.scene.name = self.script.stem
        self.labels: list[dict] = []
        self.overlays: list[Callable] = []
        self.computed: dict = {}
        self._materials: dict[tuple, object] = {}
        self._camera = None
        self._light = float(light)
        self._render(aspect, look, exposure)
        self._world(world)
        self._backdrop(backdrop)

    # ----- the scene -----------------------------------------------------------------------------------------

    def _render(self, aspect: float, look: str, exposure: float) -> None:
        """Cycles on the device asked for, a fixed seed, the picture's size for the mode, and the colour management."""
        setting = MODES[self.mode]
        scene, cycles = self.scene, self.scene.cycles
        scene.render.engine = "CYCLES"
        cycles.device = device()
        self.device = use_card() if cycles.device == "GPU" else "CPU"
        cycles.samples = setting["samples"]
        cycles.use_adaptive_sampling = True
        cycles.adaptive_threshold = setting["threshold"]
        cycles.seed = 0
        cycles.use_animated_seed = False
        cycles.use_denoising = True
        cycles.denoiser = "OPENIMAGEDENOISE"
        cycles.max_bounces, cycles.diffuse_bounces, cycles.glossy_bounces = 10, 4, 6
        cycles.transmission_bounces, cycles.transparent_max_bounces = 10, 12
        cycles.caustics_reflective = cycles.caustics_refractive = False
        cycles.sample_clamp_indirect = 8.0
        scene.render.resolution_x = setting["width"]
        scene.render.resolution_y = int(round(setting["width"] / aspect / 2)) * 2
        scene.render.resolution_percentage = 100
        scene.render.film_transparent = False
        scene.render.image_settings.file_format = "PNG"
        scene.render.image_settings.color_mode = "RGB"
        scene.view_settings.view_transform = "AgX"
        scene.view_settings.look = look
        scene.view_settings.exposure = exposure

    def _world(self, strength: float) -> None:
        """A plain white sky of the given strength, which fills the shadows from above."""
        world = bpy.data.worlds.new("Studio sky")
        self.scene.world = world
        background = next(n for n in world.node_tree.nodes if n.bl_idname == "ShaderNodeBackground")
        background.inputs["Color"].default_value = (1.0, 1.0, 1.0, 1.0)
        background.inputs["Strength"].default_value = strength

    def _backdrop(self, colour: str) -> None:
        """A seamless cove: a round floor that curves up into a wall all the way round, in matt paper."""
        s = self.extent
        floor, bend, wall = 15 * s, 6 * s, 16 * s
        profile = [(0.0, 0.0), (floor, 0.0)]
        profile += [(floor + bend * math.sin(a), bend * (1 - math.cos(a))) for a in np.linspace(0, np.pi / 2, 25)[1:]]
        profile += [(floor + bend, bend + wall)]
        verts, faces = _lathe(profile, 128)
        faces = [tuple(reversed(face)) for face in faces]             # the paper faces inwards and upwards
        self._object("Backdrop", verts, faces, self.material("matte", colour, roughness=0.92), sharp=None)

    def _lights(self, azimuth: float, target) -> None:
        """Three softboxes and a top light, aimed at the target and placed by the camera: key, fill, rim and overhead.

        The key is to the camera's left and above, the fill to its right and lower, the rim behind the models, so
        that the lighting is the same from whatever side a figure is photographed.
        """
        s, power = self.extent, self._light
        turn = np.array([[math.cos(azimuth), -math.sin(azimuth), 0.0], [math.sin(azimuth), math.cos(azimuth), 0.0],
                         [0.0, 0.0, 1.0]])
        boxes = [("Key softbox", (-0.60, -0.50, 0.63), 9.0, (2.8, 2.0), 680.0, (1.0, 0.975, 0.94)),
                 ("Fill softbox", (0.78, -0.50, 0.37), 10.0, (6.5, 4.5), 110.0, (0.93, 0.96, 1.0)),
                 ("Rim softbox", (0.30, 0.80, 0.52), 10.0, (4.5, 2.4), 300.0, (1.0, 1.0, 1.0)),
                 ("Top softbox", (0.0, 0.0, 1.0), 9.5, (8.0, 8.0), 110.0, (1.0, 1.0, 1.0))]
        for name, direction, distance, size, watts, colour in boxes:
            data = bpy.data.lights.new(name, "AREA")
            data.shape = "RECTANGLE"
            data.size, data.size_y = size[0] * s, size[1] * s
            data.energy = watts * power * s * s
            data.color = colour
            lamp = bpy.data.objects.new(name, data)
            self.scene.collection.objects.link(lamp)
            offset = Vector(turn @ np.asarray(direction)).normalized() * distance * s
            lamp.location = Vector(target) + offset
            lamp.rotation_euler = (-offset).to_track_quat("-Z", "Y").to_euler()
            lamp.visible_camera = False

    def camera(self, azimuth: float, elevation: float, target=(0.0, 0.0, 0.0), fit=None, lens: float = 75.0,
               margin: float = 1.06, room=(0.0, 0.0, 0.0, 0.0), distance: float | None = None,
               fstop: float | None = None) -> None:
        """Place the camera, and the lights by it: it looks at the target from the given azimuth and elevation, in degrees.

        Azimuth 0 looks along +y from the front, and a positive azimuth moves the camera to the right. With ``fit``,
        an array of points of the scene, the camera is moved back and its aim shifted until those points just fill
        the picture, less the margin and less the fractions ``room`` = (left, right, bottom, top) of its width and
        height, which are kept free for lettering; otherwise it stands at the given distance from the target. An
        f-number switches on a depth of field focused on the target.
        """
        scene = self.scene
        aspect = scene.render.resolution_x / scene.render.resolution_y
        az, el = math.radians(azimuth), math.radians(elevation)
        back = np.array([math.sin(az) * math.cos(el), -math.cos(az) * math.cos(el), math.sin(el)])
        right = np.array([math.cos(az), math.sin(az), 0.0])
        up = np.cross(right, -back)
        half_width, half_height = 18.0 / lens, 18.0 / lens / aspect          # tangents of the half angles of view
        aim = np.asarray(target, dtype=float)
        if fit is not None:
            points = np.asarray(fit, dtype=float).reshape(-1, 3)
            if not np.isfinite(points).all():
                raise common.FigureError("the points the camera is to fit are not finite")
            distance = 8.0 * self.extent if distance is None else distance
            low = (-1 + 2 * room[0], -1 + 2 * room[2])
            high = (1 - 2 * room[1], 1 - 2 * room[3])
            for _ in range(40):
                relative = points - (aim + distance * back)
                depth = -(relative @ back)
                x, y = (relative @ right) / depth / half_width, (relative @ up) / depth / half_height
                scale = margin * max((x.max() - x.min()) / (high[0] - low[0]), (y.max() - y.min()) / (high[1] - low[1]))
                shift_x = (x.max() + x.min()) / 2 - (high[0] + low[0]) / 2
                shift_y = (y.max() + y.min()) / 2 - (high[1] + low[1]) / 2
                aim = aim + float(depth.mean()) * (shift_x * half_width * right + shift_y * half_height * up)
                distance *= scale
                if abs(scale - 1) < 1e-6 and abs(shift_x) < 1e-6 and abs(shift_y) < 1e-6:
                    break
        elif distance is None:
            raise common.FigureError("the camera needs points to fit or a distance")
        data = bpy.data.cameras.new("Camera")
        data.lens, data.sensor_width, data.sensor_fit = lens, 36.0, "HORIZONTAL"
        where = Vector(aim + distance * back)
        cam = bpy.data.objects.new("Camera", data)
        scene.collection.objects.link(cam)
        cam.location = where
        cam.rotation_euler = (Vector(aim) - where).to_track_quat("-Z", "Y").to_euler()
        data.clip_start, data.clip_end = 0.01 * distance, 100 * distance + 60 * self.extent
        if fstop is not None:
            data.dof.use_dof, data.dof.focus_distance, data.dof.aperture_fstop = True, distance, fstop
        scene.camera = cam
        if self._camera is None:
            self._lights(az, aim)
        self._camera = cam
        bpy.context.view_layer.update()

    def project(self, point) -> tuple[float, float]:
        """Where the camera sees a point of the scene, as fractions of the picture's width and height from its lower left."""
        if self._camera is None:
            raise common.FigureError("a point was projected before the camera was placed")
        seen = world_to_camera_view(self.scene, self._camera, Vector([float(c) for c in point]))
        return float(seen.x), float(seen.y)

    # ----- the materials ---------------------------------------------------------------------------------------

    def material(self, kind: str, colour: str | Sequence[float] = "#808080", **settings):
        """A material of one of the studio's kinds, in the given sRGB colour; the same request returns the same material.

        ``enamel`` is glossy paint under a clear coat, ``satin`` a softer paint, ``matte`` paper or plaster,
        ``metal`` brushed metal, ``glass`` clear tinted glass whose shadow is light, ``ghost`` a frosted
        translucent plastic for a shape shown for reference, ``glow`` a surface that gives light, and ``painted``
        an enamel whose colour is read from the colours given to the mesh's points.
        """
        key = (kind, str(colour), tuple(sorted(settings.items())))
        if key in self._materials:
            return self._materials[key]
        made = bpy.data.materials.new(f"{kind} {colour if isinstance(colour, str) else ''}".strip())
        tree = made.node_tree
        shader = next(n for n in tree.nodes if n.bl_idname == "ShaderNodeBsdfPrincipled")
        out = next(n for n in tree.nodes if n.bl_idname == "ShaderNodeOutputMaterial")
        values = {"Base Color": linear(colour)}
        if kind == "enamel":
            values.update({"Roughness": 0.30, "Coat Weight": 0.6, "Coat Roughness": 0.06})
        elif kind == "satin":
            values.update({"Roughness": 0.48, "Sheen Weight": 0.15})
        elif kind == "matte":
            values.update({"Roughness": 0.85, "Specular IOR Level": 0.25})
        elif kind == "metal":
            values.update({"Metallic": 1.0, "Roughness": 0.27})
        elif kind == "glass":
            values.update({"Roughness": 0.02, "Transmission Weight": 1.0, "IOR": 1.45})
        elif kind == "ghost":
            values.update({"Roughness": 0.55, "Alpha": 0.30})
        elif kind == "glow":
            values.update({"Emission Color": linear(colour), "Emission Strength": 4.0, "Roughness": 0.5})
        elif kind == "painted":
            values.update({"Roughness": 0.34, "Coat Weight": 0.5, "Coat Roughness": 0.08})
        else:
            raise common.FigureError(f"the studio has no material of the kind {kind!r}")
        shadow = settings.pop("shadow", 0.82 if kind == "glass" else None)
        for name, value in {**values, **{k.replace("_", " ").title().replace("Ior", "IOR"): v
                                         for k, v in settings.items()}}.items():
            if name not in shader.inputs:
                raise common.FigureError(f"the material has no setting called {name!r}")
            shader.inputs[name].default_value = value
        if kind == "painted":
            attribute = tree.nodes.new("ShaderNodeAttribute")
            attribute.attribute_name = "Colour"
            tree.links.new(attribute.outputs["Color"], shader.inputs["Base Color"])
        if shadow is not None:                       # let most of the light through to the floor, as thin glass does
            path, clear, mix = (tree.nodes.new(n) for n in ("ShaderNodeLightPath", "ShaderNodeBsdfTransparent",
                                                           "ShaderNodeMixShader"))
            scale = tree.nodes.new("ShaderNodeMath")
            scale.operation = "MULTIPLY"
            scale.inputs[1].default_value = shadow
            tree.links.new(path.outputs["Is Shadow Ray"], scale.inputs[0])
            tree.links.new(scale.outputs[0], mix.inputs[0])
            tree.links.new(shader.outputs[0], mix.inputs[1])
            tree.links.new(clear.outputs[0], mix.inputs[2])
            tree.links.new(mix.outputs[0], out.inputs["Surface"])
        self._materials[key] = made
        return made

    def enamel(self, colour: str, **settings):
        """Glossy paint under a clear coat, in the given colour."""
        return self.material("enamel", colour, **settings)

    def metal(self, colour: str = STEEL, **settings):
        """Brushed metal, steel unless a colour is given."""
        return self.material("metal", colour, **settings)

    def glass(self, colour: str = GLASS, **settings):
        """Clear glass with a faint tint, whose shadow on the floor is light."""
        return self.material("glass", colour, **settings)

    def ghost(self, colour: str = common.GREY, **settings):
        """Frosted translucent plastic, for a shape that is shown only for reference."""
        return self.material("ghost", colour, **settings)

    # ----- the models ------------------------------------------------------------------------------------------

    def _object(self, name: str, verts, faces, material, colours=None, sharp: float | None = 32.0,
                indices: Sequence[int] | None = None, materials: Sequence | None = None):
        """A mesh object from points and faces, smooth except across edges sharper than the given angle in degrees."""
        verts = np.asarray(verts, dtype=float)
        if verts.ndim != 2 or verts.shape[1] != 3 or not np.isfinite(verts).all():
            raise common.FigureError(f"the mesh {name!r} is not made of finite points in space")
        mesh = bpy.data.meshes.new(name)
        mesh.from_pydata([tuple(v) for v in verts], [], [tuple(int(i) for i in face) for face in faces])
        mesh.update()
        mesh.shade_smooth()
        if sharp is not None:
            mesh.set_sharp_from_angle(angle=math.radians(sharp))
        for slot in (materials if materials is not None else [material]):
            mesh.materials.append(slot)
        if indices is not None:
            mesh.polygons.foreach_set("material_index", list(indices))
        if colours is not None:
            colours = np.asarray(colours, dtype=float)
            if colours.shape != (len(verts), 4) or not np.isfinite(colours).all():
                raise common.FigureError(f"the mesh {name!r} needs one finite RGBA colour for each of its points")
            layer = mesh.color_attributes.new(name="Colour", type="FLOAT_COLOR", domain="POINT")
            layer.data.foreach_set("color", colours.ravel())
        made = bpy.data.objects.new(name, mesh)
        self.scene.collection.objects.link(made)
        return made

    def tube(self, points, radius, material, closed: bool = True, sides: int = 24, colours=None, name: str = "Tube"):
        """A round tube swept along a curve: its centre line is the given points and its radius a constant or an array.

        A closed curve is an (N, 3) array as in ``figures/geometry.py``; an open one has rounded ends. Colours, one
        linear RGBA for each point of the curve, are painted along it for a ``painted`` material.
        """
        points = np.asarray(points, dtype=float)
        if closed:
            _, a, b = geometry.transport_frames(geometry.require_curve(points))
        else:
            _, a, b = _open_frames(points)
        n = len(points)
        radius = np.broadcast_to(np.asarray(radius, dtype=float), (n,))
        alpha = 2 * np.pi * np.arange(sides) / sides
        rings = (points[:, None, :] + radius[:, None, None] * (np.cos(alpha)[None, :, None] * a[:, None, :]
                                                              + np.sin(alpha)[None, :, None] * b[:, None, :]))
        verts = rings.reshape(-1, 3)
        faces = []
        for i in range(n if closed else n - 1):
            k = (i + 1) % n
            for j in range(sides):
                jn = (j + 1) % sides
                faces.append((i * sides + j, i * sides + jn, k * sides + jn, k * sides + j))
        paint = None if colours is None else np.repeat(np.asarray(colours, dtype=float), sides, axis=0)
        made = self._object(name, verts, faces, material, colours=paint, sharp=None)
        if not closed:
            shade = None if colours is None else np.asarray(colours, dtype=float)
            for end in (0, n - 1):
                self.sphere(points[end], float(radius[end]), material, name=f"{name} end",
                            colour=None if shade is None else shade[end])
        return made

    def sphere(self, centre, radius: float, material, name: str = "Sphere", colour=None, sides: int = 40):
        """A ball."""
        profile = [(radius * math.sin(t), -radius * math.cos(t)) for t in np.linspace(0, np.pi, sides // 2 + 1)]
        verts, faces = _lathe(profile, sides)
        paint = None if colour is None else np.tile(np.asarray(colour, dtype=float), (len(verts), 1))
        return self._object(name, _place(verts, centre, (0, 0, 1)), faces, material, colours=paint, sharp=None)

    def cylinder(self, start, end, radius: float, material, name: str = "Cylinder", sides: int = 48):
        """A solid round bar from one point to another."""
        start, end = np.asarray(start, dtype=float), np.asarray(end, dtype=float)
        height = float(np.linalg.norm(end - start))
        verts, faces = _lathe([(0, 0), (radius, 0), (radius, height), (0, height)], sides)
        return self._object(name, _place(verts, start, end - start), faces, material)

    def disc(self, centre, normal, radius: float, material, thickness: float | None = None, name: str = "Disc",
             sides: int = 96):
        """A round plate centred at a point and facing along a normal, with a thin rim."""
        thickness = 0.03 * radius if thickness is None else thickness
        normal = np.asarray(normal, dtype=float) / np.linalg.norm(normal)
        return self.cylinder(np.asarray(centre, dtype=float) - 0.5 * thickness * normal,
                             np.asarray(centre, dtype=float) + 0.5 * thickness * normal, radius, material, name, sides)

    def turned(self, profile: Sequence[tuple[float, float]], base, axis, material, name: str = "Turned solid",
               sides: int = 64, sharp: float | None = 32.0):
        """A solid of revolution: a profile of (radius, height) points turned about an axis through the base point."""
        verts, faces = _lathe(profile, sides)
        return self._object(name, _place(verts, base, axis), faces, material, sharp=sharp)

    def cone(self, base, vector, radius: float, material, name: str = "Cone", sides: int = 48):
        """A cone standing on a disc of the given radius centred at the base point, its apex at base + vector."""
        height = float(np.linalg.norm(vector))
        verts, faces = _lathe([(0, 0), (radius, 0), (0.04 * radius, height), (0, height)], sides)
        return self._object(name, _place(verts, base, vector), faces, material)

    def shell(self, base, axis, radius: float, height: float, wall: float, material, name: str = "Shell",
              sides: int = 96):
        """A round tube with a thin wall and open ends, such as a glass chamber: its inner radius and its height are given."""
        profile = [(radius, 0.0), (radius + wall, 0.0), (radius + wall, height), (radius, height), (radius, 0.0)]
        verts, faces = _lathe(profile, sides)
        return self._object(name, _place(verts, base, axis), faces, material)

    def sheet(self, grid, material, closed=(False, False), colours=None, name: str = "Sheet"):
        """A thin surface through a grid of points of shape (M, N, 3), closed along either direction if asked.

        It has no thickness, so it suits a ``ghost`` or a ``matte`` material and not ``glass``. Colours, one linear
        RGBA for each point, are painted on it for a ``painted`` material.
        """
        grid = np.asarray(grid, dtype=float)
        if grid.ndim != 3 or grid.shape[2] != 3:
            raise common.FigureError(f"the sheet {name!r} needs a grid of points of shape (M, N, 3), not {grid.shape}")
        m, n = grid.shape[:2]
        faces = []
        for i in range(m if closed[0] else m - 1):
            k = (i + 1) % m
            for j in range(n if closed[1] else n - 1):
                jn = (j + 1) % n
                faces.append((i * n + j, k * n + j, k * n + jn, i * n + jn))
        paint = None if colours is None else np.asarray(colours, dtype=float).reshape(-1, 4)
        return self._object(name, grid.reshape(-1, 3), faces, material, colours=paint, sharp=None)

    def arrow(self, start, vector, material, shaft: float, name: str = "Arrow", head: float = 2.6,
              head_length: float = 7.0):
        """One arrow from a point along a vector: a round shaft of the given radius and a conical head."""
        return self.arrows(np.asarray(start, dtype=float)[None, :], np.asarray(vector, dtype=float)[None, :],
                           material, shaft, name=name, head=head, head_length=head_length)

    def arrows(self, starts, vectors, material, shaft: float, name: str = "Arrows", head: float = 2.6,
               head_length: float = 7.0, full: float | None = None, sides: int = 16):
        """Arrows from the given points along the given vectors, as one mesh.

        ``shaft`` is the radius of the shaft of an arrow of the length ``full`` (the longest given, unless a length
        is named); the head is ``head`` times as wide and ``head_length`` shaft radii long. A shorter arrow is the
        same arrow made smaller, so that an arrow that shrinks to nothing does so in every direction. Vectors of
        length zero are left out.
        """
        starts, vectors = np.asarray(starts, dtype=float), np.asarray(vectors, dtype=float)
        lengths = np.linalg.norm(vectors, axis=1)
        full = float(lengths.max()) if full is None else float(full)
        verts, faces = [], []
        for origin, vector, length in zip(starts, vectors, lengths):
            if length < 1e-9 * max(full, 1e-300):
                continue
            a = shaft * min(1.0, length / full)
            tip = min(head_length * a, 0.5 * length)
            v, f = _lathe([(0, 0), (a, 0), (a, length - tip), (head * a, length - tip), (0.08 * a, length),
                           (0, length)], sides)
            offset = sum(len(block) for block in verts)
            verts.append(_place(v, origin, vector))
            faces.extend(tuple(i + offset for i in face) for face in f)
        if not verts:
            raise common.FigureError(f"{name!r} has no arrow of positive length")
        return self._object(name, np.concatenate(verts), faces, material)

    def ribbon(self, points, field, width: float, front, back, thickness: float | None = None, closed: bool = True,
               name: str = "Ribbon"):
        """A band from a curve to its push-off along a normal field, one material on each face.

        The band joins gamma to gamma + width * v / |v|. Its front, the face towards T x v, takes the first
        material, and its back and its two edges the second.
        """
        points, field = np.asarray(points, dtype=float), np.asarray(field, dtype=float)
        unit, _ = geometry.tangent(points) if closed else (_open_frames(points)[0], None)
        hat = field / np.linalg.norm(field, axis=1)[:, None]
        normal = np.cross(unit, hat)
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        half = 0.5 * (0.04 * width if thickness is None else thickness)
        n = len(points)
        corners = [points + half * normal, points + width * hat + half * normal,
                   points + width * hat - half * normal, points - half * normal]
        verts = np.concatenate(corners)
        faces, slots = [], []
        for i in range(n if closed else n - 1):
            k = (i + 1) % n
            for side, slot in ((0, 0), (1, 1), (2, 1), (3, 1)):
                p, q = side, (side + 1) % 4
                faces.append((p * n + i, p * n + k, q * n + k, q * n + i))
                slots.append(slot)
        return self._object(name, verts, faces, front, sharp=50.0, indices=slots, materials=[front, back])

    def relief(self, x, y, z, material, base: float = 0.0, colours=None, name: str = "Relief"):
        """A solid block whose top is the surface z(x, y) over a rectangular grid and whose sides fall to the base.

        ``x`` and ``y`` are the grid's coordinates and ``z`` the heights, of shape (len(x), len(y)). Colours, one
        linear RGBA for each height, are painted on the top for a ``painted`` material.
        """
        x, y, z = np.asarray(x, dtype=float), np.asarray(y, dtype=float), np.asarray(z, dtype=float)
        nx, ny = len(x), len(y)
        if z.shape != (nx, ny):
            raise common.FigureError(f"the heights of {name!r} have the shape {z.shape}, not {(nx, ny)}")
        gx, gy = np.meshgrid(x, y, indexing="ij")
        top = np.stack([gx, gy, z], axis=-1).reshape(-1, 3)
        faces = [(i * ny + j, (i + 1) * ny + j, (i + 1) * ny + j + 1, i * ny + j + 1)
                 for i in range(nx - 1) for j in range(ny - 1)]
        edge = ([i * ny for i in range(nx)] + [(nx - 1) * ny + j for j in range(1, ny)]
                + [i * ny + ny - 1 for i in range(nx - 2, -1, -1)] + [j for j in range(ny - 2, 0, -1)])
        foot = top[edge].copy()
        foot[:, 2] = base
        verts = np.concatenate([top, top[edge], foot])
        m, start = len(edge), len(top)
        for e in range(m):
            f = (e + 1) % m
            faces.append((start + e, start + m + e, start + m + f, start + f))
        faces.append(tuple(start + m + e for e in reversed(range(m))))
        paint = None
        if colours is not None:
            flat = np.asarray(colours, dtype=float).reshape(-1, 4)
            paint = np.concatenate([flat, flat[edge], flat[edge]])
        return self._object(name, verts, faces, material, colours=paint, sharp=40.0)

    def box(self, centre, size, material, name: str = "Box", bevel: float | None = None):
        """A block with softened edges, centred at a point, with the given lengths along x, y and z."""
        import bmesh

        size = np.asarray(size, dtype=float)
        mesh = bpy.data.meshes.new(name)
        build = bmesh.new()
        bmesh.ops.create_cube(build, size=1.0)
        for vert in build.verts:
            vert.co = Vector((vert.co.x * size[0], vert.co.y * size[1], vert.co.z * size[2]))
        bevel = 0.04 * float(size.min()) if bevel is None else bevel
        if bevel > 0:
            bmesh.ops.bevel(build, geom=list(build.edges), offset=bevel, segments=4, profile=0.5, affect="EDGES")
        build.to_mesh(mesh)
        build.free()
        mesh.shade_smooth()
        mesh.set_sharp_from_angle(angle=math.radians(40.0))
        mesh.materials.append(material)
        made = bpy.data.objects.new(name, mesh)
        made.location = Vector([float(c) for c in centre])
        self.scene.collection.objects.link(made)
        return made

    # ----- the lettering ---------------------------------------------------------------------------------------

    def label(self, text: str, at, offset=(0.0, 0.0), ha: str = "center", va: str = "center",
              size: float = common.BASE_PT, colour: str = common.INK, leader: bool = False,
              weight: str = "normal", over: Sequence[str] = ()) -> None:
        """Lettering at a point of the scene (three numbers) or of the picture (two fractions from its lower left).

        The offset moves the text from the point, in printer's points on the printed page; with ``leader`` a thin
        line joins the text to the point. Words must stand clear of every model but those whose names begin with
        one of ``over``, on which they belong, as the numbers of a dial do.
        """
        self.labels.append(dict(text=text, at=[float(c) for c in at], offset=(float(offset[0]), float(offset[1])),
                                ha=ha, va=va, size=float(size), colour=colour, leader=leader, weight=weight,
                                over=tuple(over)))

    def overlay(self, draw: Callable) -> None:
        """Ask for more to be drawn over the picture: ``draw(ax, project)`` is called with the axes of the overlay.

        The axes run from 0 to 1 across the picture and up it, and ``project`` gives the place of a point of the scene.
        """
        self.overlays.append(draw)

    def _compose(self, rendered: Path, out: Path) -> list[dict]:
        """Lay the lettering over the rendered picture and write the result as a JPEG; returns the labels as placed."""
        common.style()
        picture = plt.imread(rendered)
        height, width = picture.shape[:2]
        dpi = width / common.TEXT_WIDTH_IN
        fig = plt.figure(figsize=((width + 0.01) / dpi, (height + 0.01) / dpi), dpi=dpi)
        ax = fig.add_axes((0, 0, 1, 1))
        ax.imshow(picture, extent=(0, 1, 0, 1), aspect="auto", interpolation="none")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis("off")
        placed, notes = [], []
        for label in self.labels:
            x, y = self.project(label["at"]) if len(label["at"]) == 3 else label["at"]
            if not (0 <= x <= 1 and 0 <= y <= 1):
                plt.close(fig)
                raise common.FigureError(f"the label {label['text']!r} falls outside the picture, at ({x:.2f}, {y:.2f})")
            notes.append(ax.annotate(label["text"], xy=(x, y), xytext=label["offset"], textcoords="offset points",
                                     ha=label["ha"], va=label["va"], fontsize=label["size"], color=label["colour"],
                                     fontweight=label["weight"], annotation_clip=False))
            if label["leader"]:
                ax.plot([x], [y], marker="o", ms=2.2, color=label["colour"], mec="white", mew=0.4, clip_on=False)
            placed.append({"text": label["text"], "x": round(x, 4), "y": round(y, 4)})
        for draw in self.overlays:
            draw(ax, self.project)
        words = [note for note in ax.texts if note.get_text().strip()]         # the labels first, then the overlays'
        over = [label["over"] for label in self.labels] + [()] * (len(words) - len(notes))
        try:
            boxes = self._words_fit(fig, words)
            self._words_clear(rendered, [word.get_text() for word in words], boxes, over, dpi / 72)
        except common.FigureError:
            plt.close(fig)
            raise
        for label, spot, box in zip(self.labels, placed, boxes):
            if label["leader"]:
                self._leader(ax, picture, box, (spot["x"] * width, spot["y"] * height), label["colour"], dpi / 72)
        try:
            common.require_clear_words(fig, margin=0.0)              # no line drawn over the picture crosses words
        except common.FigureError:
            plt.close(fig)
            raise
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out, format="jpg", dpi=dpi, pil_kwargs=JPEG)
        plt.close(fig)
        return placed

    def _mask(self, out: Path, without: Sequence[str] = ()) -> np.ndarray:
        """Where the models stand in the picture: an array of its size, true wherever a model covers the backdrop.

        The scene is rendered again with the same camera and size, the backdrop and the models whose names begin with
        one of ``without`` hidden and every other model opaque, whatever it is made of, so that glass counts too and
        shadows do not. Every setting changed for it is put back, also on an error. The mask is written to ``out``.
        """
        scene, cycles, render = self.scene, self.scene.cycles, self.scene.render
        hidden = [made for made in scene.objects if made.name.startswith(("Backdrop", *without))]
        flat = bpy.data.materials.new("Mask")
        if flat.node_tree is None:
            flat.use_nodes = True
        tree = flat.node_tree
        tree.nodes.clear()
        surface = tree.nodes.new("ShaderNodeOutputMaterial").inputs["Surface"]
        tree.links.new(tree.nodes.new("ShaderNodeEmission").outputs["Emission"], surface)
        wanted = [(made, "hide_render", True) for made in hidden]
        wanted += [(render, "film_transparent", True), (render, "filepath", str(out)),
                   (render.image_settings, "color_mode", "RGBA"), (cycles, "samples", 1),
                   (cycles, "use_adaptive_sampling", False), (cycles, "use_denoising", False),
                   (self._camera.data.dof, "use_dof", False), (bpy.context.view_layer, "material_override", flat)]
        kept = [(owner, name, getattr(owner, name)) for owner, name, _ in wanted]
        try:
            for owner, name, value in wanted:
                setattr(owner, name, value)
            bpy.ops.render.render(write_still=True)
        finally:
            for owner, name, value in kept:
                setattr(owner, name, value)
            bpy.data.materials.remove(flat)
        return plt.imread(out)[..., 3] > 0.5

    def _words_clear(self, rendered: Path, words: list[str], boxes: list, over: list[tuple], point: float) -> None:
        """Stop if any words of the picture lie over a model, or within ``CLEAR_PT`` of one.

        ``over`` gives, for each piece of lettering, the beginnings of the names of the models it is meant to stand
        on, which are left out of the mask for it; ``point`` is the pixels of a printer's point.
        """
        masks, pad = {}, CLEAR_PT * point
        for text, box, allowed in zip(words, boxes, over):
            if allowed not in masks:
                name = f"{rendered.stem}_mask{len(masks) or ''}.png"
                masks[allowed] = self._mask(rendered.with_name(name), allowed)
            mask = masks[allowed]
            height, width = mask.shape
            left, right = max(math.floor(box.x0 - pad), 0), min(math.ceil(box.x1 + pad), width)
            top, bottom = max(math.floor(height - box.y1 - pad), 0), min(math.ceil(height - box.y0 + pad), height)
            if mask[top:bottom, left:right].any():
                raise common.FigureError(f"the words {text!r} lie over a model, or within {CLEAR_PT:g} points of one")

    @staticmethod
    def _leader(ax, picture: np.ndarray, box, end: tuple[float, float], colour: str, point: float) -> None:
        """Draw the thin line from the words to what they name: in their colour, or white where what is under it is dark.

        ``box`` and ``end`` are in pixels from the lower left of the picture, and ``point`` is the pixels of a
        printer's point. The line runs towards the middle of the words and stops just short of them. It is read every
        half point: where the picture under it is darker than ``DARK`` it is white, so that the white begins and ends
        within half a point of the edges of what is dark. A light gap of under two points inside a dark stretch is a
        highlight, and keeps the white; a dark stretch of under six points is a fleck, or a thin line crossed, and
        keeps the colour of the words.
        """
        height, width = picture.shape[:2]
        end, middle = np.asarray(end, dtype=float), np.array([0.5 * (box.x0 + box.x1), 0.5 * (box.y0 + box.y1)])
        half = np.array([0.5 * (box.x1 - box.x0), 0.5 * (box.y1 - box.y0)]) + 2.5 * point
        away = end - middle
        share = float(np.min(half / np.maximum(np.abs(away), 1e-9)))
        if share >= 1:
            return
        start = middle + share * away
        count = max(int(np.linalg.norm(end - start) / (0.5 * point)), 2)
        line = start + np.linspace(0, 1, count + 1)[:, None] * (end - start)
        mids = 0.5 * (line[:-1] + line[1:])
        across = np.clip(mids[:, 0].astype(int), 0, width - 1)
        down = np.clip(height - 1 - mids[:, 1].astype(int), 0, height - 1)
        srgb = picture[down, across, :3].astype(float)
        light = np.where(srgb <= 0.04045, srgb / 12.92, ((srgb + 0.055) / 1.055) ** 2.4) @ [0.2126, 0.7152, 0.0722]
        dark = light < DARK                                           # read at each half point, so the edges are kept
        for a, b in _runs(dark):                                      # a light gap under two points is a highlight
            if not dark[a] and 0 < a and b < count and b - a < 4:
                dark[a:b] = True
        for a, b in _runs(dark):                                      # a dark stretch under six points is a fleck
            if dark[a] and b - a < 12:
                dark[a:b] = False
        line = line / [width, height]
        turns = [a for a, _ in _runs(dark)] + [count]
        runs = [line[a:b + 1] for a, b in zip(turns[:-1], turns[1:])]
        ax.add_collection(LineCollection(runs, colors=["white" if dark[a] else colour for a in turns[:-1]],
                                         linewidths=0.6, capstyle="butt", zorder=2.5), autolim=False)

    def _words_fit(self, fig, notes) -> list:
        """Stop unless all lettering, of the labels and of the overlays, lies inside the picture and no two pieces overlap.

        The boxes compared are those of the words alone, without their leaders, as matplotlib sets them. For the
        test of overlap each box is drawn in by a tenth of its height all round, so that two rows of words set close
        under one another are not taken to collide. Returns the box of each piece, in pixels.
        """
        fig.canvas.draw()
        frame, boxes, whole = fig.bbox, [], []
        for note in notes:
            note.get_window_extent()                                  # places the words by their offset
            box = Text.get_window_extent(note)
            if box.x0 < frame.x0 - 0.5 or box.x1 > frame.x1 + 0.5 or box.y0 < frame.y0 - 0.5 or box.y1 > frame.y1 + 0.5:
                raise common.FigureError(f"the words {note.get_text()!r} run off the picture")
            whole.append(box)
            inset = 0.1 * box.height
            boxes.append((note.get_text(), box.x0 + inset, box.x1 - inset, box.y0 + inset, box.y1 - inset))
        for i, (one, ax0, ax1, ay0, ay1) in enumerate(boxes):
            for other, bx0, bx1, by0, by1 in boxes[i + 1:]:
                if ax0 < bx1 and bx0 < ax1 and ay0 < by1 and by0 < ay1:
                    raise common.FigureError(f"the words {one!r} and {other!r} overlap")
        return whole

    def _forget_paths(self, name: str) -> None:
        """Leave no path of this machine in the scene or in the interface that the Blender file keeps.

        Each field is filled to its end before it is set, so that no part of an earlier, longer path stays behind the
        new one: the output path becomes ``//`` and ``name``, beside the Blender file wherever it is opened, and the
        folder of every file browser of the interface becomes empty.
        """
        self.scene.render.filepath = "_" * FIELD
        self.scene.render.filepath = f"//{name}"
        for screen in bpy.data.screens:
            for area in screen.areas:
                for space in area.spaces:
                    if space.type == "FILE_BROWSER" and space.params is not None:
                        space.params.directory = b"_" * FIELD
                        space.params.directory = b""

    def finish(self, names: list[str], kind: str) -> Path:
        """Photograph the scene, letter the picture, and in the final mode save the Blender file and the record.

        ``names`` are the result files the figure was made from and ``kind`` says what it is. Returns the picture.
        """
        if kind not in common.KINDS:
            raise common.FigureError(f"a figure is a schematic or a plot of computed numbers, not {kind!r}")
        if self._camera is None:
            raise common.FigureError("the scene has no camera")
        stem = self.script.with_suffix("")
        rendered = BUILD / "render" / f"{stem.name}.png"
        rendered.parent.mkdir(parents=True, exist_ok=True)
        self.scene.render.filepath = str(rendered)
        bpy.ops.render.render(write_still=True)
        final = self.mode == "final"
        picture = stem.with_suffix(".jpg") if final else BUILD / "drafts" / f"{stem.name}.jpg"
        placed = self._compose(rendered, picture)
        if final:
            for label in self.labels:
                if len(label["at"]) == 3:
                    empty = bpy.data.objects.new(f"Label: {label['text']}", None)
                    empty.empty_display_size = 0.03 * self.extent
                    empty.location = Vector(label["at"])
                    self.scene.collection.objects.link(empty)
            note = bpy.data.texts.new("About this file")
            note.write(f"The scene of {common.rel(stem.with_suffix('.jpg'))}, as it was photographed.\n"
                       f"It was built by the script {common.rel(self.script)} with figures/studio.py, and running\n"
                       "that script builds it again. The lettering of the figure is not in the scene: it is laid\n"
                       "over the rendered picture by the script, at the empties named 'Label: ...'.\n")
            self._forget_paths(stem.name)
            bpy.context.preferences.filepaths.save_version = 0
            blend = stem.with_suffix(".blend")
            bpy.ops.wm.save_as_mainfile(filepath=str(blend), compress=True, check_existing=False)
            try:
                require_no_paths(blend)
            except common.FigureError:
                blend.unlink(missing_ok=True)
                raise
            render = {"blender": bpy.app.version_string, "engine": "Cycles", "samples": self.scene.cycles.samples,
                      "device": self.device, "width": self.scene.render.resolution_x, "height": self.scene.render.resolution_y}
            common.write_record(self.script, names, kind, extra=[common.FIGURES / "studio.py",
                                                                 common.FIGURES / "geometry.py"],
                                more={"render": render, "labels": placed, "computed": self.computed})
        print(f"{picture.relative_to(common.ROOT)} ({self.mode})", file=sys.stderr)
        return picture
