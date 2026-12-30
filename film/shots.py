"""The film's ten shots as shapes, cameras and events: what is in the picture at every frame, before Blender draws it.

What it is for: the film of the explainer site. Each function below makes one shot of ``film/narration.json``, in its
order, from shapes the paper's results give and at the moments its two readings reach. Every shot is a schematic, or a
picture of computed shapes in an order; none is a motion in time, because the paper has no law of motion.

What it reads: ``filament.website.shapes``, the shapes of the explainer site, with their own guards; ``film/narration.py``
for the length of each shot and the second of each event; and ``CITATION.cff`` for the words of the last shot.
What it writes: nothing. ``film/render.py`` builds each shot in Blender and ``film/letter.py`` letters it.
How it is run: ``python film/shots.py`` makes every shot, runs the guards and prints one line for each.

A shot is a ``Shot``: its frames; its ``Part`` meshes, each with its points at some frames (between two of them points move
straight) and, where it fades, its opacity at some frames; and its ``Look``, the camera at every frame.

Guards, each of which stops the script: a part that leaves the picture or enters the strip kept for the lettering; a mesh
that is not finite; a key outside the shot; keys of one part with different numbers of points.
"""
from __future__ import annotations

import functools
import math
import re
from dataclasses import dataclass, field as made_by
from typing import Callable

import numpy as np
from scipy.interpolate import PchipInterpolator

import narration
from narration import shot as closing

FilmError, website, ROOT = closing.FilmError, closing.website, closing.ROOT
RATE, SIZE, STRIP = closing.RATE, closing.SIZE, closing.STRIP
BAND, STRING, EDGE = closing.BAND, closing.STRING, closing.EDGE
BLUE, ORANGE, FRONT, BACK, WHITE = closing.BLUE, closing.ORANGE, closing.FRONT, closing.BACK, closing.WHITE
GHOST, COOL, PALE, GOLD = "#9fb4cc", "#5f7288", "#dfe6ee", "#e2b45a"
WORDS = 980                              # where the words of the last shot begin, in pixels from the left
SIDES, EVERY, DRAWN = 16, 6, 384         # sides of a tube; frames between two stored shapes; about how many points a curve is drawn with
CLEAR = 40                               # the least clear space round the models, in pixels
UP = np.array([0.0, 0.0, 1.0])


@dataclass
class Part:
    """One mesh: its faces, its colour (two for the two faces of a band), its points at some frames and its opacity at some."""
    name: str
    faces: list
    colour: str | tuple[str, str]
    keys: dict[int, np.ndarray]
    alpha: dict[int, float] | None = None
    heat: np.ndarray | None = None                              # for a painted part: (costs, points), each from 0 to 1
    lit: dict[int, list[float]] | None = None                   # for a painted part: how strongly each cost is painted
    framed: bool = True                                         # whether the camera must keep it in the picture
    sharp: float | None = None


@dataclass
class Look:
    """The camera at a frame: the point it looks at, its angles in degrees and its distance."""
    target: np.ndarray
    azimuth: float
    elevation: float
    distance: float

    def back(self) -> np.ndarray:
        """The direction from the target to the camera."""
        az, el = math.radians(self.azimuth), math.radians(self.elevation)
        return np.array([math.sin(az) * math.cos(el), -math.cos(az) * math.cos(el), math.sin(el)])

    def seen(self, points: np.ndarray) -> np.ndarray:
        """Where points fall in the picture, in pixels from its top left corner."""
        back, az = self.back(), math.radians(self.azimuth)
        right = np.array([math.cos(az), math.sin(az), 0.0])
        away = np.atleast_2d(points) - (self.target + self.distance * back)
        size = closing.LENS / 36 * SIZE[0] / -(away @ back)
        return np.stack([SIZE[0] / 2 + size * (away @ right),
                         SIZE[1] / 2 - size * (away @ np.cross(back, right)) + closing.SHIFT * SIZE[0]], axis=1)


@dataclass
class Shot:
    """A shot: its number, title, frames, events in frames, parts, camera, and the numbers its lettering shows at a frame."""
    number: int
    title: str
    frames: int
    events: dict[str, int]
    parts: list[Part]
    look: Callable[[float], Look]
    shown: Callable[[float], dict] = lambda frame: {}
    extra: dict = made_by(default_factory=dict)


# ----- pieces of geometry ------------------------------------------------------------------------------------------

def finer(values: np.ndarray) -> np.ndarray:
    """A closed row of points at two or three times as many places, by the trigonometric curve through them."""
    values = np.asarray(values, dtype=float)
    n, half = len(values), len(values) // 2
    times = max(1, round(DRAWN / n))
    spectrum = np.fft.fft(values, axis=0)
    padded = np.zeros((n * times, *values.shape[1:]), dtype=complex)
    padded[:half], padded[-half + 1:] = spectrum[:half], spectrum[-half + 1:]
    padded[half] = padded[-half] = spectrum[half] / 2
    return (np.fft.ifft(padded, axis=0) * times).real


def tube(points: np.ndarray, across: np.ndarray, radius: float, closed: bool = True) -> np.ndarray:
    """The points of a tube about a curve, laid out from a direction across it, which turns smoothly along it."""
    along = np.roll(points, -1, axis=0) - np.roll(points, 1, axis=0) if closed else np.gradient(points, axis=0)
    along /= np.linalg.norm(along, axis=1)[:, None]
    a = across - (across * along).sum(1)[:, None] * along
    size = np.linalg.norm(a, axis=1)
    if size.min() < 1e-6:
        raise FilmError("a tube has no direction across it somewhere")
    a /= size[:, None]
    b, w = np.cross(along, a), 2 * np.pi * np.arange(SIDES) / SIDES
    return (points[:, None] + radius * (np.cos(w)[None, :, None] * a[:, None] + np.sin(w)[None, :, None] * b[:, None])).reshape(-1, 3)


def tube_faces(n: int, closed: bool = True) -> list[tuple[int, ...]]:
    """The faces of ``tube``."""
    return [(i * SIDES + j, i * SIDES + (j + 1) % SIDES, (i + 1) % n * SIDES + (j + 1) % SIDES, (i + 1) % n * SIDES + j)
            for i in range(n if closed else n - 1) for j in range(SIDES)]


def band_parts(name: str, states: dict[int, tuple[np.ndarray, np.ndarray]], across: Callable | None = None, thick: float = 1.0) -> list[Part]:
    """The string, the bright edge and the coloured band between them, for (points, arrows) at some frames.

    ``across`` gives the direction the tubes are laid out from; it is the arrows' own unless some arrow vanishes.
    """
    way = across or (lambda points, arrows: arrows)
    n = len(next(iter(states.values()))[0])
    return [Part(f"{name} string", tube_faces(n), BLUE, {f: tube(p, way(p, v), thick * STRING) for f, (p, v) in states.items()}),
            Part(f"{name} edge", tube_faces(n), ORANGE, {f: tube(p + v, way(p, v), thick * EDGE) for f, (p, v) in states.items()}),
            Part(f"{name} band", [(i, (i + 1) % n, n + (i + 1) % n, n + i) for i in range(n)], (FRONT, BACK),
                 {f: np.concatenate([p, p + v]) for f, (p, v) in states.items()})]


def _solids():
    """The unit arrow, and the collar at its foot: turned solids along the z-axis."""
    import studio
    return (studio._lathe([(0, 0), (0.030, 0), (0.030, 0.58), (0.078, 0.58), (0, 1.0)], 20),
            studio._lathe([(0.8 * STRING, -0.020), (1.45 * STRING, -0.016), (1.45 * STRING, 0.016), (0.8 * STRING, 0.020)], 40))


def arrow_verts(starts: np.ndarray, vectors: np.ndarray, slim: float = 1.0) -> np.ndarray:
    """Arrows as one mesh, each made smaller in every direction as it gets short, down to nothing."""
    import studio
    (solid, _), _ = _solids()
    out = []
    for start, v in zip(np.atleast_2d(starts), np.atleast_2d(vectors)):
        size = float(np.linalg.norm(v))
        thick = slim * closing.thickness(size)
        out.append(studio._place(solid * [thick, thick, size], start, v) if size > 1e-9 else np.repeat(start[None], len(solid), axis=0))
    return np.concatenate(out)


def arrow_faces(count: int) -> list[tuple[int, ...]]:
    """The faces of ``arrow_verts``."""
    (solid, faces), _ = _solids()
    return [tuple(i + k * len(solid) for i in face) for k in range(count) for face in faces]


def marker(name: str, states: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]]) -> list[Part]:
    """The white arrow and its collar, for (foot, arrow, direction of the string there) at some frames."""
    import studio
    _, (ring, faces) = _solids()

    def collar(foot, v, along):
        """The collar, which sinks into the string as the arrow vanishes."""
        size = closing.thickness(closing.WIDE * float(np.linalg.norm(v)))
        return studio._place(ring * [size, size, 1.0], foot, along)
    return [Part(f"{name} arrow", arrow_faces(1), WHITE, {f: arrow_verts(p, closing.WIDE * v) for f, (p, v, _) in states.items()}, sharp=40.0),
            Part(f"{name} collar", faces, WHITE, {f: collar(*one) for f, one in states.items()}, sharp=40.0)]


def circle(radius: float, psi: Callable[[np.ndarray], np.ndarray], n: int = 384) -> tuple[np.ndarray, np.ndarray]:
    """A flat ring and its arrows, for a field given as a complex function of the angle round it."""
    phi = 2 * np.pi * np.arange(n) / n
    inward, value = -np.stack([np.cos(phi), np.sin(phi), 0 * phi], axis=1), psi(phi)
    return -radius * inward, BAND * (value.real[:, None] * inward + value.imag[:, None] * UP)


# ----- pieces of time ------------------------------------------------------------------------------------------------

def ease(frame: float, start: float, end: float) -> float:
    """From 0 at one frame to 1 at another, starting and stopping softly."""
    x = min(1.0, max(0.0, (frame - start) / (end - start)))
    return x * x * x * (10 - 15 * x + 6 * x * x)


def every(start: float, end: float, step: int = EVERY) -> list[int]:
    """The frames at which a shape is stored between two frames, with both ends."""
    return sorted({int(round(start)), *range(int(math.ceil(start)), int(end), step), int(round(end))})


def pulse(*points: tuple[float, float]) -> dict[int, float]:
    """An opacity that goes straight from one (frame, value) to the next."""
    return {int(round(f)): float(v) for f, v in points}


def mix(low: list[dict], place: float, *names: str) -> list[np.ndarray]:
    """The named values of a list of shapes at a place between its first (0) and its last (1)."""
    x = min(1.0, max(0.0, place)) * (len(low) - 1)
    k = min(len(low) - 2, int(x))
    return [(1 - x + k) * np.asarray(low[k][name], dtype=float) + (x - k) * np.asarray(low[k + 1][name], dtype=float) for name in names]


def corners(part: Part, frame: float) -> np.ndarray:
    """A part's points at a frame."""
    at = sorted(part.keys)
    k = int(np.clip(np.searchsorted(at, frame), 1, max(1, len(at) - 1)))
    if len(at) == 1 or frame <= at[0]:
        return part.keys[at[0]]
    a, b = at[k - 1], at[k]
    t = min(1.0, (frame - a) / (b - a))
    return (1 - t) * part.keys[a] + t * part.keys[b]


def opacity(part: Part, frame: float) -> float:
    """A part's opacity at a frame."""
    if part.alpha is None:
        return 1.0
    at = sorted(part.alpha)
    return float(np.interp(frame, at, [part.alpha[f] for f in at]))


def inside(look: Look, points: np.ndarray, clear: float = CLEAR) -> bool:
    """Whether points are in the picture, above the strip and clear of its edges."""
    at = look.seen(points)
    return bool(at.min() >= clear and at[:, 0].max() <= SIZE[0] - clear and at[:, 1].max() <= SIZE[1] - STRIP - clear)


def fitted(parts: list[Part], frames: int, aim: Callable[[float], tuple], clear: float = CLEAR + 6, cut: int | None = None) -> Callable[[float], Look]:
    """A camera that keeps one distance, the least from which every part it must show stays in the picture all through.

    ``aim`` gives the target, the azimuth and the elevation at a frame, and may give a factor by which the distance is larger.
    With ``cut``, a frame in the dark, the camera has one distance before it and another from it on.
    """
    if cut is not None:
        first, then = _fitted(parts, range(0, cut), aim, clear), _fitted(parts, range(cut, frames + 1), aim, clear)
        return lambda frame: first(frame) if frame < cut else then(frame)
    return _fitted(parts, range(0, frames + 1), aim, clear)


def _fitted(parts: list[Part], sampled: range, aim: Callable[[float], tuple], clear: float) -> Callable[[float], Look]:
    """``fitted`` for one stretch of frames."""
    sampled = [*sampled[::6], sampled[-1]]
    seen = {f: np.concatenate([corners(p, f)[::7] for p in parts if p.framed and opacity(p, f) > 0.01] or [np.zeros((1, 3))]) for f in sampled}

    def stands(distance: float) -> bool:
        """Whether every sampled frame is inside at a distance."""
        for f in sampled:
            target, az, el, *more = aim(f)
            if not inside(Look(np.asarray(target, float), az, el, distance * (more[0] if more else 1)), seen[f], clear):
                return False
        return True
    near, far = 2.0, 40.0
    if not stands(far):
        raise FilmError("no camera keeps the shot in the picture")
    while far - near > 0.01:
        middle = (near + far) / 2
        near, far = (near, middle) if stands(middle) else (middle, far)

    def look(frame: float) -> Look:
        """The camera at a frame."""
        target, az, el, *more = aim(frame)
        return Look(np.asarray(target, float), az, el, far * (more[0] if more else 1))
    return look


# ----- the ten shots ---------------------------------------------------------------------------------------------------

def question(data: dict, t: dict, last: int) -> dict:
    """1. The band turns slowly, then bends and crosses over itself, and its turn is shared between twisting and crossing."""
    place = lambda f: ease(f, t["bend"], t["stays"] + 30)                    # noqa: E731
    states = {}
    for f in [0, *every(t["bend"], t["stays"] + 30), last]:
        points, field = mix(data["bend"], place(f), "points", "field")
        states[f] = finer(points), 0.3 * finer(field)
    parts = band_parts("Band", states, thick=0.8)

    def shown(frame: float) -> dict:
        """How the one turn is shared."""
        writhe = abs(float(mix(data["bend"], place(frame), "Wr")[0]))
        return {"writhe": writhe, "twist": 1 - writhe}
    return dict(parts=parts, shown=shown, look=fitted(parts, last, lambda f: ((0, 0, 0), 42 + 46 * f / last, 40 + 20 * place(f))))


def thing(data: dict, t: dict, last: int) -> dict:
    """2. The band fades to a string with arrows, one arrow shortens and grows again, and the band returns."""
    points, unit = finer(data["object"]["points"]), 0.34 * finer(data["object"]["field"])
    n, view = len(points), lambda f: ((0, 0, 0), 14 + 26 * f / last, 34)     # noqa: E731
    middle = Look(np.zeros(3), *view(t["narrow"])[1:], 9.0)
    side = np.linalg.norm(np.cross(unit, middle.back()), axis=1) / np.linalg.norm(unit, axis=1)      # 1 for an arrow seen from its side
    here = int(np.argmax(np.where(side > 0.8, points @ (middle.back() * [1, 1, 0]), -9)))
    off = np.abs((np.arange(n) - here + n / 2) % n - n / 2) / n
    first = lambda f: 0.72 * ease(f, t["band"] - 6, t["band"] + 34) * (1 - ease(f, t["band"] + 52, t["band"] + 100))      # noqa: E731
    second = lambda f: 0.93 * ease(f, t["narrow"] - 36, t["narrow"] + 22) * (1 - ease(f, t["narrow"] + 52, t["narrow"] + 112))      # noqa: E731
    short = lambda f: max(first(f), second(f))                                # noqa: E731
    field = lambda f: unit * (1 - short(f) * np.exp(-(off / 0.06) ** 2))[:, None]            # noqa: E731
    moving = sorted({0, last, *every(t["band"] - 6, t["band"] + 100), *every(t["narrow"] - 36, min(last, t["narrow"] + 112))})
    parts = band_parts("Band", {f: (points, field(f)) for f in moving}, across=lambda p, v: unit, thick=1.15)
    fade = pulse((0, 1), (34, 1), (76, 0), (t["band"], 0), (t["band"] + 44, 1), (last, 1))
    parts[1].alpha = parts[2].alpha = fade
    some = np.arange(here % 12, n, 12)
    grown = lambda f: ease(f, t["arrows"] - 22, t["arrows"] + 30)            # noqa: E731
    arrows = {f: arrow_verts(points[some], 0.97 * grown(f) * field(f)[some], slim=0.55)
              for f in sorted({0, *every(t["arrows"] - 22, t["arrows"] + 30), *moving})}
    parts.append(Part("Arrows", arrow_faces(len(some)), ORANGE, arrows, sharp=40.0))
    return dict(parts=parts, look=fitted(parts, last, view), shown=lambda f: {"least": 1 - short(f)}, extra={"here": here})


def score(data: dict, t: dict, last: int) -> dict:
    """3. Five costs light up on one loop, one after another."""
    turn = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])      # the loop's long way across the picture
    points, field = finer(np.asarray(data["costs"]["points"]) @ turn.T), 0.3 * finer(np.asarray(data["costs"]["field"]) @ turn.T)
    n = len(points)
    values = [np.asarray(one["values"], dtype=float) for one in data["costs"]["densities"]]
    values = [np.full(len(v), 0.75) if v.max() == 0 else v for v in values]                # the same everywhere: one colour
    around = np.arange(n) * len(values[0]) / n
    heat = np.stack([np.repeat(np.interp(around, np.arange(len(v) + 1), [*v, v[0]]), SIDES) for v in values])
    names, on = ["length", "bending", "turning", "size", "apart"], {0: [0.0] * 5}
    for k, name in enumerate(names):
        at = t[name] - 6
        on[at] = [float(k and j == k - 1) for j in range(5)]
        on[at + 16] = [float(j == k) for j in range(5)]
    on[last] = on[max(on)]
    parts = [Part("String", tube_faces(n), "painted", {0: tube(points, field, 1.5 * STRING)}, heat=heat, lit=dict(sorted(on.items())))]
    some = np.arange(0, n, 17)
    parts.append(Part("Arrows", arrow_faces(len(some)), WHITE, {0: arrow_verts(points[some], field[some], slim=0.5)}, sharp=40.0,
                      alpha=pulse((0, 0), (t["turning"] - 8, 0), (t["turning"] + 12, 1), (t["apart"] - 8, 1), (t["apart"] + 12, 0), (last, 0))))
    shown = lambda f: {"filled": [ease(f, t[name] - 4, t[name] + 22) for name in names],                          # noqa: E731
                       "now": max((k for k, name in enumerate(names) if f >= t[name] - 2), default=None)}
    return dict(parts=parts, shown=shown, look=fitted(parts, last, lambda f: ((0, 0, 0), -14 + 28 * f / last, 56)))


def counting(data: dict, t: dict, last: int) -> dict:
    """4. Three rings, with no turns, one and two. A white arrow travels round each and the count appears."""
    places, parts, start, end = (-3.55, -0.62, 3.5), [], 40, t["none"] - 6
    for k, x in enumerate(places):
        ring = data["rings"][k]
        points, arrows = circle(ring["radius"], lambda phi: ring["size"] * np.exp(1j * ring["turns"] * phi))
        move = np.array([x, 0.0, 0.0])
        parts += band_parts(f"Ring {k}", {0: (points + move, arrows)})
        states = {}
        for f in [0, *every(start, end, 3), last]:
            w = -np.pi / 2 + 2 * np.pi * ease(f, start, end)
            out, psi = np.array([math.cos(w), math.sin(w), 0.0]), ring["size"] * np.exp(1j * ring["turns"] * w)
            states[f] = move + ring["radius"] * out, BAND * (-psi.real * out + psi.imag * UP), np.array([-out[1], out[0], 0.0])
        parts += marker(f"White {k}", states)
    look = fitted(parts, last, lambda f: ((0.35, 0, 0), -5 + 10 * f / last, 42))
    shown = lambda f: {"counts": [ease(f, t[name] - 4, t[name] + 8) for name in ("none", "one", "two")]}          # noqa: E731
    return dict(parts=parts, look=look, shown=shown, extra={"centres": [np.array([x, 0.0, 0.0]) for x in places]})


def knotted(data: dict, t: dict, last: int) -> dict:
    """5. A trefoil turns in the dark. Three outlines show it growing, shrinking and touching itself, and each fades."""
    import geometry
    knot = np.asarray(next(one for one in data["knots"] if one["name"] == "trefoil")["points"], dtype=float)
    knot, thick = knot - (knot.max(0) + knot.min(0)) / 2, 0.075
    _, across, _ = geometry.transport_frames(knot)
    n, main, wide = len(knot), tube(knot, across, thick), 1.06 * thick        # an outline begins just outside the knot, never in its surface
    cover = tube(knot, across, wide)

    def least(flat: float) -> float:
        """The least distance between strands of the knot pressed flat by a factor, leaving out near neighbours along it."""
        x = knot * [1, flat, 1]
        gap = np.linalg.norm(x[:, None] - x[None], axis=2)
        near = np.abs((np.arange(n)[:, None] - np.arange(n)[None] + n // 2) % n - n // 2) < n // 10
        return float(gap[~near].min())
    low, high = 0.0, 1.0                                                     # pressed until two strands just touch
    if not least(low) < 2 * wide < least(high):
        raise FilmError("the knot cannot be pressed until it touches itself")
    while high - low > 1e-4:
        low, high = ((low + high) / 2, high) if least((low + high) / 2) < 2 * wide else (low, (low + high) / 2)
    begins = [t["grows"], t["grows"] + 54, t["grows"] + 104]
    ways = [lambda x: cover * (1 + 0.62 * x), lambda x: cover * (1 - 0.72 * x),
            lambda x: tube(knot * [1, 1 + (high - 1) * x, 1], across, wide)]
    parts = [Part("Knot", tube_faces(n), BLUE, {0: main})]
    for name, begin, way in zip(("growing", "shrinking"), begins, ways):
        end = begin + 58                                                     # it is seen only once it has left the knot's own surface
        parts.append(Part(f"Outline {name}", tube_faces(n), GHOST, {f: way(ease(f, begin, end - 14)) for f in every(begin, end)},
                          alpha=pulse((begin - 1, 0), (begin + 16, 0), (begin + 28, 0.42), (end - 16, 0.42), (end, 0))))
    begin = begins[2]                                                        # the last takes the knot's place, is pressed, and is let go
    press = lambda f: ease(f, begin + 12, begin + 42) * (1 - ease(f, begin + 56, begin + 82))             # noqa: E731
    parts.append(Part("Outline touching", tube_faces(n), GHOST, {f: ways[2](press(f)) for f in every(begin, begin + 98)},
                      alpha=pulse((begin - 1, 0), (begin + 12, 0.9), (begin + 82, 0.9), (begin + 98, 0))))
    solid = pulse((0, 1), (begins[1] - 6, 1), (begins[1] + 8, 0.3), (begin, 0.3), (begin + 12, 0), (begin + 82, 0), (begin + 98, 1), (last, 1))
    parts[0].alpha = solid                                                   # the knot steps back while an outline is inside it, and is away while one is pressed

    def aim(f: float) -> tuple:
        """The camera steps back while the outline that grows is there, and comes near again."""
        far = ease(f, begins[0] - 40, begins[0] + 24) * (1 - ease(f, begins[1] + 4, begins[1] + 74))
        return (0, 0, 0), -34 + 74 * f / last, 12, 0.66 + 0.34 * far
    return dict(parts=parts, look=fitted(parts, last, aim), extra={"touch": least(high)})


def nudged(data: dict, k: int) -> tuple[Callable, Callable, list[tuple[float, float]]]:
    """A ring's bent shapes: the shape at an amount, the change of energy there, and the curve of the change."""
    states = data["nudges"][k]["states"]
    most = states[-1]["amount"]
    place = lambda amount: (amount + most) / (2 * most)                       # noqa: E731

    def shape(amount: float) -> tuple[np.ndarray, np.ndarray]:
        """Points and arrows at an amount."""
        points, field = mix(states, place(amount), "points", "field")
        return finer(points), BAND * finer(field)
    return shape, lambda a: float(mix(states, place(a), "change")[0]), [(one["amount"], one["change"]) for one in states]


def stable(data: dict, t: dict, last: int) -> dict:
    """6. The ring with one turn slides and tilts, and its arrows turn together, with its score unchanged. Then it is bent, and the score goes up."""
    shape, change, curve = nudged(data, 0)
    points, arrows = shape(0.0)
    out = points / np.linalg.norm(points, axis=1)[:, None]
    inner, high = -(arrows * out).sum(1), arrows[:, 2]
    begin, turn, stop, most = 30, t["bent"] - 78, t["bent"] - 8, curve[-1][0]
    period = (last - 20 - t["bent"]) / 2
    amount = lambda f: most * math.sin(2 * np.pi * (f - t["bent"]) / period) if t["bent"] < f < last - 20 else 0.0        # noqa: E731

    def state(f: float) -> tuple[np.ndarray, np.ndarray]:
        """The ring at a frame."""
        if f >= t["bent"]:
            return shape(amount(f))
        x = ease(f, begin, turn - 4)
        slide, tilt = 0.62 * math.sin(2 * np.pi * x), 0.42 * math.sin(2 * np.pi * x)
        w = 2 * np.pi * ease(f, turn, stop)                                   # all the arrows turned by one angle, once round
        a, b = inner * math.cos(w) - high * math.sin(w), inner * math.sin(w) + high * math.cos(w)
        v = -a[:, None] * out + b[:, None] * UP
        r = np.array([[math.cos(tilt), 0, math.sin(tilt)], [0, 1, 0], [-math.sin(tilt), 0, math.cos(tilt)]])
        return points @ r.T + [slide, 0, 0.12 * abs(math.sin(2 * np.pi * x))], v @ r.T
    frames = sorted({0, *every(begin, turn - 4), *every(turn, stop, 5), *every(t["bent"], last - 20, 8), last})
    parts = band_parts("Ring", {f: state(f) for f in frames})
    shown = lambda f: {"at": amount(f), "change": change(amount(f)), "curve": curve}                             # noqa: E731
    return dict(parts=parts, shown=shown, look=fitted(parts, last, lambda f: ((0, 0, 0), 10 + 28 * f / last, 36)))


def failing(data: dict, t: dict, last: int) -> dict:
    """7. The same bend lowers the score of the ring with two turns. Then the computed shapes of the search, from ring to figure of eight."""
    shape, change, curve = nudged(data, 1)
    begin, away, back = 30, t["asked"] - 4, t["asked"] + 30                   # the bent ring goes; the search's ring comes
    amount = lambda f: curve[-1][0] * math.sin(2 * np.pi * (f - begin) / (away - 20 - begin)) if begin < f < away - 20 else 0.0      # noqa: E731
    first = band_parts("Ring", {f: shape(amount(f)) for f in sorted({0, *every(begin, away - 20, 8), away + 24})})
    for part in first:
        part.alpha = pulse((0, 1), (away, 1), (away + 24, 0), (last, 0))
    start, end = t["search"] - 6, t["calculation"] + 6
    place = lambda f: ease(f, start, end)                                     # noqa: E731

    def fall(f: float) -> tuple[np.ndarray, np.ndarray]:
        """The search's shape at a frame."""
        points, field = mix(data["descent"], place(f), "points", "field")
        return finer(points), BAND * finer(field)
    then = band_parts("Search", {f: fall(f) for f in [back, *every(start, end, 5), last]})
    for part in then:
        part.alpha = pulse((0, 0), (back, 0), (back + 24, 1), (last, 1))
    parts, steps = first + then, [one["energy"] for one in data["descent"]]

    def aim(f: float) -> tuple:
        """The two halves have their own sides to be seen from; the camera changes between them in the dark."""
        if f < back - 2:
            return (0, 0, 0), 12 + 16 * f / back, 38
        return (0, 0, 0), 205 - 14 * (f - back) / (last - back), 36 + 24 * ease(f, start, end)

    def shown(f: float) -> dict:
        """What the strip shows: the change of energy while the ring is bent, then the energy of the search."""
        if f < back - 2:
            return {"at": amount(f), "change": change(amount(f)), "curve": curve}
        energy, writhe = mix(data["descent"], place(f), "energy", "Wr")
        return {"energy": float(energy), "writhe": float(writhe), "twist": 2 - float(writhe), "steps": steps, "place": place(f)}
    return dict(parts=parts, look=fitted(parts, last, aim, cut=back - 2), shown=shown, extra={"cut": back - 2})


def losing(data: dict, t: dict, last: int) -> dict:
    """8. One arrow shortens and the band narrows there, the score passes its top, the band closes to a point, and the turn is gone."""
    path, vanish = data["route"], data["vanish"]
    top, closed = t["top"] + 30, t["gone"] + 42                               # in the middle of the words that say so
    pace = PchipInterpolator([0, t["route"] - 30, top, closed, t["price"] + 40, last], [path[0]["s"], path[0]["s"], 0.0, vanish, path[-1]["s"], path[-1]["s"]])
    s = np.array([one["s"] for one in path])

    def state(f: float) -> dict:
        """The computed state at a frame, between two recorded ones by a straight line."""
        here = vanish if f == closed else float(pace(f))
        k = int(np.clip(np.searchsorted(s, here), 1, len(s) - 1))
        x = (here - s[k - 1]) / (s[k] - s[k - 1])
        both = lambda name: (1 - x) * np.asarray(path[k - 1][name]) + x * np.asarray(path[k][name])        # noqa: E731
        return {"psi": finer(both("re")) + 1j * finer(both("im")), "radius": float(both("radius")), "energy": float(both("excess")),
                "least": abs(float(both("least"))), "turns": None if f == closed else 1 if here < vanish else 0}
    moving = sorted({0, closed, *every(t["route"] - 30, t["price"] + 40, 5), last})
    held = {f: state(f) for f in moving}
    rings = {f: circle(one["radius"], lambda phi, one=one: one["psi"]) for f, one in held.items()}
    if np.linalg.norm(rings[closed][1][0]) > 1e-9:
        raise FilmError("the arrow is not zero at the frame where the band closes")
    parts = band_parts("Band", rings, across=lambda p, v: np.broadcast_to(UP, p.shape))
    parts += marker("White", {f: (p[0], v[0], np.array([0.0, 1.0, 0.0])) for f, (p, v) in rings.items()})
    radius = lambda f: float(np.interp(f, moving, [held[g]["radius"] for g in moving]))                   # noqa: E731
    near = PchipInterpolator([0, t["route"], top, closed - 10, closed + 30, t["price"], last], [0, 0.1, 0.8, 1, 1, 0.2, 0])
    turn = PchipInterpolator([0, last], [66, 104])
    parts_look = lambda f: ((0.15 * radius(f), 0, 0), float(turn(f)), 42.0, 1.16 - 0.16 * float(near(f)))   # noqa: E731
    line = [(f, state(f)["energy"]) for f in range(0, last + 1, 6)]
    shown = lambda f: {k: v for k, v in state(f).items() if k in ("energy", "least", "turns")} | {"line": line, "bounds": ease(f, t["price"] - 6, t["price"] + 14)}      # noqa: E731
    return dict(parts=parts, look=fitted(parts, last, parts_look), shown=shown, extra={"closed": closed, "top": top})


def limits(data: dict, t: dict, last: int) -> dict:
    """9. Bundles of two, three and four strands, each twisted by one step. Then the band without its turn, at rest."""
    colours, parts = (BLUE, ORANGE, PALE, GOLD), []
    gone, comes = t["law"] + 10, t["law"] + 34
    fade = pulse((0, 1), (gone, 1), (gone + 24, 0), (last, 0))
    begin, end = 24, t["strands"] + 100
    for cage in data["cages"]:
        lines = [np.asarray(line, dtype=float) for line in cage["lines"]]
        axis = np.append(np.mean([line[:, :2] for line in lines], axis=(0, 1)), 0.0)
        for j, line in enumerate(lines):
            x = np.stack([np.interp(np.linspace(0, 1, 81), np.linspace(0, 1, len(line)), line[:, i]) for i in range(3)], axis=1) - axis
            angle = np.unwrap(np.arctan2(x[:, 1], x[:, 0]))
            size = np.hypot(x[:, 0], x[:, 1]).max()
            keys = {}
            for f in [0, *every(begin, end)]:
                w = angle[0] + ease(f, begin, end) * (angle - angle[0])
                out = np.stack([np.cos(w), np.sin(w), 0 * w], axis=1)
                keys[f] = tube(axis + size * out + x[:, 2:] * UP, out, 0.055, closed=False)
            parts.append(Part(f"Strand {j} of {cage['strands']}", tube_faces(81, closed=False), colours[j], keys, alpha=fade))
        w = 2 * np.pi * np.arange(96) / 96
        out = np.stack([np.cos(w), np.sin(w), 0 * w], axis=1)
        for z in (-0.75, 0.75):
            parts.append(Part(f"Rim {'top' if z > 0 else 'foot'} of {cage['strands']}", tube_faces(96), COOL,
                              {0: tube(axis + size * out + z * UP, out, 0.03)}, alpha=fade))
    ring = data["rings"][0]
    rest = band_parts("Ring", {0: circle(ring["radius"], lambda phi: -ring["size"] * np.ones_like(phi, dtype=complex))})
    for part in rest:
        part.alpha = pulse((0, 0), (comes, 0), (comes + 30, 1), (last, 1))
    parts += rest

    def aim(f: float) -> tuple:
        """The bundles from the front, then the ring from above; the camera changes between them in the dark.

        It looks down at 50 to 54 degrees: lower than 44 the flat band mirrors the light behind it, and higher than 56 the one above."""
        return ((0, 0, 0), -12 + 24 * f / comes, 16) if f < comes - 1 else ((0, 0, 0), 18 + 10 * (f - comes) / (last - comes), 50 + 4 * (f - comes) / (last - comes))
    return dict(parts=parts, look=fitted(parts, last, aim, cut=comes - 1), extra={"cut": comes - 1})


def close(data: dict, t: dict, last: int) -> dict:
    """10. The band with its turn once more, drawing away into the dark. The title of the paper, its author and its address."""
    ring = data["rings"][1]
    parts = band_parts("Ring", {0: circle(ring["radius"], lambda phi: ring["size"] * np.exp(1j * phi))})
    away = lambda f: ease(f, 10, t["price"] + 10)                              # noqa: E731

    def aim(f: float) -> tuple:
        """The ring goes to the left as it draws away, and leaves room for the words."""
        az = 24 + 34 * f / last
        right = np.array([math.cos(math.radians(az)), math.sin(math.radians(az)), 0.0])
        return 3.0 * away(f) * right, az, 32, 1 + 1.25 * away(f)
    cited = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    found = [re.search(p, cited, re.M) for p in (r'^title: "?(.+?)"?$', r'family-names: "?(.+?)"?$', r'given-names: "?(.+?)"?$', r'^doi: "?(.+?)"?$')]
    if not all(found):
        raise FilmError("CITATION.cff does not give the title, the author and the DOI")
    title, family, given, doi = (one[1] for one in found)
    words = {"title": title, "author": f"{given} {family}", "address": f"doi.org/{doi}"}
    look = fitted(parts, last, aim)
    shown = lambda f: {"words": ease(f, t["price"], t["price"] + 40)}            # noqa: E731
    clear_of_words(parts, look, shown, last)
    return dict(parts=parts, look=look, shown=shown, extra=words)


def clear_of_words(parts: list[Part], look: Callable[[float], Look], shown: Callable[[float], dict], last: int) -> None:
    """Stop if the picture reaches the words laid beside it at any frame that shows them."""
    for f in range(last + 1):
        if shown(f)["words"] > 0 and max(look(f).seen(corners(p, f))[:, 0].max() for p in parts) > WORDS - CLEAR:
            raise FilmError(f"the picture runs under the words at frame {f}")


SHOTS = [question, thing, score, counting, knotted, stable, failing, losing, limits, close]


def require_good(one: Shot) -> Shot:
    """Stop unless every mesh is finite and keeps its points, every key is inside the shot and the camera holds what it must."""
    for part in one.parts:
        sizes = {v.shape for v in part.keys.values()}
        if len(sizes) != 1 or not all(np.isfinite(v).all() for v in part.keys.values()):
            raise FilmError(f"the part {part.name!r} of shot {one.number} is not one finite mesh")
        for frame in [*part.keys, *(part.alpha or {}), *(part.lit or {})]:
            if not 0 <= frame <= one.frames:
                raise FilmError(f"the part {part.name!r} of shot {one.number} has a key at frame {frame}, outside the shot")
    for frame in range(0, one.frames + 1, 4):
        for part in one.parts:
            if part.framed and opacity(part, frame) > 0.01 and not inside(one.look(frame), corners(part, frame)[::3]):
                raise FilmError(f"the part {part.name!r} leaves the picture at frame {frame} of shot {one.number}")
    return one


@functools.cache
def _data() -> dict:
    """The site's shapes, computed once."""
    return website.shapes()


@functools.cache
def shot(number: int) -> Shot:
    """One shot by its number, from 1, with its guards passed."""
    row = narration.timeline()[number - 1]
    events = {name: int(round(second * RATE)) for name, second in row["events"].items()}
    return require_good(Shot(number=number, title=row["title"], frames=row["frames"], events=events,
                             **SHOTS[number - 1](_data(), events, row["frames"])))


if __name__ == "__main__":
    for k in range(1, len(SHOTS) + 1):
        one = shot(k)
        size = sum(v.nbytes / 2 for p in one.parts for v in p.keys.values()) / 1e6
        print(f"{k:2d} {one.title}: {one.frames} frames, {len(one.parts)} parts, {size:.0f} MB of shapes, camera at {one.look(0).distance:.1f}", flush=True)
