"""Figure 21: the hypotheses of the CHSH bound, as a bench with a source and two stations (Section 6.2, Remark 6.1).

What it is for: a rendered model of the hypotheses of Remark 6.1, the bound of Clauser, Horne, Shimony and Holt on
the combination S of equation (35) for a local classical completion of the model. A plain bench, a long low block,
carries three instruments. In the middle stands a source box, which stands for the space Lambda of states lambda and
the probability measure rho on it, which does not depend on the settings. Thin steel rods join it to two measuring
stations, one at each end of the bench; no rod joins the two stations to each other. Each station is a box with a
lever on its top, for its setting (x in {a, a'} on the left, y in {b, b'} on the right): the lever stands in a steel
gate whose slot has two ends, the lever is drawn at the end taken, and the same lever in frosted grey, for reference,
marks the other end. On its front each station has a round dial for its outcome A(x, lambda) or B(y, lambda), a
number in [-1, 1]: a half-round scale of nine ticks, lettered under its two ends with the values of its end ticks, -1
at the left and +1 at the right, and a dark needle. The two needles show different readings. On the front edge of
the bench a steel gauge bar, held on two posts, shows the two values of S to scale: it runs from 0 to 2 sqrt 2, the
value of the quantum target, which Section 6.2 quotes as the standard one and does not derive, and a yellow stop
collar stands at 2, the bound |S| <= 2 of Remark 6.1. Thin lines carry the bar's start, its stop and its end down to
their lettering, as in a technical drawing.

Everything but the gauge is chosen for illustration: the bench, the boxes, the rods, the levers and the dials are a
picture of the hypotheses of Remark 6.1, not of an apparatus, and the readings of the needles (``READINGS``) are two
numbers chosen in [-1, 1], not outcomes of any model. No part of the filament model is drawn, and the picture does
not say that the model has been, or could be, put on such a bench: F_C supplies no settings, no outcomes and no
probabilities (Section 6.2). The gauge is to scale: its length is ``UNIT`` times 2 sqrt 2 and its stop is ``UNIT``
times 2 from its start, where 2 is computed here as the greatest modulus of the integrand of S over the sixteen
extreme assignments of the outcomes and 2 sqrt 2 from its formula; the camera looks square on to the bar, so that the
picture keeps the ratio of the two lengths, and a guard checks it there too. The words at the stop say what Remark
6.1 proves, for every model that meets its hypotheses; those at the end say that 2 sqrt 2 is quoted and not derived.

Source: Remark 6.1 and equation (35) of the paper, and the combination S of Clauser, Horne, Shimony and Holt
(doi:10.1103/PhysRevLett.23.880), the entry Clauser1969 of the paper. The value 2 sqrt 2 of the quantum target is
quoted by Section 6.2 as the standard one; it is not derived in the paper or here.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig20_chsh_bench.jpg``, ``.blend`` and ``.json``; the record holds the integrand of S at
each of the sixteen extreme assignments and its greatest modulus, the gauge's unit, length and stop with the ratio
of stop to length in the model and in the picture, the values of S at the bar's start, stop and end as built (the
start is lettered with its value), the values lettered under the ends of each dial's scale, and the readings of the
two needles, as chosen and as the needles drawn show them.

Guards (each stops the script with a ``FigureError`` before the figure is written): those of ``figures/studio.py``,
and these five, which run before the scene is rendered:

* ``require_bound``: at each of the sixteen assignments (A(a), A(a'), B(b), B(b')) in {-1, +1}^4 the factored
  integrand A(a)(B(b) + B(b')) + A(a')(B(b) - B(b')) of Remark 6.1 equals the four products of equation (35), and
  the greatest of their moduli is exactly 2, in integer arithmetic; outcomes in [-1, 1] then obey the same bound,
  because the integrand is affine in each outcome, as the inequality of Remark 6.1 shows;
* ``require_gauge``: on the bar as built, the middle of the stop collar lies on the bar's axis between its start and
  its end, at 2 / (2 sqrt 2) of the bar's length from its start, to 1e-12, and the bar's length is ``UNIT`` times
  2 sqrt 2;
* ``require_collar_clear``: the stop collar, the widest part of the gauge, stays above the bench's top;
* ``require_reading``: each needle's reading lies in [-1, 1], and the needle as drawn lies in its dial's plane and
  points at that reading of the half-round scale, to 1e-12, without reaching past the scale;
* ``require_gauge_in_picture``: in the picture the bar's start, stop and end lie on one level, and the stop is at
  2 / (2 sqrt 2) of the bar's drawn length, to 1e-6 (the camera's projection is computed in single precision).

How it is run: ``python figures/fig20_chsh_bench.py`` from the repository's root; with ``FILAMENT_RENDER=draft`` it
writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import itertools
import math

import numpy as np

import common
import geometry
import studio

BENCH = (5.40, 1.55, 0.24)        # the bench: its length along x, its depth along y and its height; a long low block
BACK = 0.24                       # how far behind the bench's middle line the instruments stand, to free its front edge
STATION = (1.06, 0.80, 0.80)      # a station's case: its width, depth and height
STATION_X = 2.02                  # the distance of each station's middle from the middle of the bench
SOURCE = (0.84, 0.68, 0.58)       # the source box: its width, depth and height
ROD, ROD_HEIGHT = 0.026, 0.36     # the radius of the rods from the source to the stations, and their height
FLANGE = 0.062                    # the radius of the round flange where a rod meets a case
DIAL, DIAL_HEIGHT = 0.31, 0.37    # the radius of a dial's face, and the height of its middle above the bench
SCALE = (0.74, 0.86, 0.66)        # the short ticks run between the first two fractions of the dial's radius and the
                                  # long ticks from the third to the second, at which the scale's arc lies
TICKS = 9                         # the ticks of the half-round scale, from -1 to +1 at equal steps; three of them long
NEEDLE = 0.83                     # the needle's length, as a fraction of the dial's radius
LEVER, TILT = 0.36, 25.0          # the length of a lever, and its tilt from the vertical in either position, in degrees
SHAFT, KNOB = 0.024, 0.068        # the radius of a lever's shaft and of its knob
GATE, SLOT = (0.06, 0.045, 0.42), 0.054   # the lever's gate: its height, the width of a rail and its length; the slot
READINGS = (0.62, -0.38)          # the readings of the left and the right needle: chosen for illustration, in [-1, 1]
TAKEN = (-1, 1)                   # the position each lever takes: -1 leaning to the left, +1 to the right
BOUND = 2                         # the bound |S| <= 2 of Remark 6.1, which require_bound checks
TARGET = 2 * math.sqrt(2)         # the quantum target 2 sqrt 2, quoted by Section 6.2 as the standard one, not derived
UNIT = 1.80                       # the length on the gauge bar of one unit of S
BAR, LIFT = 0.052, 0.150          # the radius of the gauge bar, and the height of its axis above the bench's top
GAUGE_Y = -0.60                   # where the bar lies, near the bench's front edge
COLLAR = (0.118, 0.085)           # the stop collar's radius and its thickness along the bar
POSTS = (0.12, 0.88)              # where the bar's two posts stand, as fractions of its length
CHAMFER = 0.006                   # the chamfer of the bar's ends and of the collar's edges
CASE, FACE, PLASTER = "#454b52", "#f5f2ea", "#d9d6d0"   # graphite satin cases, cream dial faces, the plaster bench
GAUGE_STEEL = "#8d939b"           # a darker steel for the gauge bar, so that it stands out on the plaster
TOP_ROW = 0.905                   # the height of the lettering above the stations, as a fraction of the picture
SOURCE_ROW = 0.795                # the height of the lettering above the source, as a fraction of the picture
SIDE = 0.105                      # how far in from the picture's edges the outcomes are lettered, as a fraction of it
ROWS = (0.135, 0.058)             # the heights of the two rows of the gauge's lettering, as fractions of the picture
HOOK, GAP = 0.010, 0.004          # the hook at the foot of a gauge line and the gap before its words, as fractions
TOLERANCE, PICTURE = 1e-12, 1e-6  # the tolerances of the guards in the model and in the picture
EXTENT = 2.9                      # the radius of the whole model, by which the studio sizes its backdrop and lights
LENS, ELEVATION = 100.0, 26.0     # the camera's lens, in millimetres, and its elevation, in degrees; it looks square on


def integrand(a: int, a2: int, b: int, b2: int) -> int:
    """The integrand of S in the factored form of Remark 6.1: A(a)(B(b) + B(b')) + A(a')(B(b) - B(b'))."""
    return a * (b + b2) + a2 * (b - b2)


def require_bound() -> tuple[int, dict[str, int]]:
    """Stop unless the integrand of S has greatest modulus exactly 2 over the sixteen extreme assignments.

    Each assignment (A(a), A(a'), B(b), B(b')) is in {-1, +1}^4. At each of them the factored integrand must equal the
    four products of equation (35), A(a)B(b) + A(a)B(b') + A(a')B(b) - A(a')B(b'). Returns the greatest modulus and the
    value at each assignment, all in integer arithmetic.
    """
    values: dict[str, int] = {}
    for a, a2, b, b2 in itertools.product((-1, 1), repeat=4):
        value = integrand(a, a2, b, b2)
        if value != a * b + a * b2 + a2 * b - a2 * b2:
            raise common.FigureError(f"the factored integrand of S differs from equation (35) at {(a, a2, b, b2)}")
        values[f"A(a)={a:+d} A(a')={a2:+d} B(b)={b:+d} B(b')={b2:+d}"] = value
    greatest = max(abs(v) for v in values.values())
    if len(values) != 16 or greatest != BOUND:
        raise common.FigureError(f"over the {len(values)} extreme assignments the integrand of S reaches {greatest}, "
                                 f"and Remark 6.1 says {BOUND}")
    return greatest, values


def gauge(bound: int) -> dict[str, np.ndarray]:
    """The gauge bar's start at S = 0, its stop at S = bound and its end at S = 2 sqrt 2, on one scale along x."""
    length = UNIT * TARGET
    start = np.array([-0.5 * length, GAUGE_Y, BENCH[2] + LIFT])
    along = np.array([1.0, 0.0, 0.0])
    return {"start": start, "stop": start + UNIT * bound * along, "end": start + length * along}


def require_gauge(marks: dict[str, np.ndarray]) -> float:
    """Stop unless the stop lies on the bar between its ends at 2 / (2 sqrt 2) of its length; returns that fraction."""
    start, stop, end = marks["start"], marks["stop"], marks["end"]
    length = float(np.linalg.norm(end - start))
    if abs(length - UNIT * 2 * math.sqrt(2)) > TOLERANCE:
        raise common.FigureError(f"the gauge bar is {length} long, not {UNIT} times 2 sqrt 2")
    axis = (end - start) / length
    away = stop - start - ((stop - start) @ axis) * axis
    fraction = float((stop - start) @ axis) / length
    if float(np.linalg.norm(away)) > TOLERANCE or not 0.0 < fraction < 1.0:
        raise common.FigureError("the gauge's stop does not lie on the bar between its start and its end")
    if abs(fraction - 2 / (2 * math.sqrt(2))) > TOLERANCE:
        raise common.FigureError(f"the gauge's stop is at {fraction:.15f} of the bar, not at 2 / (2 sqrt 2)")
    return fraction


def require_collar_clear(built: dict[str, np.ndarray]) -> float:
    """Stop unless the stop collar, the widest part of the gauge, stays above the bench's top; returns the clearance."""
    clearance = float(built["collar_low"][2]) - BENCH[2]
    if clearance <= 0.0:
        raise common.FigureError(f"the stop collar sinks {-clearance:.3f} into the bench")
    return clearance


def needle_direction(reading: float) -> np.ndarray:
    """The unit vector in the dial's plane along which the needle points for a reading: -1 left, 0 up, +1 right."""
    angle = (1.0 - reading) * math.pi / 2
    return np.array([math.cos(angle), 0.0, math.sin(angle)])


def require_reading(reading: float, needle: np.ndarray) -> float:
    """Stop unless the reading is in [-1, 1] and the needle as drawn points at it on the scale; returns the reading."""
    if not -1.0 <= reading <= 1.0:
        raise common.FigureError(f"a needle reads {reading}, which is not in [-1, 1]")
    if abs(float(needle[1])) > TOLERANCE * float(np.linalg.norm(needle)):
        raise common.FigureError("a needle does not lie in the plane of its dial")
    angle = math.atan2(float(needle[2]), float(needle[0]))
    shown = 1.0 - 2.0 * angle / math.pi
    if abs(shown - reading) > TOLERANCE:
        raise common.FigureError(f"a needle drawn to read {reading} points at {shown} of the scale")
    if float(np.linalg.norm(needle)) >= SCALE[1] * DIAL:
        raise common.FigureError("a needle reaches past the arc of its scale")
    return shown


def require_gauge_in_picture(stage: studio.Stage, marks: dict[str, np.ndarray]) -> float:
    """Stop unless the picture keeps the gauge to scale: its marks level, the stop at 2 / (2 sqrt 2) of the bar."""
    start, stop, end = (stage.project(marks[k]) for k in ("start", "stop", "end"))
    if max(abs(stop[1] - start[1]), abs(end[1] - start[1])) > PICTURE:
        raise common.FigureError("the camera does not see the gauge bar level")
    fraction = (stop[0] - start[0]) / (end[0] - start[0])
    if abs(fraction - 2 / (2 * math.sqrt(2))) > PICTURE:
        raise common.FigureError(f"in the picture the gauge's stop is at {fraction:.6f} of the bar, not 2 / (2 sqrt 2)")
    return fraction


def bench(stage: studio.Stage) -> list[np.ndarray]:
    """The bench, a long low plaster block standing on the floor; returns its corners."""
    stage.box((0.0, 0.0, 0.5 * BENCH[2]), BENCH, stage.material("matte", PLASTER), name="Bench", bevel=0.02)
    half = 0.5 * np.array(BENCH[:2])
    return [np.array([sx * half[0], sy * half[1], z]) for sx in (-1, 1) for sy in (-1, 1) for z in (0.0, BENCH[2])]


def source(stage: studio.Stage, case) -> np.ndarray:
    """The source box in the middle of the bench; returns the middle of its top."""
    stage.box((0.0, BACK, BENCH[2] + 0.5 * SOURCE[2]), SOURCE, case, name="Source of the state lambda", bevel=0.03)
    return np.array([0.0, BACK, BENCH[2] + SOURCE[2]])


def rods(stage: studio.Stage, steel) -> None:
    """The two thin rods that join the source to the stations, with a flange where each meets a case."""
    z = BENCH[2] + ROD_HEIGHT
    for side in (-1, 1):
        inner = np.array([side * 0.5 * SOURCE[0], BACK, z])
        outer = np.array([side * (STATION_X - 0.5 * STATION[0]), BACK, z])
        stage.cylinder(inner, outer, ROD, steel, name="Rod from the source to a station")
        step = np.array([side * 0.01, 0.0, 0.0])                 # half a flange's thickness, towards the station
        stage.disc(inner + step, (1.0, 0.0, 0.0), FLANGE, steel, thickness=0.02, name="Flange on the source")
        stage.disc(outer - step, (1.0, 0.0, 0.0), FLANGE, steel, thickness=0.02, name="Flange on a station")


def lever(stage: studio.Stage, centre_x: float, taken: int, steel, knob, ghost) -> dict[str, np.ndarray]:
    """A two-position lever on a station's top, in a steel gate: the lever at one end of the gate's slot, the other end
    shown by the same lever in frosted grey.

    The gate is two rails along the bench with a slot between them, closed by a block at each end; the lever turns
    about a pivot in the slot. Returns the middle of the gate's top and the knobs of both positions.
    """
    top = BENCH[2] + STATION[2]
    height, rail, span = GATE
    for side in (-1, 1):
        stage.box((centre_x, BACK + side * 0.5 * (SLOT + rail), top + 0.5 * height), (span, rail, height), steel,
                  name="Lever gate: rail", bevel=0.006)
        stage.box((centre_x + side * 0.5 * (span - rail), BACK, top + 0.5 * height), (rail, SLOT, height), steel,
                  name="Lever gate: end", bevel=0.006)
    pivot = np.array([centre_x, BACK, top + 0.5 * height])
    knobs = {}
    for position in (-1, 1):
        tilt = math.radians(TILT)
        tip = pivot + LEVER * np.array([position * math.sin(tilt), 0.0, math.cos(tilt)])
        shaft, ball = (steel, knob) if position == taken else (ghost, ghost)
        made = "Lever" if position == taken else "Lever, the position not taken"
        stage.cylinder(pivot, tip, SHAFT, shaft, name=made)
        stage.sphere(tip, KNOB, ball, name=f"{made}: knob")
        knobs["taken" if position == taken else "other"] = tip
    return {"gate": np.array([centre_x, BACK, top + height]), **knobs}


def dial(stage: studio.Stage, centre_x: float, reading: float, steel, ink, face, needle_paint) -> dict:
    """A round dial on a station's front: a cream face in a steel bezel, a half-round scale from -1 to +1, and a needle.

    Returns the dial's centre, the middle of its needle and the needle as a vector, for the guard on its reading, the
    values of the scale's two end ticks, and the two points of the face, under those ends, at which they are lettered.
    """
    front = BACK - 0.5 * STATION[1]
    centre = np.array([centre_x, front, BENCH[2] + DIAL_HEIGHT])
    outward = np.array([0.0, -1.0, 0.0])
    stage.disc(centre + 0.012 * outward, outward, DIAL, face, thickness=0.024, name="Dial face")
    phi = geometry.angles(96)
    ring = centre + 0.020 * outward + (DIAL + 0.012) * np.stack([np.cos(phi), np.zeros_like(phi), np.sin(phi)], axis=1)
    stage.tube(ring, 0.020, steel, name="Dial bezel")
    paper = centre + (0.024 + 0.0055) * outward
    arc = np.linspace(0.0, math.pi, 64)
    stage.tube(paper + SCALE[1] * DIAL * np.stack([np.cos(arc), np.zeros_like(arc), np.sin(arc)], axis=1), 0.005, ink,
               closed=False, name="Scale arc")
    values = [-1.0 + 2.0 * k / (TICKS - 1) for k in range(TICKS)]
    for k, value in enumerate(values):
        inner = SCALE[2] if k in (0, (TICKS - 1) // 2, TICKS - 1) else SCALE[0]
        direction = needle_direction(value)
        stage.cylinder(paper + inner * DIAL * direction, paper + SCALE[1] * DIAL * direction, 0.0055, ink, name="Tick")
    needle = NEEDLE * DIAL * needle_direction(reading)
    hub = centre + 0.048 * outward                     # a short hub, so that its shadow does not read as a pointer
    stage.cone(hub, needle, 0.016, needle_paint, name="Needle")
    stage.cylinder(centre + 0.024 * outward, centre + 0.060 * outward, 0.030, steel, name="Needle hub")
    below = np.array([0.0, 0.0, -0.40])                      # how far under the ends of the scale they are lettered
    return {"centre": centre, "needle_middle": hub + 0.55 * needle, "needle": needle, "ends": (values[0], values[-1]),
            "end_points": [centre + 0.040 * outward + DIAL * (0.55 * needle_direction(end) + below)
                           for end in (values[0], values[-1])]}


def station(stage: studio.Stage, side: int, reading: float, taken: int, case, parts: dict) -> dict:
    """One measuring station at one end of the bench: its case, its lever and its dial; returns their points."""
    centre_x = side * STATION_X
    stage.box((centre_x, BACK, BENCH[2] + 0.5 * STATION[2]), STATION, case, name="Station", bevel=0.03)
    points = lever(stage, centre_x, taken, parts["steel"], parts["knob"], parts["ghost"])
    points.update(dial(stage, centre_x, reading, parts["steel"], parts["ink"], parts["face"], parts["needle"]))
    return points


def gauge_bar(stage: studio.Stage, marks: dict[str, np.ndarray], steel, stop_paint) -> dict[str, np.ndarray]:
    """The steel gauge bar from S = 0 to S = 2 sqrt 2 on two posts, with its yellow stop collar at S = 2.

    Returns the bar's two ends and the middle of the collar as they are built, with the collar's lowest point, for the
    guards on the gauge.
    """
    start, end = marks["start"], marks["end"]
    length = float(np.linalg.norm(end - start))
    axis = (end - start) / length
    c = CHAMFER
    stage.turned([(0.0, 0.0), (BAR - c, 0.0), (BAR, c), (BAR, length - c), (BAR - c, length), (0.0, length)],
                 start, axis, steel, name="Gauge bar", sharp=40.0)
    for share in POSTS:
        foot = start + share * length * axis
        stage.cylinder(np.array([foot[0], foot[1], BENCH[2]]), foot, 0.022, steel, name="Gauge post")
    width, thick = COLLAR
    base = marks["stop"] - 0.5 * thick * axis
    stage.turned([(0.0, 0.0), (width - c, 0.0), (width, c), (width, thick - c), (width - c, thick), (0.0, thick)],
                 base, axis, stop_paint, name="Stop collar at 2", sharp=40.0)
    return {"start": start, "end": start + length * axis, "stop": base + 0.5 * thick * axis,
            "collar_low": base + 0.5 * thick * axis - np.array([0.0, 0.0, width])}


def offset_to(stage: studio.Stage, point: np.ndarray, x: float | None = None, y: float | None = None):
    """The offset, in printer's points, that carries a point's place in the picture to the given fractions x and y."""
    seen_x, seen_y = stage.project(point)
    width = 72.0 * common.TEXT_WIDTH_IN
    height = width * stage.scene.render.resolution_y / stage.scene.render.resolution_x
    return (0.0 if x is None else (x - seen_x) * width, 0.0 if y is None else (y - seen_y) * height)


def gauge_lettering(stage: studio.Stage, marks: dict[str, np.ndarray], bound: int) -> dict[str, float]:
    """Letter the gauge: a thin line from each mark down to its row, a short hook, and the words to the left of it.

    The value of S at each mark is read off the bar as built, one ``UNIT`` of length for one unit of S; the start is
    lettered with its value and the stop with the computed bound. Returns the three values.
    """
    rows = {"start": ROWS[0], "stop": ROWS[0], "end": ROWS[1]}
    axis = (marks["end"] - marks["start"]) / float(np.linalg.norm(marks["end"] - marks["start"]))
    values = {key: float((marks[key] - marks["start"]) @ axis) / UNIT + 0.0 for key in rows}
    words = {"start": f"${values['start']:.0f}$", "stop": rf"$|S| \leq {bound}$ for every model of this kind",
             "end": r"$2\sqrt{2}$: the quantum target (quoted, not derived here)"}

    def draw(ax, project) -> None:
        """Draw the lines that carry the gauge's three marks down to their words."""
        for key, row in rows.items():
            x, y = project(marks[key])
            ax.plot([x, x, x - HOOK], [y, row, row], color=common.INK, lw=0.6, solid_joinstyle="miter", zorder=5)
            ax.plot([x], [y], marker="o", ms=2.2, color=common.INK, mec="white", mew=0.4, clip_on=False, zorder=6)

    stage.overlay(draw)
    for key, row in rows.items():
        stage.label(words[key], (stage.project(marks[key])[0] - HOOK - GAP, row), ha="right", va="center")
    return values


DIAL_PARTS = ("Dial", "Scale arc", "Tick", "Needle hub", "Station", "Bench")   # what the numbers of a dial stand on


def main() -> None:
    """Check the bound and the gauge, build the bench and its instruments, photograph them and letter them."""
    bound, values = require_bound()
    marks = gauge(bound)

    stage = studio.Stage(__file__, extent=EXTENT, aspect=2.4)
    steel, case = stage.metal(), stage.material("satin", CASE)
    parts = {"steel": steel, "knob": stage.enamel(common.INK), "ink": stage.material("matte", common.INK),
             "face": stage.material("matte", FACE), "needle": stage.enamel(common.INK),
             "ghost": stage.ghost(alpha=0.45, roughness=0.35, coat_weight=1.0, coat_roughness=0.08, shadow=0.7)}
    corners = bench(stage)
    top = source(stage, case)
    rods(stage, steel)
    left = station(stage, -1, READINGS[0], TAKEN[0], case, parts)
    right = station(stage, 1, READINGS[1], TAKEN[1], case, parts)
    readings = [require_reading(r, s["needle"]) for r, s in zip(READINGS, (left, right))]
    built = gauge_bar(stage, marks, stage.metal(GAUGE_STEEL), stage.enamel(studio.YELLOW))
    fraction = require_gauge(built)
    clearance = require_collar_clear(built)

    seen = corners + [top] + [s[k] + [0.0, 0.0, KNOB] for s in (left, right) for k in ("taken", "other")]
    stage.camera(azimuth=0, elevation=ELEVATION, fit=np.array(seen), lens=LENS, margin=1.02,
                 room=(0.13, 0.13, 0.20, 0.13))
    shown = require_gauge_in_picture(stage, built)

    stage.label(r"the state $\lambda$, drawn with probability $\rho$", top,
                offset=offset_to(stage, top, y=SOURCE_ROW), va="bottom", leader=True)
    for s, setting, outcome, x, ha in ((left, r"setting $x \in \{a, a'\}$", "outcome\n$A(x, \\lambda)$", SIDE, "right"),
                                       (right, r"setting $y \in \{b, b'\}$", "outcome\n$B(y, \\lambda)$", 1 - SIDE,
                                        "left")):
        stage.label(setting, s["gate"], offset=offset_to(stage, s["gate"], y=TOP_ROW), va="bottom", leader=True)
        stage.label(outcome, s["needle_middle"], offset=offset_to(stage, s["needle_middle"], x=x), ha=ha, leader=True)
        for end, point in zip(s["ends"], s["end_points"]):
            stage.label(f"${end:+.0f}$", point, size=common.SMALL_PT, over=DIAL_PARTS)
    on_gauge = gauge_lettering(stage, built, bound)

    stage.computed.update({
        "values_lettered_at_the_ends_of_each_dial": {"left": list(left["ends"]), "right": list(right["ends"])},
        "S_at_the_gauge_marks_as_built": on_gauge,
        "integrand_at_extreme_assignments": values, "greatest_modulus": bound,
        "gauge": {"unit": UNIT, "length": UNIT * TARGET, "stop_from_start": UNIT * bound,
                  "stop_fraction_in_model": fraction, "stop_fraction_in_picture": shown, "collar_clearance": clearance},
        "readings": {"A(x, lambda)": READINGS[0], "B(y, lambda)": READINGS[1]},
        "readings_shown_by_the_needles": {"A(x, lambda)": readings[0], "B(y, lambda)": readings[1]},
    })
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
