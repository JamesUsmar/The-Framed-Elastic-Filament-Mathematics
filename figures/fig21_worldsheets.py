"""Figure 21: a ring at rest and the same ring in motion, as worldsheets of an added relativistic action (Section 6.3).

What it is for: a rendered model of the second paragraph of Section 6.3, Emergent Lorentzian geometry. F_C is defined
on a static Euclidean arena and contains no time, no limiting speed and no metric degree of freedom. The section says
that a Poincare-invariant worldsheet action whose static configurations have action -int F_C dt (at alpha_ex = 0, so
with the Moebius term left out) can be written down, as an added structure and not a consequence of F_C; under it the
energy M of a smooth static critical point of F_C at alpha_ex = 0, such as a circle of Section 4, is the rest energy
of the boosted solution of energy E and momentum p, and E^2 = |p|^2 + M^2 in units in which the speed c of the action
is 1.

The model is a picture of the space and time of that added action. Two directions of space lie in the floor (x to the
right, y away from the camera) and time runs upwards, one unit of time drawn as one unit of length, so that the speed
c = 1 is a slope of 45 degrees. On the left a ring of radius R at rest sweeps out an upright tube, its worldsheet,
drawn as a thin frosted surface, and the ring itself, a blue tube, is drawn on three horizontal slices at three
equally spaced times. On the right the same ring moves along x at the constant speed beta = 3/5: its worldsheet is a
slanted frosted tube, and its slice at the time t is the ring shortened along the motion by the factor
sqrt(1 - beta^2) = 4/5, the ellipse ((x - beta t) / sqrt(1 - beta^2))^2 + y^2 = R^2, drawn at the same three times.
A thin steel arrow beside them points along time, and a grey dashed line rises at 45 degrees, the speed c of the
added action, from the right-hand point of the first slice of the moving ring: the slanted tube stays inside it. The
camera looks square on to the plane y = 0, which holds the axes of both tubes, from above the front, so that the two
slices drawn at one time are seen at one height in the photograph. The words over the two models name the energy M
of the ring at rest and the energy E and momentum p of the moving ring, and the words at the foot say that
E^2 = |p|^2 + M^2 holds under the added action and that F_C itself has no time.

What is to scale: for the speed drawn, the shape of each slice of the moving ring (its shortening by sqrt(1 - beta^2)
along the motion, and its centre at x = beta t), the slant of its worldsheet (the slope beta of its generators) and
the slope 1 of the line of c, in units in which c = 1; seen from above, the slant and the line look a little flatter
in the photograph than in the model. The radius R, the speed beta, the three times, the thickness of the tubes, the
places of the two models and the height at which they are held above the floor are chosen for illustration, and the
field v of the ring is not drawn. No number is read from a result and nothing is computed from F_C: M, E and p are
lettered as symbols, and the guard on the relation lettered takes M = 1 in arbitrary units. The figure shows the
shape of the boosted solution and nothing of its stability: the section says that the circles are linearly unstable
under the one such action it examines.

Sources: Section 6.3 cites no work for the added action or for the boost, and the figure draws on none.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig21_worldsheets.jpg``, ``.blend`` and ``.json``; the record holds the speed, the factor of
shortening, the three times, the largest errors of the slices and of the two frosted tubes from their equations, the
centres of the slices, E, |p| and E^2 - |p|^2 - M^2 for M = 1, the slopes of the generators of the two tubes and of
the line of c, that line's angle from the vertical in the scene, the least distance by which the slanted tube stays
inside it, the least clear gap between the two worldsheets, the least height of the model above the floor and the
largest difference between the heights at which the two slices of one time are seen in the photograph.

Guards (each stops the script with a ``FigureError`` before anything is rendered or written): those of
``figures/studio.py``, and

* ``require_slower_than_c``: 0 < beta < 1, the speed c of the added action being 1;
* ``require_boosted``: every point of each slice of the moving ring lies on the ellipse
  ((x - beta t) / sqrt(1 - beta^2))^2 + y^2 = R^2 to 1e-9, at the time of its slice, and the slice's centre is at
  x = beta t, y = 0, to 1e-9; every point of the slanted frosted tube lies on the same surface to 1e-9;
* ``require_at_rest``: every point of each slice of the ring at rest, at the time of its slice, and of its upright
  frosted tube lies on the circle x^2 + y^2 = R^2 about one vertical axis, to 1e-9;
* ``require_same_times``: both rings are drawn at the same three equally spaced times, and both frosted tubes run from
  before the first of them to after the last;
* ``require_relation``: with M = 1 in arbitrary units, E = M / sqrt(1 - beta^2) and |p| = E beta satisfy
  E^2 = |p|^2 + M^2 to 1e-12, so that the relation lettered holds for the speed drawn;
* ``require_line_of_c``: every point of the dashes of the grey line lies on the line through the right-hand point of
  the first slice of the moving ring with dx/dt = c = 1 and y = 0, to 1e-12; in the scene that line rises at 45
  degrees from the vertical, to 1e-9 degrees; and at every time after that slice the slanted tube lies wholly on the
  near side of the line;
* ``require_generators``: every generator of the slanted tube (a line of its grid along time) is straight, with
  dx/dt = beta and dy/dt = 0 to 1e-9, a slope less than that of the line of c as drawn; every generator of the
  upright tube has dx/dt = dy/dt = 0;
* ``require_apart``: the two worldsheets, with the blue tubes on them, do not meet at any time;
* ``require_above_floor``: nothing drawn reaches the floor;
* ``require_level``: once the camera is placed, the two slices drawn at each time are seen at one height in the
  photograph, to a millionth of its height.

How it is run: ``python figures/fig21_worldsheets.py`` from the repository's root; with ``FILAMENT_RENDER=draft`` it
writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import numpy as np

import common
import geometry
import studio

RADIUS = 1.0                 # the radius R of the ring at rest: the unit of length of the model
C = 1.0                      # the speed c of the added action: the model's units of length and time make it 1
BETA = 3 / 5                 # the speed of the moving ring along x, in those units
HEIGHT_PER_TIME = 1.0        # the height drawn for one unit of time, one of length, so that c is a slope of 45 degrees
TIMES = (0.0, 1.0, 2.0)      # the three equally spaced times at which both rings are drawn
BEFORE, AFTER = 0.30, 0.30   # how long the frosted tubes run before the first of those times and after the last
ROWS = 25                    # rows of each frosted tube's grid, along time
POINTS = 192                 # points round each slice and round each row of a frosted tube
REST_X = -2.15               # the x of the axis of the ring at rest
MOVING_X = 0.55              # the x of the centre of the moving ring at the time zero
FLOAT = 0.14                 # the height above the floor at which the frosted tubes begin
TUBE = 0.05                  # the radius of the blue tube of each slice
FROST = "#9099a4"            # the colour of the frosted tubes, a cool grey
FROSTED = dict(alpha=0.38, roughness=0.35, coat_weight=1.0, coat_roughness=0.08, shadow=0.7)   # the frosted tubes
ARROW_GAP = 0.60             # the distance in x from the ring at rest to the steel arrow of time
ARROW_PAST = 0.35            # how far the arrow of time rises above the tops of the frosted tubes
ARROW_SHAFT = 0.024          # the radius of that arrow's shaft
LINE = 0.014                 # the radius of the dashes of the line of c
LINE_LABEL = 0.40            # where along the line of c its label points, as a fraction of the line's length
HEADINGS = 0.935             # the height of the top of the words above each model, in heights of the picture
FOOT = 0.04                  # the height of the foot of the relation lettered under both, in heights of the picture
FOOTER = r"$E^2 = |p|^2 + M^2$ under the added action; $F_C$ itself has no time"   # the words at the foot
DASH, SPACE = 0.11, 0.07     # the length of a dash of that line and of the space after it, along the line
AZIMUTH, ELEVATION, LENS = 0.0, 20.0, 120.0    # the camera: square on to the plane y = 0, from above, a long lens
MARGIN = 1.04                # the camera's margin about the model
ROOM = (0.0, 0.02, 0.10, 0.13)                 # the parts of the picture kept free at its left, right, bottom and top
ON_SURFACE = 1e-9            # how nearly a point drawn must satisfy the equation of its slice or of its tube
RELATION = 1e-12             # how nearly E^2 = |p|^2 + M^2 must hold for the speed drawn
ON_LINE = 1e-12              # how nearly a point of the line of c must lie on it
ANGLE = 1e-9                 # how nearly, in degrees, the line of c must be drawn at 45 degrees from the vertical
LEVEL = 1e-6                 # how nearly, in heights of the picture, two slices at one time must be seen at one height


def factor(beta: float) -> float:
    """The factor sqrt(1 - beta^2) by which a ring moving at the speed beta is shortened along its motion."""
    return float(np.sqrt(1.0 - beta * beta))


def lift() -> float:
    """The height at which the time zero is drawn, so that the frosted tubes begin FLOAT above the floor."""
    return FLOAT + HEIGHT_PER_TIME * (BEFORE - TIMES[0])


def scene(points: np.ndarray, axis: float) -> np.ndarray:
    """Points of the scene from points (x, y, t) of the model's space and time, for a model whose axis is at x = axis.

    One unit of time is drawn HEIGHT_PER_TIME upwards, one unit of length, so that the speed c = 1 is a slope of 45
    degrees; ``require_line_of_c`` measures that slope in the scene.
    """
    points = np.asarray(points, dtype=float)
    return np.stack([points[..., 0] + axis, points[..., 1], lift() + HEIGHT_PER_TIME * points[..., 2]], axis=-1)


def spacetime(points: np.ndarray, axis: float) -> np.ndarray:
    """Points (x, y, t) of the model's space and time from points of the scene: the inverse of ``scene``."""
    points = np.asarray(points, dtype=float)
    return np.stack([points[..., 0] - axis, points[..., 1], (points[..., 2] - lift()) / HEIGHT_PER_TIME], axis=-1)


def slice_at(t: float, speed: float) -> np.ndarray:
    """The slice at the time t of the ring moving along x at the given speed (zero for the ring at rest), as (x, y, t).

    It is the ring of radius RADIUS shortened along x by sqrt(1 - speed^2) and centred at x = speed t, that is the
    ellipse ((x - speed t) / sqrt(1 - speed^2))^2 + y^2 = R^2, at POINTS equally spaced values of its angle.
    """
    phi = geometry.angles(POINTS)
    return np.stack([speed * t + RADIUS * factor(speed) * np.cos(phi), RADIUS * np.sin(phi), np.full(POINTS, t)],
                    axis=1)


def worldsheet(speed: float) -> np.ndarray:
    """The grid of points (x, y, t) of the worldsheet of that ring, of shape (ROWS, POINTS, 3), over the times drawn.

    Its rows are the slices at ROWS equally spaced times from BEFORE ahead of the first time to AFTER past the last,
    and its columns are the paths of single points of the ring, the generators of the tube.
    """
    times = np.linspace(TIMES[0] - BEFORE, TIMES[-1] + AFTER, ROWS)
    return np.stack([slice_at(t, speed) for t in times])


def residual(points: np.ndarray, beta: float) -> np.ndarray:
    """How far points (x, y, t) are from the boosted circle: ((x - beta t) / sqrt(1 - beta^2))^2 + y^2 - R^2."""
    x, y, t = points[..., 0], points[..., 1], points[..., 2]
    return ((x - beta * t) / factor(beta)) ** 2 + y ** 2 - RADIUS ** 2


def require_slower_than_c(beta: float) -> None:
    """Stop unless 0 < beta < c = 1: the ring moves, and more slowly than the speed c of the added action."""
    if not (C == 1.0 and 0.0 < beta < C):
        raise common.FigureError(f"the moving ring must be slower than the speed c = 1 of the added action, and its "
                                 f"speed is {beta} with c = {C}")


def require_boosted(slices: list[np.ndarray], sheet: np.ndarray, beta: float) -> dict:
    """Stop unless the moving ring's slices and its frosted tube, as drawn, lie on the boosted circle at their times.

    Each slice (points of the scene) must lie at one height, the time of its slice, every one of its points must
    satisfy ((x - beta t) / sqrt(1 - beta^2))^2 + y^2 = R^2 to ON_SURFACE, and its centre, the mean of its points
    taken at equally spaced angles, must be at x = beta t, y = 0, to ON_SURFACE. Every point of the frosted tube must
    satisfy the same equation. Returns the largest errors and the centres.
    """
    worst, centres = 0.0, []
    for drawn, t in zip(slices, TIMES):
        points = spacetime(drawn, MOVING_X)
        off_time = float(np.abs(points[:, 2] - t).max())
        off_curve = float(np.abs(residual(points, beta)).max())
        centre = points[:, :2].mean(axis=0)
        off_centre = max(abs(float(centre[0]) - beta * t), abs(float(centre[1])))
        if not max(off_time, off_curve, off_centre) <= ON_SURFACE:
            raise common.FigureError(f"the slice of the moving ring at t = {t} is not the boosted circle: it is off "
                                     f"its time by {off_time:.2e}, off the ellipse by {off_curve:.2e} and its centre "
                                     f"off x = beta t by {off_centre:.2e}")
        worst = max(worst, off_time, off_curve, off_centre)
        centres.append([round(float(centre[0]), 12), round(float(centre[1]), 12)])
    off_sheet = float(np.abs(residual(spacetime(sheet, MOVING_X), beta)).max())
    if not off_sheet <= ON_SURFACE:
        raise common.FigureError(f"the slanted frosted tube is not the worldsheet of the boosted circle: a point of it "
                                 f"is off the surface by {off_sheet:.2e}")
    return {"slices": worst, "tube": off_sheet, "centres": centres}


def require_at_rest(slices: list[np.ndarray], sheet: np.ndarray) -> float:
    """Stop unless the ring at rest and its upright frosted tube lie on the circle x^2 + y^2 = R^2 about one axis.

    Each slice must lie at the height of its time, and every point of the slices and of the tube must be at the
    distance R from the vertical axis at x = REST_X, y = 0, to ON_SURFACE. Returns the largest error.
    """
    worst = 0.0
    for drawn, t in zip(slices, TIMES):
        points = spacetime(drawn, REST_X)
        worst = max(worst, float(np.abs(points[:, 2] - t).max()), float(np.abs(residual(points, 0.0)).max()))
    worst = max(worst, float(np.abs(residual(spacetime(sheet, REST_X), 0.0)).max()))
    if not worst <= ON_SURFACE:
        raise common.FigureError(f"the ring at rest or its upright tube is off the circle of radius R about its axis, "
                                 f"or off its time, by {worst:.2e}")
    return worst


def require_same_times(rest: list[np.ndarray], moving: list[np.ndarray], sheets: list[np.ndarray]) -> list[float]:
    """Stop unless both rings are drawn at the same three equally spaced times, inside the times their tubes span.

    The time of a slice is read from the height at which it is drawn. Returns the times.
    """
    times = []
    for first, second in zip(rest, moving):
        a, b = spacetime(first, REST_X)[:, 2], spacetime(second, MOVING_X)[:, 2]
        if not (np.ptp(a) <= ON_SURFACE and np.ptp(b) <= ON_SURFACE and abs(a[0] - b[0]) <= ON_SURFACE):
            raise common.FigureError("the two rings are not drawn at the same times")
        times.append(float(a[0]))
    steps = np.diff(times)
    if len(times) != 3 or not (steps.min() > 0 and np.ptp(steps) <= ON_SURFACE):
        raise common.FigureError(f"the rings are not drawn at three equally spaced times: {times}")
    for sheet, axis in zip(sheets, (REST_X, MOVING_X)):
        span = spacetime(sheet, axis)[:, :, 2]
        if not (span.min() < times[0] and span.max() > times[-1]):
            raise common.FigureError("a frosted tube does not run from before the first time drawn to after the last")
    return times


def require_relation(beta: float) -> dict:
    """Stop unless E^2 = |p|^2 + M^2 holds to RELATION for the speed drawn, with M = 1 in arbitrary units.

    E = M / sqrt(1 - beta^2) is the energy and |p| = E beta the momentum of the ring moving at the speed beta whose
    rest energy is M. Returns E, |p| and E^2 - |p|^2 - M^2.
    """
    mass = 1.0
    energy = mass / factor(beta)
    momentum = energy * beta
    off = energy ** 2 - momentum ** 2 - mass ** 2
    if not abs(off) <= RELATION:
        raise common.FigureError(f"E^2 = |p|^2 + M^2 does not hold for the speed drawn: E^2 - |p|^2 - M^2 = {off:.2e}")
    return {"M": mass, "E": energy, "|p|": momentum, "E^2 - |p|^2 - M^2": off}


def require_generators(sheet: np.ndarray, axis: float, beta: float, slope_of_c: float) -> dict:
    """Stop unless every generator of a frosted tube is straight, with dx/dt = beta and dy/dt = 0, less than c.

    A generator is a column of the tube's grid, the path in time of one point of the ring. Between every two
    neighbouring rows the change of x over the change of t must be beta, and that of y zero, to ON_SURFACE, and the
    slope measured must be less than ``slope_of_c``, that of the line of c as drawn. Returns the slope measured and
    the largest error.
    """
    points = spacetime(sheet, axis)
    step = np.diff(points, axis=0)
    if not step[..., 2].min() > 0:
        raise common.FigureError("the rows of a frosted tube's grid do not follow one another in time")
    slope = step[..., 0] / step[..., 2]
    off = max(float(np.abs(slope - beta).max()), float(np.abs(step[..., 1] / step[..., 2]).max()))
    if not off <= ON_SURFACE:
        raise common.FigureError(f"the generators of a frosted tube are not straight lines with dx/dt = {beta}: they "
                                 f"are off by {off:.2e}")
    if not float(np.abs(slope).max()) < slope_of_c:
        raise common.FigureError(f"the generators of a frosted tube rise at the slope {float(slope.max()):.6f}, not "
                                 f"less than the slope {slope_of_c:.6f} of the line of c")
    return {"slope dx/dt": round(float(slope.mean()), 12), "largest error": off}


def start_of_line() -> np.ndarray:
    """The right-hand point of the first slice of the moving ring, as (x, y, t), from which the line of c rises."""
    t = TIMES[0]
    return np.array([BETA * t + RADIUS * factor(BETA), 0.0, t])


def line_of_c() -> list[np.ndarray]:
    """The dashes of the line of c, as arrays of points (x, y, t): x - x_0 = c (t - t_0), y = 0, from the first time to
    the top of the slanted tube, each dash DASH long with SPACE after it, measured along the line in (x, t)."""
    start = start_of_line()
    direction = np.array([C, 0.0, 1.0]) / np.hypot(C, 1.0)
    total = (TIMES[-1] + AFTER - start[2]) * np.hypot(C, 1.0)
    dashes, s = [], 0.0
    while s < total - 1e-12:
        end = min(s + DASH, total)
        dashes.append(start + np.linspace(s, end, 4)[:, None] * direction)
        s = end + SPACE
    return dashes


def require_line_of_c(dashes: list[np.ndarray], sheet: np.ndarray) -> dict:
    """Stop unless the dashes lie on the line of c and the slanted tube stays inside it.

    Every point of the dashes must lie on the line through the right-hand point of the first slice of the moving
    ring with dx/dt = c and y = 0, to ON_LINE, at no time before that slice, and in the scene that line must rise at
    45 degrees from the vertical, to ANGLE. At every time of the tube's grid after that slice, every point of the tube
    must lie at a smaller x than the line. Returns the slope dx/dt of the line, its angle in the scene, the least
    distance in x by which the tube stays inside it, as a fraction of the time elapsed, and that distance at the top.
    """
    start = start_of_line()
    points = np.concatenate([spacetime(dash, MOVING_X) for dash in dashes])
    off = max(float(np.abs((points[:, 0] - start[0]) - C * (points[:, 2] - start[2])).max()),
              float(np.abs(points[:, 1]).max()))
    if not (off <= ON_LINE and points[:, 2].min() >= start[2] - ON_LINE):
        raise common.FigureError(f"the dashes of the line of c are off the line x - x_0 = c (t - t_0), y = 0 by "
                                 f"{off:.2e}")
    slope = float((points[-1, 0] - points[0, 0]) / (points[-1, 2] - points[0, 2]))
    drawn = np.concatenate(dashes)
    angle = float(np.degrees(np.arctan2(drawn[-1, 0] - drawn[0, 0], drawn[-1, 2] - drawn[0, 2])))
    if not abs(angle - 45.0) <= ANGLE:
        raise common.FigureError(f"the line of c is drawn at {angle:.9f} degrees from the vertical, not 45")
    tube = spacetime(sheet, MOVING_X)
    later = tube[:, 0, 2] > start[2] + ON_LINE
    if not later.any():
        raise common.FigureError("the slanted tube does not run past the first time drawn")
    elapsed = tube[later, 0, 2] - start[2]
    inside = start[0] + C * elapsed - tube[later, :, 0].max(axis=1)
    if not inside.min() > 0:
        raise common.FigureError(f"the slanted tube reaches the line of c: it is {-inside.min():.2e} beyond it")
    return {"slope": slope, "angle": angle, "least inside per time elapsed": float((inside / elapsed).min()),
            "inside at the top": float(inside[-1])}


def require_apart(rest: np.ndarray, moving: np.ndarray) -> float:
    """Stop unless the two worldsheets, with the blue tubes on them, do not meet at any time; returns the least gap.

    The tubes' rows are at the same times, so the gap at each time is the least x of the moving row less the largest
    x of the row at rest, less the radii of two blue tubes.
    """
    gaps = moving[:, :, 0].min(axis=1) - rest[:, :, 0].max(axis=1) - 2 * TUBE
    if not gaps.min() > 0:
        raise common.FigureError(f"the two worldsheets meet: at one time they overlap by {-gaps.min():.3f}")
    return float(gaps.min())


def require_above_floor(sheets: list[np.ndarray], slices: list[np.ndarray], dashes: list[np.ndarray],
                        arrow_base: np.ndarray) -> float:
    """Stop unless nothing drawn reaches the floor z = 0; returns the least height of a frosted tube's edge."""
    lowest_sheet = min(float(sheet[..., 2].min()) for sheet in sheets)
    lowest_tube = min(float(ring[:, 2].min()) for ring in slices) - TUBE
    lowest_dash = min(float(dash[:, 2].min()) for dash in dashes) - LINE
    if not min(lowest_sheet, lowest_tube, lowest_dash, float(arrow_base[2])) > 0:
        raise common.FigureError("a part of the model reaches the floor")
    return lowest_sheet


def require_level(stage: studio.Stage, rest: list[np.ndarray], moving: list[np.ndarray]) -> float:
    """Stop unless the two slices drawn at each time are seen at one height in the photograph, to LEVEL.

    The height of a slice in the photograph is that of its centre, the mean of its points. Returns the largest
    difference between the two slices of one time, as a fraction of the picture's height.
    """
    worst = 0.0
    for first, second in zip(rest, moving):
        heights = [stage.project(ring.mean(axis=0))[1] for ring in (first, second)]
        worst = max(worst, abs(heights[0] - heights[1]))
    if not worst <= LEVEL:
        raise common.FigureError(f"the two slices drawn at one time are seen at heights that differ by {worst:.2e} "
                                 f"of the picture's height")
    return worst


def main() -> None:
    """Build the two worldsheets, photograph them and letter them."""
    require_slower_than_c(BETA)
    rest_sheet, moving_sheet = scene(worldsheet(0.0), REST_X), scene(worldsheet(BETA), MOVING_X)
    rest = [scene(slice_at(t, 0.0), REST_X) for t in TIMES]
    moving = [scene(slice_at(t, BETA), MOVING_X) for t in TIMES]
    dashes = [scene(dash, MOVING_X) for dash in line_of_c()]
    boosted = require_boosted(moving, moving_sheet, BETA)
    at_rest = require_at_rest(rest, rest_sheet)
    times = require_same_times(rest, moving, [rest_sheet, moving_sheet])
    relation = require_relation(BETA)
    line = require_line_of_c(dashes, moving_sheet)
    slants = [require_generators(rest_sheet, REST_X, 0.0, line["slope"]),
              require_generators(moving_sheet, MOVING_X, BETA, line["slope"])]
    gap = require_apart(rest_sheet, moving_sheet)
    top = float(rest_sheet[..., 2].max())
    arrow_base = np.array([REST_X - RADIUS - ARROW_GAP, 0.0, FLOAT])
    arrow = np.array([0.0, 0.0, top + ARROW_PAST - FLOAT])
    lowest = require_above_floor([rest_sheet, moving_sheet], rest + moving, dashes, arrow_base)

    stage = studio.Stage(__file__, extent=3.8, aspect=2.0)
    blue, frosted = stage.enamel(common.BLUE), stage.ghost(FROST, **FROSTED)
    grey = stage.material("satin", common.GREY)
    stage.sheet(rest_sheet, frosted, closed=(False, True), name="Worldsheet of the ring at rest")
    stage.sheet(moving_sheet, frosted, closed=(False, True), name="Worldsheet of the moving ring")
    for t, ring in zip(TIMES, rest):
        stage.tube(ring, TUBE, blue, name=f"Ring at rest at t = {t:g}")
    for t, ring in zip(TIMES, moving):
        stage.tube(ring, TUBE, blue, name=f"Moving ring at t = {t:g}")
    for k, dash in enumerate(dashes):
        stage.tube(dash, LINE, grey, closed=False, name=f"Line of c, dash {k + 1}")
    stage.arrow(arrow_base, arrow, stage.metal(), shaft=ARROW_SHAFT, name="Arrow of time")

    tip = arrow_base + arrow
    seen = np.concatenate([rest_sheet.reshape(-1, 3), moving_sheet.reshape(-1, 3), np.concatenate(dashes),
                           arrow_base[None, :], tip[None, :]])
    stage.camera(azimuth=AZIMUTH, elevation=ELEVATION, fit=seen, lens=LENS, margin=MARGIN, room=ROOM)
    level = require_level(stage, rest, moving)

    rest_top = np.array([REST_X, 0.0, top])
    moving_top = scene(np.array([BETA * (TIMES[-1] + AFTER), 0.0, TIMES[-1] + AFTER]), MOVING_X)
    stage.label(r"at rest: energy $M$", (stage.project(rest_top)[0], HEADINGS), va="top")
    stage.label(r"in motion: energy $E$, momentum $p$", (stage.project(moving_top)[0], HEADINGS), va="top")
    stage.label(FOOTER, (0.5, FOOT), va="bottom")
    stage.label("time", tip, offset=(0, 5), va="bottom")
    along = dashes[int(LINE_LABEL * len(dashes))][0]
    stage.label("the speed $c$\nof the added action", along, offset=(12, -10), ha="left", va="top", leader=True)

    stage.computed.update({
        "speed beta of the moving ring, in units of c": BETA,
        "factor sqrt(1 - beta^2) of shortening along the motion": factor(BETA),
        "times of the slices": times, "radius R of the ring at rest": RADIUS,
        "largest error of the moving slices from the boosted circle, their times and x = beta t": boosted["slices"],
        "largest error of the slanted tube from the boosted circle": boosted["tube"],
        "centres (x, y) of the moving slices, from the place of the centre at t = 0": boosted["centres"],
        "largest error of the ring at rest and its tube from the circle of radius R": at_rest,
        "M, E, |p| and E^2 - |p|^2 - M^2, with M = 1 in arbitrary units": relation,
        "slopes dx/dt of the generators of the tube at rest and of the slanted tube, and their largest errors": slants,
        "slope dx/dt of the line of c": line["slope"],
        "angle of the line of c from the vertical in the scene, in degrees": round(line["angle"], 9),
        "least distance in x by which the slanted tube stays inside the line of c, per unit of time elapsed":
            round(line["least inside per time elapsed"], 12),
        "distance in x by which the slanted tube stays inside the line of c at its top":
            round(line["inside at the top"], 12),
        "least clear gap between the two worldsheets": round(gap, 6),
        "least height of a frosted tube above the floor": round(lowest, 6),
        "largest difference of the heights at which the two slices of one time are seen, in heights of the picture":
            level})
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
