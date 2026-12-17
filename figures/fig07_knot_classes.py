"""Figure 7: knot classes and their energy floors (Section 3, Corollary 3.2).

What it is for: a rendered model of the lower bound of Corollary 3.2, which says that every knot class K of
crossing number c(K) satisfies inf_K F_C >= 4 pi sqrt(alpha_T alpha_K) + alpha_ex (2 pi c(K) + 4). Three closed
curves, shown as blue tubes, stand for three knot classes: an unknot, a trefoil and a figure-eight knot. Each is
held on a thin steel rod above a plinth, and the height of the plinth stands for the floor of its class, the right
side of that bound. The three plinths share one long low base, which stands for the part
4 pi sqrt(alpha_T alpha_K) + 4 alpha_ex, the same for every knot class. On the base each plinth is a stack of c(K)
equal slabs, one for each crossing, and each slab stands for 2 pi alpha_ex: none for the unknot, three for the
trefoil, four for the figure-eight knot. The field v is not drawn, because the corollary concerns the knot class
of the curve.

What is to scale is the number of slabs: the height of a plinth above the base is c(K) times the height of one
slab. Everything else is chosen for illustration. The height of the base is arbitrary, because its share of a floor
depends on the constants and alpha_ex has no declared value, and so is the height at which a knot is held above
its plinth: the figure compares the floors alone, and of them only the part 2 pi alpha_ex c(K), and it says
nothing of the least energy in a class or of the energy of the shapes drawn. Those shapes are the standard
trigonometric curves, a round circle, (sin t + 2 sin 2t, cos t - 2 cos 2t, -sin 3t) and
((2 + cos 2t) cos 3t, (2 + cos 2t) sin 3t, sin 4t), made similar sizes, stood upright, turned to show their
crossings to the camera and moved to their places above the plinths, by a scaling, rotations and a shift alone.
They are chosen for illustration and are not offered as the minimisers of Theorem 3.1: the figure says nothing of
the shape of a minimiser in any class, and the shapes of the minimisers in the classes of the trefoil and of the
figure-eight knot are not known here.

Source: the bound is that of Corollary 3.2, as the paper states it. The paper cites for it Freedman, He and Wang
(doi:10.2307/2946626), the entry Freedman1994: for the floor 2 pi c(K) + 4 of the Moebius energy and for the
statement that only finitely many knot classes lie below any energy.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig07_knot_classes.jpg``, ``.blend`` and ``.json``; the record holds, for each curve, the
crossing number the figure gives its class, the number of its slabs, the crossings counted in the photograph and
from a second side, the knot determinant found from each of the two views, the least angle and the least spacing
of the crossings in the photograph, the radius of its tightest bend and the least distance between two of its
points far apart along it, and with them the heights of a slab and of the base.

Guards (each stops the script and nothing is written): those of ``figures/studio.py``, and
* every tube is embedded with clearance: the tightest bend of its curve has a radius of more than two tube radii,
  and the least distance between two points far apart along the curve exceeds two and a half tube diameters
  (``require_embedded``);
* the number of slabs of each plinth is the crossing number of its class, the slabs are all equal in length, depth
  and height, each stack stands on the base and rises without a gap, the stacks lie on the base and apart from
  each other, and the base stands on the floor (``require_plinths``);
* every knot is held clear of its plinth, on a rod that stands on the top of the plinth (``require_held``), and
  neighbouring knots stand apart, an upright plane passing between their tubes (``require_apart``);
* the knot type of every curve is the one lettered. The curve is seen flat in two ways, as the camera photographs
  it and from a second side, from which the trefoil and the figure-eight knot show more crossings. In each view
  the crossings are found, with the strand that is on top, and the knot determinant is computed from them: the
  absolute value of a first minor of the matrix of the colouring equations (``diagram``). A view that is not in
  general position is refused: no stretch of the curve may be seen end-on, the strands must cross at an angle,
  one clear over the other and away from the corners of the polygon through the curve's points, and no two
  crossings may coincide (``crossings``). All the first minors must agree. From both views the determinant
  must be 1 for the unknot, 3 for the trefoil and 5 for the figure-eight knot, and neither view may show fewer
  crossings than the crossing number (``require_knot``);
* the photograph shows exactly c(K) crossings of each knot, which is the number lettered beside its name, and
  shows them clearly: no two strands cross at less than a set angle, and no two crossings are nearer to each
  other than a set share of the knot's width (``require_clear``). A view of at most four crossings with the
  determinant 1, 3 or 5 is a view of the unknot, the trefoil or the figure-eight knot and of no other knot, by
  the standard table of knots, which the script takes as known and does not prove.

How it is run: ``python figures/fig07_knot_classes.py`` from the repository's root; with ``FILAMENT_RENDER=draft``
it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import numpy as np

import common
import geometry
import studio

POINTS = 960                 # points of each curve
KNOTS = (("unknot", 0, 1), ("trefoil", 3, 3), ("figure-eight knot", 4, 5))
                             # what the figure says of each curve: its name, the crossing number c of its class
                             # and its knot determinant
SIZES = (0.92, 1.08, 1.00)   # the greatest distance of each drawn curve from its own middle
ROLLS = (0.0, 0.0, -90.0)    # the turn of each curve in its own plane, in degrees, which brings a lobe to the bottom
TURNS = (0.0, 0.0, -10.0)    # the turn of each upright curve about its rod, in degrees, anticlockwise from above,
                             # which opens the crossings of the figure-eight knot to the camera
TUBE = 0.050                 # the radius of every tube
CLEARANCE = 2.5              # a tube is embedded with clearance when the least distance between two points far
                             # apart along its curve exceeds this many tube diameters
PITCH = 3.55                 # the distance between the middles of neighbouring plinths
BASE = (2 * PITCH + 2.00, 1.45, 0.26)    # the base: its length, its depth and its height, which is arbitrary
SLAB = (1.15, 1.00, 0.18)    # a slab: its length, its depth and its height
EDGE = 0.012                 # the rounding of the edges of the base and of the slabs
REVEAL = (0.06, 0.035)       # the foot on which the base and every slab stand, which leaves a shadow line beneath
                             # them: how far it stands back from their sides, and its height
HELD = 0.20                  # the height of a knot's lowest point above the top of its plinth, which is arbitrary
ROD = 0.022                  # the radius of a steel rod
FOOT = (0.085, 0.020)        # the foot of a rod: its radius and its thickness
PLASTER = "#d9d6d0"          # the colour of the base and of the slabs
AZIMUTH, ELEVATION, LENS = 12.0, 18.0, 100.0     # the camera: degrees to the right and above, and its lens
ROOM = (0.0, 0.0, 0.14, 0.02)            # the parts of the picture kept free at its left, right, bottom and top
SIDE = (80.0, 0.0)           # the second side from which each curve is seen: degrees round from its own front,
                             # and degrees above
END_ON = 0.10                # general position: no side of a curve may be seen shorter than this share of the
                             # longest seen, each compared with its true length
TRANSVERSE = 15.0            # general position: two strands cross at an angle of at least this many degrees
DISTINCT = 0.03              # general position: two crossings are at least this share of the diagram's width apart
CLEAR = (25.0, 0.15)         # in the photograph: the least angle at which two strands may cross, in degrees, and
                             # the least distance between two crossings, as a share of the knot's width
TOLERANCE = 1e-9             # for what is said to be equal, or to meet
NAMES_Y = 0.055              # the baseline of the names, as a fraction of the picture's height


def shape(name: str) -> np.ndarray:
    """The curve of a knot in its own coordinates, by its standard trigonometric parametrisation.

    The unknot is the round circle of radius one in the plane of the first two coordinates. Stops on a name for
    which the figure has no curve.
    """
    t = geometry.angles(POINTS)
    if name == "unknot":
        return geometry.circle(1.0, POINTS)
    if name == "trefoil":
        return np.stack([np.sin(t) + 2 * np.sin(2 * t), np.cos(t) - 2 * np.cos(2 * t), -np.sin(3 * t)], axis=1)
    if name == "figure-eight knot":
        return np.stack([(2 + np.cos(2 * t)) * np.cos(3 * t), (2 + np.cos(2 * t)) * np.sin(3 * t), np.sin(4 * t)],
                        axis=1)
    raise common.FigureError(f"the figure has no curve for {name!r}")


def stood(curve: np.ndarray, size: float, roll: float, turn: float) -> np.ndarray:
    """A curve made the given size, turned in its own plane, stood upright and turned about the vertical.

    The curve is scaled until its greatest distance from the origin is ``size`` and turned by ``roll`` degrees
    about its own third axis. A quarter of a turn about the x-axis then carries its own plane to the upright plane
    y = 0 and its third axis to the front, -y, and it is last turned by ``turn`` degrees about the z-axis. These are
    a scaling and three rotations, so the knot class of the curve is not changed, and neither is its handedness.
    """
    first, last = np.radians(roll), np.radians(turn)
    rolled = np.array([[np.cos(first), -np.sin(first), 0.0], [np.sin(first), np.cos(first), 0.0], [0.0, 0.0, 1.0]])
    upright = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]])
    turned = np.array([[np.cos(last), -np.sin(last), 0.0], [np.sin(last), np.cos(last), 0.0], [0.0, 0.0, 1.0]])
    out = curve @ (turned @ upright @ rolled).T
    return out * size / float(np.linalg.norm(out, axis=1).max())


def clearance(curve: np.ndarray) -> tuple[float, float]:
    """The radius of a curve's tightest bend and the least distance between two points far apart along it.

    Two points are far apart when the curve between them, the shorter way round, is at least half a turn of the
    tightest bend long, to the share TOLERANCE; between nearer points it is the radius of the bend that keeps a
    tube from meeting itself. There are always such points: on a round circle they are the ends of its diameters.
    """
    step = geometry.tangent(curve)[1] * 2 * np.pi / len(curve)
    bend = float(1.0 / np.sqrt((geometry.curvature(curve) ** 2).sum(1).max()))
    place = np.concatenate([[0.0], np.cumsum((step[:-1] + step[1:]) / 2)])
    along = np.abs(place[:, None] - place[None, :])
    along = np.minimum(along, float(step.sum()) - along)
    chord = np.linalg.norm(curve[:, None, :] - curve[None, :, :], axis=2)
    chord[along < np.pi * bend * (1.0 - TOLERANCE)] = np.inf
    return bend, float(chord.min())


def require_embedded(curve: np.ndarray, what: str) -> tuple[float, float]:
    """Stop unless a tube of the radius TUBE about a curve is embedded with clearance; returns the two distances judged.

    The tightest bend must have a radius of more than two tube radii, and the least distance between two points far
    apart along the curve must exceed CLEARANCE tube diameters. Both must be finite numbers. ``what`` names the
    curve in the message of a stop.
    """
    bend, least = clearance(curve)
    if not (np.isfinite(bend) and np.isfinite(least)):
        raise common.FigureError(f"the clearance of the tube of {what} could not be measured")
    if not bend > 2 * TUBE:
        raise common.FigureError(f"the tube of {what} folds on itself: its tightest bend has the radius {bend:.3f}, "
                                 f"not more than twice the tube's radius {TUBE:.3f}")
    if not least > CLEARANCE * 2 * TUBE:
        raise common.FigureError(f"the tube of {what} is not embedded with clearance: two of its stretches come "
                                 f"within {least:.3f}, not more than {CLEARANCE} tube diameters "
                                 f"({CLEARANCE * 2 * TUBE:.3f})")
    return bend, least


def plinth(middle: float, count: int) -> list[tuple[np.ndarray, np.ndarray]]:
    """The slabs of a plinth whose middle is at the given x, from the lowest up: the centre and the lengths of each."""
    return [(np.array([middle, 0.0, BASE[2] + (level + 0.5) * SLAB[2]]), np.array(SLAB, dtype=float))
            for level in range(count)]


def require_plinths(plinths: list[list[tuple[np.ndarray, np.ndarray]]],
                    base: tuple[np.ndarray, np.ndarray]) -> list[float]:
    """Stop unless the plinths are what the figure says they are; returns the height of the top of each.

    The number of slabs of each plinth must be the crossing number of its class. All the slabs must be equal in
    length, depth and height. The top of each plinth must be c(K) slabs above the base, and its stack must stand
    on the base and rise without a gap, slab upon slab, each exactly over the one beneath. The stacks must lie
    within the top of the base and apart from each other, and the base must stand on the floor.
    """
    centre, size = base
    ground = float(centre[2] + 0.5 * size[2])
    if not abs(centre[2] - 0.5 * size[2]) <= TOLERANCE:
        raise common.FigureError("the base does not stand on the floor")
    lengths = np.array([slab[1] for stack in plinths for slab in stack])
    if len(lengths) and not float(np.abs(lengths - lengths[0]).max()) <= TOLERANCE:
        raise common.FigureError("the slabs are said to be equal, and their lengths, depths or heights differ")
    tops, spans = [], []
    for (name, crossing, _), stack in zip(KNOTS, plinths):
        if len(stack) != crossing:
            raise common.FigureError(f"the plinth of the {name} has {len(stack)} slabs, and the crossing number of "
                                     f"its class is {crossing}")
        highest = max((float(place[2] + 0.5 * sides[2]) for place, sides in stack), default=ground)
        if stack and not abs(highest - ground - crossing * stack[0][1][2]) <= TOLERANCE:
            raise common.FigureError(f"the plinth of the {name} is not {crossing} slabs high")
        top = ground
        for place, sides in stack:
            if not abs(place[2] - 0.5 * sides[2] - top) <= TOLERANCE:
                raise common.FigureError(f"a slab of the plinth of the {name} does not rest on what is beneath it")
            if not float(np.abs(place[:2] - stack[0][0][:2]).max()) <= TOLERANCE:
                raise common.FigureError(f"a slab of the plinth of the {name} is not exactly over the one beneath")
            if not (np.abs(place[:2] - centre[:2]) + 0.5 * sides[:2] < 0.5 * size[:2]).all():
                raise common.FigureError(f"a slab of the plinth of the {name} reaches beyond the base")
            top = float(place[2] + 0.5 * sides[2])
        tops.append(top)
        if stack:
            spans.append((stack[0][0][0] - 0.5 * stack[0][1][0], stack[0][0][0] + 0.5 * stack[0][1][0]))
    for (_, right), (left, _) in zip(spans[:-1], spans[1:]):
        if not left > right:
            raise common.FigureError("two plinths are not apart from each other")
    return tops


def require_held(curve: np.ndarray, top: float, rest: tuple[np.ndarray, np.ndarray], what: str) -> np.ndarray:
    """Stop unless a knot is held clear of its plinth on a rod that stands on the plinth; returns its lowest point.

    The tube must stay more than its own radius above the top of the plinth. The lowest point of the curve, where
    the rod meets it, must be over the top face of the block the rod rests on, ``rest``, which is the highest slab
    of the plinth, or the base if the plinth has no slab, and the foot of the rod must be on that face.
    """
    low = curve[int(np.argmin(curve[:, 2]))]
    if not low[2] - TUBE > top + TUBE:
        raise common.FigureError(f"the tube of {what} is not held clear of its plinth")
    centre, size = rest
    if not abs(centre[2] + 0.5 * size[2] - top) <= TOLERANCE:
        raise common.FigureError(f"the rod of {what} is said to rest on the top of its plinth, and it does not")
    if not (np.abs(low[:2] - centre[:2]) + FOOT[0] < 0.5 * size[:2]).all():
        raise common.FigureError(f"the rod of {what} does not stand on the top of its plinth")
    return low


def require_apart(curves: list[np.ndarray]) -> None:
    """Stop unless neighbouring knots stand apart: an upright plane across the base passes between their tubes."""
    for left, right in zip(curves[:-1], curves[1:]):
        if not float(left[:, 0].max()) + TUBE < float(right[:, 0].min()) - TUBE:
            raise common.FigureError("two neighbouring knots do not stand apart from each other")


def photographed(stage: studio.Stage, curve: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """A curve as the camera photographs it: where each point falls in the picture, and how far off it is.

    The places are those of ``Stage.project``, in units of the picture's width both across and up, so that an
    angle between them is the angle seen in the picture. The distance of a point is measured along the camera's
    axis. It changes evenly along a straight side of the curve, and of two points that fall on one place of the
    picture the nearer to the camera has the smaller distance.
    """
    scene = stage.scene
    wide = scene.render.resolution_x / scene.render.resolution_y
    flat = np.array([stage.project(point) for point in curve]) * np.array([1.0, 1.0 / wide])
    placed = np.array(scene.camera.matrix_world)
    return flat, (placed[:3, 3] - curve) @ placed[:3, 2]


def from_the_side(curve: np.ndarray, turn: float) -> tuple[np.ndarray, np.ndarray]:
    """A curve as seen from far away on its second side: its points on a plane across the line of sight, and how far.

    The line of sight is that of a camera at the azimuth and the elevation SIDE, as ``Stage.camera`` counts them,
    the azimuth being counted from the front of the knot itself, which is turned by ``turn`` degrees about its
    rod. The distances are counted along the line of sight from the plane through the origin, the nearer point
    having the smaller one.
    """
    round_it, above = np.radians(SIDE[0] + turn), np.radians(SIDE[1])
    back = np.array([np.sin(round_it) * np.cos(above), -np.cos(round_it) * np.cos(above), np.sin(above)])
    right = np.array([np.cos(round_it), np.sin(round_it), 0.0])
    up = np.cross(right, -back)
    return np.stack([curve @ right, curve @ up], axis=1), -(curve @ back)


def whole_determinant(rows: list[list[int]]) -> int:
    """The determinant of a square matrix of whole numbers, exactly, by elimination without fractions.

    The determinant of the matrix with no rows is one.
    """
    work = [list(row) for row in rows]
    size = len(work)
    if size == 0:
        return 1
    sign, last = 1, 1
    for pivot in range(size - 1):
        if work[pivot][pivot] == 0:
            other = next((row for row in range(pivot + 1, size) if work[row][pivot] != 0), None)
            if other is None:
                return 0
            work[pivot], work[other] = work[other], work[pivot]
            sign = -sign
        for row in range(pivot + 1, size):
            for column in range(pivot + 1, size):
                work[row][column] = (work[row][column] * work[pivot][pivot]
                                     - work[row][pivot] * work[pivot][column]) // last
        last = work[pivot][pivot]
    return sign * work[-1][-1]


def crossings(curve: np.ndarray, flat: np.ndarray, depth: np.ndarray, what: str, view: str) -> list[dict]:
    """The crossings of a closed curve seen flat: where the two strands of each are along the curve, and which is over.

    The curve is the closed polygon through its points, which is the centre line of the tube drawn. Two of its
    sides that are not neighbours cross where they meet in the flat view, and the strand nearer to the eye is on
    top. A place along the curve is the number of a point plus the share of the side after it. Stops unless the
    view is in general position: no side may be seen end-on (END_ON), no two sides may lie along one line, no
    side may meet another at one of their ends, to the share TOLERANCE of a side, two strands must cross at an
    angle of at least TRANSVERSE degrees, every point of the side on top must be nearer to the eye than every
    point of the side beneath by more than a tube diameter, and two crossings must be at least the share DISTINCT
    of the diagram's width apart. ``what`` and ``view`` name the curve and the view in the message of a stop.
    """
    count = len(flat)
    step = np.roll(flat, -1, axis=0) - flat
    seen = np.linalg.norm(step, axis=1) / np.linalg.norm(np.roll(curve, -1, axis=0) - curve, axis=1)
    if not float(seen.min()) > END_ON * float(seen.max()):
        raise common.FigureError(f"a stretch of {what} is seen end-on {view}, so that view is not in general position")
    number = np.arange(count)
    between = (number[None, :] - number[:, None]) % count
    pairs = (number[:, None] < number[None, :]) & (between > 1) & (between < count - 1)
    gap = flat[None, :, :] - flat[:, None, :]
    turn = step[:, None, 0] * step[None, :, 1] - step[:, None, 1] * step[None, :, 0]
    with np.errstate(divide="ignore", invalid="ignore"):          # sides seen parallel meet at no finite place
        first = (gap[..., 0] * step[None, :, 1] - gap[..., 1] * step[None, :, 0]) / turn
        second = (gap[..., 0] * step[:, None, 1] - gap[..., 1] * step[:, None, 0]) / turn
        at_an_end = ((np.minimum(np.abs(first), np.abs(first - 1)) <= TOLERANCE)
                     & (second >= -TOLERANCE) & (second <= 1 + TOLERANCE))
        at_an_end |= ((np.minimum(np.abs(second), np.abs(second - 1)) <= TOLERANCE)
                      & (first >= -TOLERANCE) & (first <= 1 + TOLERANCE))
        meet = pairs & (first > 0) & (first < 1) & (second > 0) & (second < 1)
    if (pairs & (np.isnan(first) | np.isnan(second))).any():
        raise common.FigureError(f"two sides of {what} lie along one line {view}, so that view is not in general "
                                 f"position")
    if (pairs & at_an_end).any():
        raise common.FigureError(f"two sides of {what} meet at an end of one of them {view}, so that view is not in "
                                 f"general position")
    near, far = np.minimum(depth, np.roll(depth, -1)), np.maximum(depth, np.roll(depth, -1))
    width = float(max(np.ptp(flat[:, 0]), np.ptp(flat[:, 1])))
    found = []
    for a, b in zip(*np.nonzero(meet)):
        sine = abs(float(turn[a, b])) / float(np.linalg.norm(step[a]) * np.linalg.norm(step[b]))
        angle = float(np.degrees(np.arcsin(min(sine, 1.0))))
        if not angle >= TRANSVERSE:
            raise common.FigureError(f"two strands of {what} cross at {angle:.1f} degrees {view}, so that view is "
                                     f"not in general position")
        places = (float(a + first[a, b]), float(b + second[a, b]))
        if far[a] + 2 * TUBE < near[b]:
            over, under = places
        elif far[b] + 2 * TUBE < near[a]:
            under, over = places
        else:
            raise common.FigureError(f"at a crossing of {what} {view} neither strand is clear over the other")
        found.append({"over": over, "under": under, "angle": angle, "where": flat[a] + first[a, b] * step[a]})
    for one in range(len(found)):
        for other in range(one):
            apart = float(np.linalg.norm(found[one]["where"] - found[other]["where"]))
            if not apart >= DISTINCT * width:
                raise common.FigureError(f"two crossings of {what} coincide {view}, so that view is not in general "
                                         f"position")
    return found


def diagram(curve: np.ndarray, flat: np.ndarray, depth: np.ndarray, what: str, view: str) -> dict:
    """What a flat view of a closed curve shows: its crossings, their least angle and spacing, and its determinant.

    The crossings cut the curve into as many arcs as there are crossings, each running from one passage beneath a
    crossing to the next. A colouring gives each arc a number so that at every crossing twice the number of the arc
    on top is the sum of the numbers of the two arcs that end there. The matrix of these equations has one row for
    each crossing and one column for each arc, and the absolute value of any of its first minors, the determinants
    left when one row and one column are struck out, is the knot determinant, which is the same for every view of
    every curve of one knot class. A view with no crossing, or with one, is a view of the unknot, whose
    determinant is 1. Stops unless the view is in general position (``crossings``) and all the first minors agree,
    as they must. The spacing of the crossings is given as a share of the diagram's width.
    """
    found = crossings(curve, flat, depth, what, view)
    count = len(found)
    width = float(max(np.ptp(flat[:, 0]), np.ptp(flat[:, 1])))
    spacing = [float(np.linalg.norm(found[one]["where"] - found[other]["where"])) / width
               for one in range(count) for other in range(one)]
    out = {"crossings": count, "determinant": 1,
           "least angle": min((crossing["angle"] for crossing in found), default=None),
           "least spacing": min(spacing, default=None)}
    if count < 2:
        return out
    beneath = np.sort([crossing["under"] for crossing in found])
    rows = []
    for crossing in found:
        row = [0] * count
        after = int(np.searchsorted(beneath, crossing["under"]))
        row[(int(np.searchsorted(beneath, crossing["over"], side="right")) - 1) % count] += 2
        row[(after - 1) % count] -= 1
        row[after] -= 1
        rows.append(row)
    minors = {abs(whole_determinant([[rows[i][j] for j in range(count) if j != column]
                                     for i in range(count) if i != row]))
              for row in range(count) for column in range(count)}
    if len(minors) != 1:
        raise common.FigureError(f"the first minors of the colouring matrix of {what} {view} do not agree: "
                                 f"{sorted(minors)}")
    out["determinant"] = int(minors.pop())
    return out


def require_knot(shown: dict, name: str, crossing: int, determinant: int, view: str) -> None:
    """Stop unless a view of a curve has the determinant of the knot lettered and no fewer crossings than its class.

    The unknot, the trefoil and the figure-eight knot have the determinants 1, 3 and 5, and no view of a knot
    shows fewer crossings than the crossing number of its class. They are also the only knot classes that have a
    view of at most four crossings, their crossing numbers being 0, 3 and 4, so that a curve with such a view is
    named by its determinant; the photograph is such a view of each curve (``require_clear``). These are standard
    facts of knot theory, which the script takes as known and does not prove.
    """
    if shown["determinant"] != determinant:
        raise common.FigureError(f"the curve lettered {name!r} has the knot determinant {shown['determinant']} "
                                 f"{view}, and the determinant of the {name} is {determinant}")
    if shown["crossings"] < crossing:
        raise common.FigureError(f"the curve lettered {name!r} shows {shown['crossings']} crossings {view}, fewer "
                                 f"than the crossing number {crossing} of its class")


def require_clear(shown: dict, name: str, crossing: int) -> None:
    """Stop unless the photograph shows exactly the crossing number of crossings of a knot, and shows them clearly.

    The strands must cross at no less than CLEAR[0] degrees in the picture, and two crossings must be no nearer to
    each other than the share CLEAR[1] of the knot's width in the picture.
    """
    if shown["crossings"] != crossing:
        raise common.FigureError(f"the photograph shows {shown['crossings']} crossings of the {name}, and the "
                                 f"number lettered is {crossing}")
    if crossing and not (shown["least angle"] >= CLEAR[0] and shown["least spacing"] >= CLEAR[1]):
        raise common.FigureError(f"the crossings of the {name} are not clear in the photograph: the least angle is "
                                 f"{shown['least angle']:.1f} degrees and the least spacing "
                                 f"{shown['least spacing']:.3f} of the knot's width")


def block(stage: studio.Stage, centre, lengths, material, name: str) -> None:
    """A block as the figure builds it, the base or a slab: a body on a narrower foot, which leaves a shadow line.

    The block fills the given lengths about the given centre. Its foot is REVEAL[1] high and stands REVEAL[0] back
    from the body on every side, so that blocks stacked on each other can be told apart and counted.
    """
    centre, lengths = np.asarray(centre, dtype=float), np.asarray(lengths, dtype=float)
    bottom = centre[2] - 0.5 * lengths[2]
    foot = np.array([lengths[0] - 2 * REVEAL[0], lengths[1] - 2 * REVEAL[0], REVEAL[1]])
    body = np.array([lengths[0], lengths[1], lengths[2] - REVEAL[1]])
    stage.box([centre[0], centre[1], bottom + 0.5 * foot[2]], foot, material, name=f"{name}, its foot", bevel=0.0)
    stage.box([centre[0], centre[1], bottom + foot[2] + 0.5 * body[2]], body, material, name=name, bevel=EDGE)


def exhibits() -> tuple[tuple[np.ndarray, np.ndarray], list[dict]]:
    """The base and the three exhibits, once the guards that need no camera have passed.

    An exhibit is a knot with its plinth: its name, the crossing number and the determinant the figure gives it,
    the middle of its plinth, the slabs of the plinth and the height of its top, its curve as it is held above the
    plinth, the lowest point of the curve, where the rod meets it, and what is recorded of it. Stops unless the
    plinths are as ``require_plinths`` asks, every tube is embedded with clearance (``require_embedded``), every
    knot is held clear of its plinth (``require_held``), every curve, seen from its second side, has the
    determinant of the knot lettered (``require_knot``) and neighbouring knots stand apart (``require_apart``).
    """
    base = (np.array([0.0, 0.0, 0.5 * BASE[2]]), np.array(BASE, dtype=float))
    middles = [(place - (len(KNOTS) - 1) / 2) * PITCH for place in range(len(KNOTS))]
    plinths = [plinth(middle, crossing) for middle, (_, crossing, _) in zip(middles, KNOTS)]
    tops = require_plinths(plinths, base)
    made = []
    for (name, crossing, determinant), size, roll, turn, middle, stack, top in zip(KNOTS, SIZES, ROLLS, TURNS,
                                                                                    middles, plinths, tops):
        upright = stood(shape(name), size, roll, turn)
        bend, least = require_embedded(upright, f"the {name}")
        low = upright[int(np.argmin(upright[:, 2]))]
        curve = upright + np.array([middle - low[0], -low[1], top + HELD - low[2]])
        low = require_held(curve, top, stack[-1] if stack else base, f"the {name}")
        sideways = diagram(curve, *from_the_side(curve, turn), f"the {name}", "from its second side")
        require_knot(sideways, name, crossing, determinant, "from its second side")
        record = {"crossing number of the class": crossing, "slabs of the plinth": len(stack),
                  "crossings seen from the second side": sideways["crossings"],
                  "determinant from the second side": sideways["determinant"],
                  "radius of the tightest bend": round(bend, 6),
                  "least distance between points far apart along the curve": round(least, 6),
                  "that distance in tube diameters": round(least / (2 * TUBE), 4)}
        made.append({"name": name, "crossing": crossing, "determinant": determinant, "middle": middle,
                     "slabs": stack, "top": top, "curve": curve, "low": low, "record": record})
    require_apart([exhibit["curve"] for exhibit in made])
    return base, made


def build(stage: studio.Stage, base: tuple[np.ndarray, np.ndarray], made: list[dict]) -> np.ndarray:
    """Put the base, the plinths, the rods and the knots on the stage; returns the points the camera must show."""
    plaster, steel, blue = stage.material("matte", PLASTER), stage.metal(), stage.enamel(common.BLUE)
    block(stage, base[0], base[1], plaster, "Base")
    seen = [base[0] + 0.5 * base[1] * np.array(corner)
            for corner in ((-1, -1, -1), (1, -1, -1), (-1, 1, 1), (1, 1, 1))]
    for exhibit in made:
        name, low = exhibit["name"], exhibit["low"]
        for level, (place, lengths) in enumerate(exhibit["slabs"], start=1):
            block(stage, place, lengths, plaster, f"Slab {level} of the plinth of the {name}")
        foot = np.array([low[0], low[1], exhibit["top"]])
        stage.cylinder(foot, foot + np.array([0.0, 0.0, FOOT[1]]), FOOT[0], steel,
                       name=f"Foot of the rod of the {name}")
        stage.cylinder(foot, low, ROD, steel, name=f"Rod of the {name}")
        stage.tube(exhibit["curve"], TUBE, blue, name=f"The {name}")
        for reach in ((0.0, 0.0, TUBE), (TUBE, 0.0, 0.0), (-TUBE, 0.0, 0.0)):
            seen.extend(exhibit["curve"] + np.array(reach))
    return np.array(seen)


def main() -> None:
    """Build the base, the plinths and the knots, check what the figure says of them, photograph and letter them."""
    stage = studio.Stage(__file__, extent=PITCH + 1.4, aspect=2.4)
    base, made = exhibits()
    stage.camera(azimuth=AZIMUTH, elevation=ELEVATION, fit=build(stage, base, made), lens=LENS, margin=1.07,
                 room=ROOM)

    for exhibit in made:
        name, crossing = exhibit["name"], exhibit["crossing"]
        shown = diagram(exhibit["curve"], *photographed(stage, exhibit["curve"]), f"the {name}", "in the photograph")
        require_knot(shown, name, crossing, exhibit["determinant"], "in the photograph")
        require_clear(shown, name, crossing)
        exhibit["record"].update({
            "crossings in the photograph": shown["crossings"],
            "determinant from the photograph": shown["determinant"],
            "least angle of a crossing in the photograph, in degrees":
                None if shown["least angle"] is None else round(shown["least angle"], 3),
            "least distance between crossings in the photograph, as a share of the knot's width":
                None if shown["least spacing"] is None else round(shown["least spacing"], 4)})
        stage.computed[name] = exhibit["record"]
        across = stage.project([exhibit["middle"], 0.0, 0.0])[0]
        stage.label(f"{name}  $c = {shown['crossings']}$", (across, NAMES_Y), va="baseline")
    stage.computed["height of a slab"] = SLAB[2]
    stage.computed["height of the base, which is arbitrary"] = BASE[2]

    slab = made[1]["slabs"][-1]
    stage.label("each crossing adds\n" r"$2\pi\alpha_{\mathrm{ex}}$ to the" "\nenergy floor",
                slab[0] + np.array([0.5 * SLAB[0], -0.15, 0.0]), offset=(14, 13), ha="left", va="center", leader=True,
                size=common.SMALL_PT)
    stage.label("the same for\nevery knot", np.array([-0.5 * PITCH + 0.10, -0.35, BASE[2]]), offset=(0, 26),
                ha="center", va="bottom", leader=True, size=common.SMALL_PT)
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
