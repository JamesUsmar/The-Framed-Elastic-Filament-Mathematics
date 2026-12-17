"""Figure 5: one linking number shared between writhe and twist, on three bands that each wind once (Section 2).

What it is for: a rendered model of the identity Lk(gamma, v-hat) = Wr[gamma] + Tw[gamma, v-hat] that Section 2
quotes for a framed curve. Three closed curves gamma stand side by side, each a blue tube, and each carries a unit
normal field shown as a band, as in Figure 4: the band runs from the curve to the curve pushed along the field,
gamma + WIDTH v / |v|, an orange tube, and its two faces have different colours. All three framed curves have
linking number 1. What differs is how that 1 is shared between the writhe Wr, which depends on the curve alone, and
the twist Tw, which depends on the curve and its field, as the notation Wr[gamma] and Tw[gamma, v-hat] of Section 2
says. From left to right: a flat ring, whose writhe is zero, so that its band has one full twist; a loop bent out
of its plane, with about half of each; and a loop close to a figure of eight, one stretch passing over the other,
whose band is almost untwisted.

The two loops on the right are the curve SIZE (-s A sin 2 phi, sin phi, H cos^M phi), turned and placed so that it
is seen clearly; s = +1 or -1 is the sense of the frame of ``figures/geometry.py``, so that the writhe is positive
as that module counts it. Seen along its third axis this curve is a figure of eight with one crossing, at which its
two stretches are 2 SIZE H apart. The bent loop has M = 1 and is seen from a side from which it does not cross
itself: from there it is a narrow ring bent like a saddle. The loop close to a figure of eight has M = 13, for
which its two lobes lie flat and the curve leaves their plane only near the crossing; that lets the writhe come
near 1 while the two stretches stay more than a band's width apart. On each curve the field is
v = cos(psi) a + sin(psi) b in the frame (a, b) that ``geometry.transport_frames`` carries along it, with
psi = k phi + psi0: the script searches the whole numbers k from -3 to 3 for the one that gives linking number 1.

The shapes, their sizes and places, the angles psi0, the width of the band and the thickness of the tubes are
chosen for illustration, the angles so that the camera, which looks down on the models, sees most of each blue
curve. No shape is computed from F_C and no number is read from a result. The numbers lettered under each band
are computed by this script from the shape drawn above them, the writhe and the twist separately, and rounded to
two decimals. The figure shows three framed curves that share a linking number and differ in writhe and twist, as
the identity allows: it says nothing of energy, and it does not say that one of the three shapes becomes another.

Sources: the identity Lk = Wr + Tw is that of Calugareanu (doi:10.21136/CMJ.1961.100486), White
(doi:10.2307/2373348) and Fuller (doi:10.1073/pnas.68.4.815), the entries Calugareanu1961, White1969 and Fuller1971
of the paper, as Section 2 cites it.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig05_twist_and_writhe.jpg``, ``.blend`` and ``.json``; the record holds, for each curve,
its writhe, its twist and their sum, the linking number of the framed curve, the Gauss linking integral of its two
tubes as drawn, the whole number k found and the angle psi0, the three numbers as lettered, the least distance
between its stretches, how often the camera sees it cross itself and the share of it that the camera sees; and
the width of the band and the distance that keeps stretches clear of each other.

Guards (each stops the script and nothing is written): those of ``figures/studio.py``, and
* the first curve is a round flat ring and its writhe is less than FLAT in modulus (``require_ring``);
* exactly one whole number k from -3 to 3 gives linking number 1 (``winding``);
* each field has modulus one (``framed_curves``) and is normal to its curve (``geometry.require_normal``), and the
  linking number of each framed curve, counted in the sense of the frame, is 1 (``geometry.require_linking``);
* the writhe and the twist of each framed curve, computed separately, add up to 1 to within SUM, and the two
  numbers lettered under each curve, in hundredths, add up to exactly 100 (``shares``);
* from left to right the lettered writhe grows and the lettered twist falls, the writhe of the middle loop lies
  in MIDDLE and that of the right-hand loop above MOST (``require_order``);
* each curve stays clear of itself: points more than the part FAR of its length apart along it are further apart
  in space than the band's width and two diameters of the blue tube together (``require_clear``);
* no band is folded: the curve pushed along the field runs the same way as the curve, nowhere slower than FOLD
  times as fast, and points of the band on stretches far apart along the curve stay further apart than two blue
  tubes are thick (``require_band_unfolded``);
* the Gauss linking integral of the two edges of each band as drawn, the centre lines of the blue tube and of the
  orange tube a whole band's width from it, taken in place of the small push-off that ``geometry.linking_number``
  uses, is 1 to within LINKED in the frame's sense, and those two centre lines stay further apart than the radii
  of the two tubes together, so that the tubes do not touch (``require_edges_linked``);
* each tube, as built, runs along the curve it stands for, and each band, as built, is the strip between its two
  tubes (``require_tube`` and ``require_band``, measured on the meshes);
* no mesh reaches the floor, and neighbouring models stay clear of each other (``require_placed``);
* as the camera sees them, the flat ring and the bent loop do not cross themselves, and the loop close to a figure
  of eight crosses itself once, in the sense in which the writhe is counted as positive
  (``require_crossings_seen``);
* the camera sees more than the share SEEN of each blue curve (``require_in_view``).

How it is run: ``python figures/fig05_twist_and_writhe.py`` from the repository's root; with
``FILAMENT_RENDER=draft`` it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import numpy as np

import common
import geometry
import studio

POINTS = 720                 # points of each curve
WIDTH = 0.30                 # the width of the band: how far a curve is pushed along its unit field
TUBE, EDGE = 0.046, 0.034    # the radii of the blue tube on a curve and of the orange tube on the pushed curve
SIDES = 24                   # the sides of a tube's cross-section
THICKNESS = 0.012            # the thickness of the band
FRONT, BACK = "#46679e", "#e4b68c"   # the two faces of the band, as in Figure 4: deep blue towards T x v, sand-coloured
                                     # away from it, told apart by their lightness as well as by their colour
RADIUS = 1.0                 # the radius of the flat ring
# The three curves from left to right. A coiled loop is SIZE (-s A sin 2 phi, sin phi, H cos^M phi), rolled about
# its long axis and then turned about the vertical, in degrees; start is psi0 in degrees (psi = k phi + psi0), and
# seen is how often the picture is to show the curve crossing itself.
LOOPS = (dict(name="flat ring", start=180.0, seen=0),
         dict(name="loop bent out of its plane", a=0.5, h=0.37, m=1, size=1.35, roll=65.0, turn=52.0, start=147.0,
              seen=0),
         dict(name="loop close to a figure of eight", a=0.5, h=0.22, m=13, size=1.40, roll=0.0, turn=45.0,
              start=90.0, seen=1))
SEARCHED = range(-3, 4)      # the whole numbers k among which the one that gives linking number 1 is looked for
FAR = 1 / 8                  # two points are far apart along a curve when this part of its length lies between them
CLEAR = WIDTH + 2 * (2 * TUBE)       # what must lie between two stretches: the band's width and two tube diameters
FOLD = 0.4                   # the pushed curve may nowhere run slower than this times the speed of the curve
LINKED, SUM, FLAT = 0.02, 0.01, 0.005        # how far a linking integral may lie from 1, Wr + Tw from 1, and the
                                             # flat ring's writhe from 0
MIDDLE, MOST = (0.4, 0.6), 0.8       # where the writhe of the middle loop must lie, and what that of the right-hand
                                     # loop must exceed, for the words "about half" and "almost untwisted"
TOLERANCE, MESH = 1e-9, 1e-5         # for what is computed, and for what is measured on a mesh (single precision)
SAMPLED, NEAR, SEEN = 4, 4.0, 0.8    # every SAMPLED-th point of a blue curve is looked for from the camera; it is
                                     # seen when its own tube is met within NEAR tube radii of it; and the share of
                                     # those points that must be seen
GAP = 0.45                   # the free space between neighbouring models, along the row
FLOAT = 0.09                 # each model's lowest centre line stands this and the blue tube's radius above the floor
ELEVATION, LENS = 45.0, 200.0        # the camera: degrees above the floor, high enough for the ring and the figure
                                     # of eight, which lie flat, to be seen open; and a long lens, so that the three
                                     # models are seen from nearly the same direction
ROOM = (0.0, 0.0, 0.23, 0.02)        # the parts of the picture kept free at its left, right, bottom and top
LINES = (0.150, 0.062)       # the baselines of the two lines of lettering under each model, as fractions of the height


def rotated(points: np.ndarray, axis, degrees: float) -> np.ndarray:
    """Points turned about an axis through the origin by an angle in degrees (Rodrigues' formula)."""
    k = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    angle = np.radians(degrees)
    return (points * np.cos(angle) + np.cross(k, points) * np.sin(angle)
            + np.outer(points @ k, k) * (1 - np.cos(angle)))


def coiled(a: float, h: float, m: int, size: float) -> np.ndarray:
    """The curve size (-s a sin 2 phi, sin phi, h cos^m phi), s being the sense of the frame of ``geometry``.

    Seen along its third axis it is a figure of eight whose two stretches are 2 size h apart where they cross. The
    sign of the first coordinate is the one for which ``geometry.writhe`` counts the writhe as positive.
    """
    phi = geometry.angles(POINTS)
    return size * np.stack([-geometry.hand() * a * np.sin(2 * phi), np.sin(phi), h * np.cos(phi) ** m], axis=1)


def shape(loop: dict) -> np.ndarray:
    """The curve of one entry of LOOPS, about the origin: the flat ring, or a coiled loop rolled and turned."""
    if "a" not in loop:
        return geometry.circle(RADIUS, POINTS)
    curve = coiled(loop["a"], loop["h"], loop["m"], loop["size"])
    return rotated(rotated(curve, (0.0, 1.0, 0.0), loop["roll"]), (0.0, 0.0, 1.0), loop["turn"])


def framing(curve: np.ndarray, k: int, start: float) -> np.ndarray:
    """The unit normal field cos(psi) a + sin(psi) b in the carried frame (a, b), with psi = k phi + start degrees."""
    _, a, b = geometry.transport_frames(curve)
    psi = k * geometry.angles(len(curve)) + np.radians(start)
    return np.cos(psi)[:, None] * a + np.sin(psi)[:, None] * b


def winding(curve: np.ndarray) -> int:
    """The whole number k of SEARCHED for which the field psi = k phi has linking number 1 with the curve.

    The linking number does not depend on the angle psi0, so the search is made with psi0 = 0. Stops unless
    exactly one k gives linking number 1.
    """
    found = [k for k in SEARCHED if abs(geometry.linking_number(curve, framing(curve, k, 0.0)) - 1) <= LINKED]
    if len(found) != 1:
        raise common.FigureError(f"one whole number k from {SEARCHED[0]} to {SEARCHED[-1]} is to give linking number "
                                 f"1, and {len(found)} do")
    return found[0]


def require_ring(curve: np.ndarray) -> float:
    """Stop unless the curve is a round flat ring whose writhe is less than FLAT in modulus; returns the writhe."""
    centre = curve.mean(axis=0)
    flat = float(np.abs(curve[:, 2] - centre[2]).max())
    out = float(np.abs(np.linalg.norm(curve - centre, axis=1) - RADIUS).max())
    if flat > TOLERANCE or out > TOLERANCE:
        raise common.FigureError(f"the first curve is said to be a round flat ring: it leaves its plane by "
                                 f"{flat:.2e} and its circle by {out:.2e}")
    writhe = geometry.writhe(curve)
    if not abs(writhe) < FLAT:
        raise common.FigureError(f"the writhe of the flat ring is said to be zero, and it is {writhe:.4f}")
    return writhe


def arcs(curve: np.ndarray) -> tuple[np.ndarray, float]:
    """The distance of each point from the first along a closed curve, and the curve's length."""
    _, speed = geometry.tangent(curve)
    step = speed * 2 * np.pi / len(curve)
    return np.concatenate([[0.0], np.cumsum((step[:-1] + step[1:]) / 2)]), float(step.sum())


def far_apart(arc: np.ndarray, length: float) -> np.ndarray:
    """For each pair of points of a curve, whether more than the part FAR of its length lies between them along it."""
    along = np.abs(arc[:, None] - arc[None, :])
    return np.minimum(along, length - along) > FAR * length


def require_clear(curve: np.ndarray, name: str) -> float:
    """Stop unless stretches of the curve that are far apart along it are more than CLEAR apart in space.

    Returns the least distance between two points of the curve that have more than the part FAR of its length
    between them.
    """
    arc, length = arcs(curve)
    gap = np.linalg.norm(curve[:, None, :] - curve[None, :, :], axis=2)
    least = float(gap[far_apart(arc, length)].min())
    if not least > CLEAR:
        raise common.FigureError(f"the {name} is to stay clear of itself by more than {CLEAR:.3f} (the band's width "
                                 f"and two tube diameters), and two of its stretches come within {least:.3f}")
    return least


def require_band_unfolded(curve: np.ndarray, field: np.ndarray, name: str) -> None:
    """Stop if the band from the curve to the pushed curve is folded or passes through itself.

    Along the tangent, the pushed curve gamma + WIDTH v moves (1 - WIDTH K . v) times as fast as the curve, K being
    the curvature vector: where that factor falls to zero the band is creased. It must stay above FOLD. Points of
    the band on rungs that are far apart along the curve must also stay further apart than two blue tubes are
    thick, so that no part of the model passes through another.
    """
    factor = float((1 - WIDTH * (geometry.curvature(curve) * field).sum(1)).min())
    if not factor > FOLD:
        raise common.FigureError(f"the band of the {name} is creased: the pushed curve runs {factor:.2f} times as "
                                 f"fast as the curve somewhere, and {FOLD} is the least allowed")
    arc, length = arcs(curve)
    chosen = np.arange(0, len(curve), 3)
    across = np.linspace(0.0, 1.0, 5)
    rungs = np.concatenate([curve[chosen] + part * WIDTH * field[chosen] for part in across])
    apart = np.tile(far_apart(arc[chosen], length), (len(across), len(across)))
    least = float(np.linalg.norm(rungs[:, None, :] - rungs[None, :, :], axis=2)[apart].min())
    if not least > 2 * (2 * TUBE):
        raise common.FigureError(f"the band of the {name} comes within {least:.3f} of itself")


def require_edges_linked(curve: np.ndarray, pushoff: np.ndarray, name: str) -> float:
    """Stop unless the two edges of a band as drawn are linked once and do not touch; returns their linking integral.

    The Gauss linking integral is taken between the centre lines of the two tubes, the curve and the curve pushed
    the whole width of the band, and is counted in the frame's sense. The whole width stands in place of the small
    push-off of ``geometry.linking_number``, so that the linking number is checked a second time, on what is drawn.
    The tubes do not touch when their centre lines stay further apart than their two radii together.
    """
    gap = float(np.linalg.norm(pushoff[:, None, :] - curve[None, :, :], axis=2).min())
    if not gap > TUBE + EDGE:
        raise common.FigureError(f"the two tubes of the {name} touch: their centre lines come within {gap:.3f}")
    value = geometry.hand() * geometry.gauss_linking(curve, pushoff)
    if not abs(value - 1) <= LINKED:
        raise common.FigureError(f"the two edges of the band of the {name} are said to be linked once, and their "
                                 f"Gauss linking integral as drawn is {value:.4f}")
    return value


def shares(writhe: float, twist: float, name: str) -> tuple[int, int]:
    """The writhe and the twist of a framed curve in hundredths, as they are lettered, after two checks.

    Stops unless the two numbers, which are computed separately, add up to 1 to within SUM, and unless their
    roundings to two decimals add up to exactly 1.00.
    """
    if not abs(writhe + twist - 1) < SUM:
        raise common.FigureError(f"the writhe and the twist of the {name} are to add up to 1: they are "
                                 f"{writhe:.4f} and {twist:.4f}")
    hundredths = int(round(100 * writhe)), int(round(100 * twist))
    if sum(hundredths) != 100:
        raise common.FigureError(f"the numbers lettered under the {name} are to add up to 1.00: {writhe:.4f} and "
                                 f"{twist:.4f} round to {hundredths[0] / 100:.2f} and {hundredths[1] / 100:.2f}")
    return hundredths


def require_order(lettered: list[tuple[int, int]]) -> None:
    """Stop unless the lettered numbers tell what the figure is said to show.

    From left to right the writhe must grow and the twist fall; the writhe of the middle loop must lie in MIDDLE
    and that of the right-hand loop above MOST.
    """
    writhes, twists = [pair[0] / 100 for pair in lettered], [pair[1] / 100 for pair in lettered]
    if not (writhes[0] < writhes[1] < writhes[2] and twists[0] > twists[1] > twists[2]):
        raise common.FigureError(f"from left to right the writhe is to grow and the twist to fall: they are "
                                 f"{writhes} and {twists}")
    if not (MIDDLE[0] < writhes[1] < MIDDLE[1] and writhes[2] > MOST):
        raise common.FigureError(f"the middle loop is to have a writhe near one half and the right-hand loop one near "
                                 f"1: they are {writhes[1]:.2f} and {writhes[2]:.2f}")


def points_of(made) -> np.ndarray:
    """The points of a mesh that the stage has built, as an (N, 3) array."""
    return np.array([vertex.co[:] for vertex in made.data.vertices], dtype=float)


def require_tube(made, line: np.ndarray, radius: float, what: str) -> None:
    """Stop unless a tube the stage has built runs along the given curve.

    The mesh must have one ring of SIDES points for each point of the curve, in the curve's order, and each point
    of a ring must lie the tube's radius from its point of the curve.
    """
    points = points_of(made)
    if len(points) != SIDES * len(line):
        raise common.FigureError(f"the tube built for {what} has not one ring of {SIDES} points for each of its points")
    off = np.abs(np.linalg.norm(points.reshape(len(line), SIDES, 3) - line[:, None, :], axis=2) - radius).max()
    if off > MESH:
        raise common.FigureError(f"the tube built for {what} does not run along it at the radius {radius}")


def require_band(made, curve: np.ndarray, pushoff: np.ndarray, name: str) -> None:
    """Stop unless the band the stage has built is the strip between the two curves given.

    Every point of its mesh must lie within half the band's thickness of a rung, the straight line from a point of
    the first curve to the same point of the second, and both ends of every rung must be reached by the mesh.
    """
    points, rung, reach = points_of(made), pushoff - curve, 0.5 * THICKNESS + MESH
    off = np.empty(len(points))
    for first in range(0, len(points), 2048):
        relative = points[first:first + 2048, None, :] - curve[None, :, :]
        along = np.clip((relative * rung).sum(2) / (rung ** 2).sum(1), 0.0, 1.0)
        off[first:first + 2048] = np.linalg.norm(relative - along[:, :, None] * rung, axis=2).min(axis=1)
    met = np.array([np.linalg.norm(points - end, axis=1).min() for end in np.concatenate([curve, pushoff])])
    if off.max() > reach or met.max() > reach:
        raise common.FigureError(f"the band built for the {name} is not the strip from the curve to the curve pushed "
                                 "along the field")


def require_placed(models: list[list]) -> None:
    """Stop if a mesh of a model reaches the floor z = 0, or two neighbouring models do not stay clear of each other."""
    clouds = [np.concatenate([points_of(made) for made in parts]) for parts in models]
    lowest = min(float(cloud[:, 2].min()) for cloud in clouds)
    if not lowest > 0.0:
        raise common.FigureError(f"a model reaches the floor: its lowest point is at the height {lowest:.3f}")
    for left, right in zip(clouds[:-1], clouds[1:]):
        if not float(right[:, 0].min()) > float(left[:, 0].max()):
            raise common.FigureError("two neighbouring models are not clear of each other")


def turn(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """The sense in which a vector of the picture is turned to reach another: positive when anticlockwise."""
    return first[..., 0] * second[..., 1] - first[..., 1] * second[..., 0]


def crossings_seen(stage: studio.Stage, curve: np.ndarray) -> tuple[int, int]:
    """How often a closed curve crosses itself in the picture, and the sum of the signs of those crossings.

    The curve is taken as the camera sees it, a closed chain of straight pieces; two pieces that are not
    neighbours cross where each begins and ends on different sides of the other. At a crossing the piece nearer the
    camera passes over the other, and the crossing counts +1 if the upper piece's direction is turned
    anticlockwise, by less than half a turn, to reach the lower piece's, and -1 otherwise: the usual right-handed
    sign. The sum is returned in the frame's sense, as ``geometry.writhe`` counts.
    """
    eye = np.array(stage.scene.camera.location[:], dtype=float)
    flat = np.array([stage.project(point) for point in curve])
    far = np.linalg.norm(curve - eye, axis=1)
    step, deeper = np.roll(flat, -1, axis=0) - flat, np.roll(far, -1) - far
    a, b, da, db = flat[:, None, :], flat[None, :, :], step[:, None, :], step[None, :, :]
    a_start, a_end = turn(db, a - b), turn(db, a + da - b)
    b_start, b_end = turn(da, b - a), turn(da, b + db - a)
    index = np.arange(len(flat))
    between = np.abs(index[:, None] - index[None, :])
    apart = (np.minimum(between, len(flat) - between) > 1) & (index[:, None] < index[None, :])
    i, j = np.nonzero(((a_start > 0) != (a_end > 0)) & ((b_start > 0) != (b_end > 0)) & apart)
    far_i = far[i] + a_start[i, j] / (a_start[i, j] - a_end[i, j]) * deeper[i]
    far_j = far[j] + b_start[i, j] / (b_start[i, j] - b_end[i, j]) * deeper[j]
    signs = np.sign(turn(da, db)[i, j]) * np.where(far_i < far_j, 1.0, -1.0)
    return len(i), geometry.hand() * int(round(float(signs.sum())))


def require_crossings_seen(stage: studio.Stage, curve: np.ndarray, expected: int, name: str) -> int:
    """Stop unless the camera sees the curve cross itself as often as the figure is said to show; returns the count.

    Each crossing seen must also count +1 in the frame's sense, the sense in which the writhe of the curves drawn
    is positive.
    """
    number, total = crossings_seen(stage, curve)
    if number != expected or total != expected:
        raise common.FigureError(f"the picture is to show the {name} crossing itself {expected} times, each time in "
                                 f"the sense that counts +1: the number of crossings it shows is {number}, and "
                                 f"their signs add up to {total}")
    return number


def require_in_view(stage: studio.Stage, made, curve: np.ndarray, name: str) -> float:
    """Stop unless the camera sees more than the share SEEN of a blue curve; returns the share it sees.

    Every SAMPLED-th point of the curve is looked for from the camera. It is seen when the first thing met on the
    way to it is its own tube, within NEAR tube radii of the point, so that a stretch hidden behind another
    stretch of the same tube does not count as seen.
    """
    eye = np.array(stage.scene.camera.location[:], dtype=float)
    layer, chosen, seen = stage.scene.view_layers[0].depsgraph, curve[::SAMPLED], 0
    for point in chosen:
        aim = (point - eye) / np.linalg.norm(point - eye)
        hit, where, _, _, met, _ = stage.scene.ray_cast(layer, tuple(eye), tuple(aim))
        seen += bool(hit and met.name == made.name and np.linalg.norm(np.array(where[:]) - point) < NEAR * TUBE)
    share = seen / len(chosen)
    if not share > SEEN:
        raise common.FigureError(f"the camera is to see more than {SEEN} of the {name}, and it sees {share:.2f} of it")
    return share


def two_places(hundredths: int) -> str:
    """A number of hundredths as it is lettered, with two decimals."""
    return f"{hundredths / 100:.2f}"


def framed_curves() -> list[dict]:
    """The three framed curves about the origin, each with what the figure says of it computed and checked.

    For each entry of LOOPS: the curve, the whole number k found, the unit normal field, the curve pushed along it,
    the writhe, the twist, the linking number, the Gauss linking integral of the two edges as drawn, the least
    distance between stretches and the two numbers lettered, in hundredths.
    """
    framed = []
    for loop in LOOPS:
        name, curve = loop["name"], shape(loop)
        k = winding(curve)
        field = framing(curve, k, loop["start"])
        if np.abs(np.linalg.norm(field, axis=1) - 1.0).max() > TOLERANCE:
            raise common.FigureError(f"the field drawn on the {name} is said to have modulus one, and it has not")
        geometry.require_normal(curve, field)
        linking = geometry.require_linking(curve, field, 1)
        writhe = require_ring(curve) if "a" not in loop else geometry.writhe(curve)
        twist = geometry.twist(curve, field)
        pushoff = curve + WIDTH * field
        framed.append(dict(loop, curve=curve, field=field, pushoff=pushoff, k=k, linking=linking, writhe=writhe,
                           twist=twist, lettered=shares(writhe, twist, name), clear=require_clear(curve, name),
                           edges=require_edges_linked(curve, pushoff, name)))
        require_band_unfolded(curve, field, name)
    require_order([one["lettered"] for one in framed])
    return framed


def placed(framed: list[dict]) -> float:
    """Move the framed curves into a row along x, each floating above the floor; returns half the row's width.

    Each model is shifted so that the lowest of its two centre lines stands FLOAT and the blue tube's radius above
    the floor, so that its lowest tube clears the floor by FLOAT or a little more, and so that at least GAP lies
    between it and its neighbour; and from front to back so that the three models stand at one height in the
    picture: the camera looks along y from ELEVATION degrees above the floor, so that a point's height in the
    picture is y sin(ELEVATION) + z cos(ELEVATION), and the middle of that height is made the same for each model.
    The row is centred on the origin.
    """
    edge, lift = 0.0, np.radians(ELEVATION)
    for one in framed:
        both = np.concatenate([one["curve"], one["pushoff"]])
        low, high = both.min(axis=0), both.max(axis=0)
        raised = both[:, 1] * np.sin(lift) + (both[:, 2] + FLOAT + TUBE - low[2]) * np.cos(lift)
        shift = np.array([edge + TUBE - low[0], -0.5 * (raised.min() + raised.max()) / np.sin(lift),
                          FLOAT + TUBE - low[2]])
        one["curve"], one["pushoff"] = one["curve"] + shift, one["pushoff"] + shift
        edge += high[0] - low[0] + 2 * TUBE + GAP
    width = edge - GAP
    for one in framed:
        for key in ("curve", "pushoff"):
            one[key] = one[key] - np.array([0.5 * width, 0.0, 0.0])
        both = np.concatenate([one["curve"], one["pushoff"]])
        one["middle"] = 0.5 * (both.min(axis=0) + both.max(axis=0))
    return 0.5 * width


def main() -> None:
    """Build the three bands, check what the figure says of them, photograph them and letter them."""
    framed = framed_curves()
    stage = studio.Stage(__file__, extent=placed(framed), aspect=2.6)
    blue, orange = stage.enamel(common.BLUE), stage.enamel(common.ORANGE)
    front, back = stage.material("satin", FRONT), stage.material("satin", BACK)
    models, seen = [], []
    for one in framed:
        name, curve, pushoff = one["name"], one["curve"], one["pushoff"]
        band = stage.ribbon(curve, one["field"], WIDTH, front, back, thickness=THICKNESS, name=f"Band of the {name}")
        gamma = stage.tube(curve, TUBE, blue, sides=SIDES, name=f"Curve gamma: the {name}")
        along = stage.tube(pushoff, EDGE, orange, sides=SIDES, name=f"Curve pushed along v: the {name}")
        require_tube(gamma, curve, TUBE, f"the {name}")
        require_tube(along, pushoff, EDGE, f"the {name} pushed along its field")
        require_band(band, curve, pushoff, name)
        models.append([band, gamma, along])
        seen += [points_of(gamma), points_of(along)]
    require_placed(models)

    stage.camera(azimuth=0, elevation=ELEVATION, fit=np.concatenate(seen), lens=LENS, margin=1.04, room=ROOM)
    for one, (_, gamma, _) in zip(framed, models):
        name, (writhe, twist) = one["name"], one["lettered"]
        crossed = require_crossings_seen(stage, one["curve"], one["seen"], name)
        share = require_in_view(stage, gamma, one["curve"], name)
        stage.computed[name] = {
            "writhe Wr": round(one["writhe"], 6) + 0.0, "twist Tw": round(one["twist"], 6) + 0.0,
            "Wr + Tw": round(one["writhe"] + one["twist"], 6) + 0.0,
            "linking number of the framed curve": round(one["linking"], 6) + 0.0,
            "Gauss linking integral of the two tubes as drawn": round(one["edges"], 6) + 0.0,
            "k found (psi = k phi + psi0)": one["k"], "psi0 in degrees": one["start"],
            "lettered": f"Lk = {int(round(one['linking']))}, Wr = {two_places(writhe)}, Tw = {two_places(twist)}",
            "least distance between stretches far apart along the curve": round(one["clear"], 4),
            "crossings of the curve with itself in the picture": crossed,
            "share of the curve that the camera sees": round(share, 3)}
        x = stage.project(one["middle"])[0]
        stage.label(rf"$Lk = {int(round(one['linking']))}$", (x, LINES[0]), va="baseline")
        stage.label(rf"$Wr = {two_places(writhe)},\ Tw = {two_places(twist)}$", (x, LINES[1]), va="baseline")
    stage.computed["width of the band"] = WIDTH
    stage.computed["distance that keeps stretches clear"] = round(CLEAR, 4)
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
