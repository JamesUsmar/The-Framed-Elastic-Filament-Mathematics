"""Figure 18: equal rods cut level, whose tops all touch one another: at most three in a plane (Section 5, Remark 5.2).

What it is for: a rendered model of one sentence of Remark 5.2: if caging is stipulated to force a common normal
cross-section meeting all N strands in pairwise tangent discs of equal radius, then N <= 3 follows, because at most
three points in a plane are pairwise equidistant. Three bundles of short, straight, upright rods stand side by side,
each on a round steel plate, with N = 2, 3 and 4 rods. Every rod is a round cylinder of the same radius a and the same
height, in blue, orange, green and purple, the order in which the rendered figures colour the strands of one cage,
and all of them are cut level at one height. The plane of their tops is therefore a cross-section normal to every rod,
common to all of them, and it meets each rod in a disc of radius a: the tops are the discs of the remark. In each
bundle the centres of the rods stand at the corners of a regular N-gon of side 2a. For N = 2 the two rods touch. For
N = 3 the centres are the corners of an equilateral triangle and each rod touches the other two. For N = 4 they are
the corners of a square: neighbours touch, and the two rods across each diagonal, whose centres are 2 sqrt(2) a
apart, do not. A dark dot marks the centre of each top, thin dark lines on the tops join the centres of rods that
touch (a segment, a triangle and the four sides of the square), and a thin double arrow, white edged in dark and
drawn over the picture, spans the gap across one diagonal of the square from the edge of one top to the edge of the
other; the words "these two do not touch" point to it. They describe the square as drawn and no more: the rods
across a diagonal could be brought together by pressing the square into a rhombus, which would part the other two,
so the figure says only that not all four can touch at once.

The rule that all the strands touch pairwise in one cross-section is the stipulation of the remark, added from
outside: the figure does not say that F_C, or anything else in the paper, selects three strands, and it says nothing
of charges or fractions. The general fact behind it is checked by the script, not only drawn: four points pairwise
at one distance d have a Cayley-Menger determinant 288 V^2 = 4 d^6 > 0, so they span a tetrahedron of positive
volume and cannot lie in a plane.

What is to scale: the distances between the centres of the rods, in units of their radius a: 2a between rods that
touch and 2 sqrt(2) a across a diagonal of the square, so that the gap marked is drawn as it is. The radius, the
height of the rods, the plates, the dots and lines, the turn of each bundle on its plate (the blue rod at the front
left, or at the left for N = 2), the diagonal marked and the spacing of the bundles are chosen for illustration.

Sources: none is drawn on. The remark cites no work for the fact it uses, and the script does not rely on a formula
taken on trust: it checks the Cayley-Menger determinant against the volume of a regular tetrahedron computed from
its corners.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig18_tangent_discs.jpg``, ``.blend`` and ``.json``; the record holds, for each bundle, the
distance between the centres of every pair of rods and the least distance between their meshes as built, in units of
a, the pairs that touch and the words lettered; for the square, the two rods across the marked diagonal, the gap
between their tops in units of a and the words lettered there; the Cayley-Menger determinant of four points pairwise
at distance d and 288 V^2 for the regular tetrahedron of edge d built from its corners, both in units of d^6, and the
Cayley-Menger determinant of the four centres drawn, in units of a^6; and the radius a, the height of the rods in
units of a, the least clear distance between two plates and the height of the camera above the plane of the tops.

Guards (each stops the script and nothing is written): those of ``figures/studio.py``, and
* for N = 2 and N = 3 every pair of centres is 2a apart, to 1e-12: the rods' tops are pairwise tangent discs
  (``require_pairwise_tangent``);
* for N = 4, as drawn, the four pairs of neighbours are 2a apart and the two pairs across the diagonals are
  2 sqrt(2) a apart, farther than 2a (``require_square``);
* the general fact: the Cayley-Menger determinant of four points with all six distances equal to d is positive, and
  equals both 4 d^6 and 288 V^2 for the regular tetrahedron of edge d built from its corners, so that such points
  span a tetrahedron of positive volume; while the four centres drawn for N = 4, which lie in one plane, give zero
  (``require_no_four_in_a_plane``);
* every rod, as built, is an upright round cylinder of radius a about its centre, standing in its plate, with its
  top in the common plane; the meshes of rods said to touch meet, the meshes of the rods across a diagonal of the
  square stay the gap apart, and no rod's mesh passes into another rod (``require_rods``);
* each dark line lies on the plane of the tops and joins the centres of two rods that touch, every pair that touches
  has one, and a dot is wide and thick enough to cover the ends of the lines and smaller than a top
  (``require_marks``); each dot, as built, stands on the centre of its top (``require_dots``);
* the double arrow runs along the marked diagonal, in the plane of the tops, from the edge of one top to the edge of
  the other, and the gap it spans, 2 sqrt(2) a - 2a, is positive (``require_gap``);
* the words lettered under each bundle give the number of its rods, and add "not all can touch" just where the
  bundle has four rods or more, some pair of them does not touch and the general fact above holds
  (``require_words``); the words at the gap name two rods that do not touch (``require_named_apart``);
* the plates stand on the floor clear of each other, each bundle on its own plate (``require_placed``), and the camera
  looks down on the plane of the tops, above which nothing but the dots and lines rises, so that every top is seen
  whole (``require_seen_from_above``).

How it is run: ``python figures/fig18_tangent_discs.py`` from the repository's root; with ``FILAMENT_RENDER=draft``
it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import numpy as np
from matplotlib import patheffects

import common
import geometry
import studio

BUNDLES = (2, 3, 4)          # the number N of rods of each bundle, from left to right
A = 0.30                     # a, the radius of every rod: the radius of the equal discs in the plane of the tops
TALL = 0.72                  # the height of every rod above its plate
SIDES = 96                   # the sides of a rod's cross-section: a corner in every direction a whole number of
                             # 30 degrees from the front, which is where its neighbours touch it, so that the meshes
                             # of rods that touch meet exactly
COLOURS = (common.BLUE, common.ORANGE, studio.GREEN, studio.PURPLE)   # the rods' colours, in the order of j
NAMES = ("blue", "orange", "green", "purple")                         # the same colours in words, for the record
PLATE = (0.80, 0.075)        # the round steel plate under each bundle: its radius and its thickness
SEAT = 0.004                 # how far each rod is set into its plate
ROUGH = 0.62                 # the roughness of the plates' steel, soft enough not to mirror the studio
LINE = 0.011                 # the radius of the dark lines that join the centres of rods that touch
LIFT = 0.3 * LINE            # the height of a line's centre above the plane of the tops: it lies on the tops
DOT = (0.036, 0.020)         # the dark dot on the centre of each top: its radius and its thickness
MARK = common.INK            # the colour of the dots and the lines, and of the edge of the double arrow
MARKED = (1, 3)              # the two rods of the square whose diagonal gap is marked, by j: orange and purple
PITCH = 1.86                 # the distance between the axes of neighbouring bundles
AZIMUTH, ELEVATION, LENS = 0.0, 55.0, 170.0      # the camera: degrees round the model and above it, and its lens
ROOM = (0.0, 0.0, 0.12, 0.11)        # the parts of the picture kept free at its left, right, bottom and top
MARGIN = 1.04                # the camera's margin about the model
WORDS_Y = 0.045              # the baseline of the lettering under the bundles, as a fraction of the picture's height
GAP_WORDS = (-0.045, 0.935)  # the middle of the words at the gap: across from the gap, and up the picture, as
                             # fractions of the picture's width and height; off to the left, so that the leader
                             # comes down across one top to the double arrow and not along the seam where two touch
TANGENT = 1e-12              # for distances between centres said to be equal
TOLERANCE = 1e-9             # for what else is computed, relative to its size
MESH = 1e-5                  # for what is measured on a mesh (single precision)


def phase(n: int) -> float:
    """The angle of the blue rod's centre about the axis of its bundle: the front left, or the left for N = 2."""
    return -np.pi / 2 - np.pi / n


def bundle(n: int, axis: np.ndarray) -> dict:
    """A bundle of N rods about an upright axis that meets the floor at the given point, before anything is built.

    The centres of the rods stand at the corners of a regular N-gon of side 2a about the axis, in the order of j,
    anticlockwise seen from above, at the distance a / sin(pi / N) from it. The pairs of rods that touch are those
    whose centres are 2a apart, and a dark line is to join the centres of each such pair on the plane of the tops.
    """
    axis = np.asarray(axis, dtype=float)
    reach = A / np.sin(np.pi / n)
    angle = phase(n) + geometry.angles(n)
    centres = axis[:2] + reach * np.stack([np.cos(angle), np.sin(angle)], axis=1)
    top = PLATE[1] + TALL
    made = {"n": n, "axis": axis, "centres": centres, "top": top}
    made["touching"] = [(j, k) for j in range(n) for k in range(j + 1, n)
                        if abs(distance(made, j, k) - 2 * A) <= TANGENT]
    made["lines"] = [(j, k, np.array([*centres[j], top + LIFT]), np.array([*centres[k], top + LIFT]))
                     for j, k in made["touching"]]
    return made


def distance(made: dict, j: int, k: int) -> float:
    """The distance between the centres of rods j and k of a bundle."""
    return float(np.linalg.norm(made["centres"][j] - made["centres"][k]))


def pairs(n: int) -> list[tuple[int, int]]:
    """Every pair (j, k) of rods of a bundle of N, with j < k."""
    return [(j, k) for j in range(n) for k in range(j + 1, n)]


def require_pairwise_tangent(made: dict) -> dict:
    """Stop unless every pair of centres of the bundle is 2a apart, to 1e-12; returns the distances in units of a."""
    found = {f"{NAMES[j]}-{NAMES[k]}": distance(made, j, k) for j, k in pairs(made["n"])}
    worst = max(abs(value - 2 * A) for value in found.values())
    if not worst <= TANGENT:
        raise common.FigureError(f"N = {made['n']}: the tops are said to be pairwise tangent discs of radius a, and a "
                                 f"pair of centres is {worst:.3e} from 2a apart")
    return {key: round(value / A, 12) + 0.0 for key, value in found.items()}


def require_square(made: dict) -> dict:
    """Stop unless, in the square as drawn, neighbours are 2a apart and the rods across a diagonal are farther apart.

    The pairs of neighbours, (j, j + 1) mod 4, must be 2a apart and the two pairs across the diagonals, (0, 2) and
    (1, 3), 2 sqrt(2) a apart, to 1e-12, which is more than 2a. Returns the distances in units of a.
    """
    side = [distance(made, j, (j + 1) % 4) for j in range(4)]
    diagonal = [distance(made, 0, 2), distance(made, 1, 3)]
    off = max(max(abs(value - 2 * A) for value in side), max(abs(value - 2 * np.sqrt(2) * A) for value in diagonal))
    if not (made["n"] == 4 and off <= TANGENT and min(diagonal) > 2 * A):
        raise common.FigureError(f"the four rods are said to stand in a square in which neighbours touch and the rods "
                                 f"across each diagonal do not: sides {side}, diagonals {diagonal}")
    found = {f"{NAMES[j]}-{NAMES[(j + 1) % 4]}": value for j, value in enumerate(side)}
    found.update({f"{NAMES[0]}-{NAMES[2]}": diagonal[0], f"{NAMES[1]}-{NAMES[3]}": diagonal[1]})
    return {key: round(value / A, 12) + 0.0 for key, value in found.items()}


def cayley_menger(points: np.ndarray | None = None, squared: np.ndarray | None = None) -> float:
    """The Cayley-Menger determinant of points, given as points or by the matrix of their squared distances.

    It is the determinant of the matrix of squared distances bordered by a row and a column of ones, with a zero in
    the corner. For four points it is 288 V^2, V being the volume of the tetrahedron they span, and so it is zero for
    four points that lie in one plane.
    """
    if squared is None:
        points = np.asarray(points, dtype=float)
        squared = ((points[:, None, :] - points[None, :, :]) ** 2).sum(axis=2)
    size = len(squared)
    matrix = np.ones((size + 1, size + 1))
    matrix[0, 0] = 0.0
    matrix[1:, 1:] = squared
    return float(np.linalg.det(matrix))


def require_no_four_in_a_plane(d: float, square: np.ndarray) -> dict:
    """Stop unless four points pairwise at one distance d must span a tetrahedron of positive volume.

    The Cayley-Menger determinant of four points with all six distances equal to d must be positive and equal to
    4 d^6. As a check of the determinant itself, the regular tetrahedron of edge d is built from its corners, every
    edge is measured, and 288 V^2, its volume V being a sixth of a triple product, must equal that determinant. The
    four centres drawn for N = 4, which lie in one plane, must give a determinant of zero, as points in a plane do.
    Returns the values, the first two in units of d^6 and the last in units of a^6.
    """
    equal = cayley_menger(squared=d * d * (np.ones((4, 4)) - np.eye(4)))
    corners = d / (2 * np.sqrt(2)) * np.array([[1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0],
                                               [-1.0, -1.0, 1.0]])
    edges = [float(np.linalg.norm(corners[j] - corners[k])) for j, k in pairs(4)]
    volume = abs(float(np.linalg.det(corners[1:] - corners[0]))) / 6
    flat = cayley_menger(points=square)
    if not (equal > 0 and abs(equal - 4 * d ** 6) <= TOLERANCE * 4 * d ** 6):
        raise common.FigureError(f"four points pairwise at the distance d should give a Cayley-Menger determinant of "
                                 f"4 d^6 > 0, and it is {equal / d ** 6:.12f} d^6")
    if not (max(abs(edge - d) for edge in edges) <= TOLERANCE * d
            and abs(288 * volume ** 2 - equal) <= TOLERANCE * equal):
        raise common.FigureError(f"the regular tetrahedron of edge d gives 288 V^2 = {288 * volume ** 2 / d ** 6:.12f} "
                                 f"d^6, not the Cayley-Menger determinant {equal / d ** 6:.12f} d^6")
    if not abs(flat) <= TOLERANCE * d ** 6:
        raise common.FigureError(f"the four centres drawn lie in a plane, and their Cayley-Menger determinant is "
                                 f"{flat / A ** 6:.3e} a^6, not zero")
    return {"Cayley-Menger determinant of four points pairwise at distance d, in units of d^6":
            round(equal / d ** 6, 9) + 0.0,
            "288 V^2 of the regular tetrahedron of edge d built from its corners, in units of d^6":
            round(288 * volume ** 2 / d ** 6, 9) + 0.0,
            "Cayley-Menger determinant of the four centres drawn for N = 4, in units of a^6":
            round(flat / A ** 6, 9) + 0.0}


def points_of(made) -> np.ndarray:
    """The points of a mesh that the stage has built, as an (N, 3) array."""
    return np.array([vertex.co[:] for vertex in made.data.vertices], dtype=float)


def require_rods(made: dict, rods: list) -> dict:
    """Stop unless the rods built are the rods of the bundle, meeting where they are said to touch and nowhere else.

    Every point of the mesh of rod j must be no farther than a from the upright line through its centre, the points
    of its side exactly a, and its points must lie between the depth to which it is set into the plate and the plane
    of the tops, reaching both. The meshes of two rods that touch must meet, to within MESH; those of two rods that do
    not must stay at least the gap between their discs apart; and no point of one rod may lie nearer than a to the
    upright line through the centre of another. Returns the least distance between the meshes of each pair, in units
    of a.
    """
    n, centres, top = made["n"], made["centres"], made["top"]
    clouds = [points_of(rod) for rod in rods]
    for j, cloud in enumerate(clouds):
        out = np.linalg.norm(cloud[:, :2] - centres[j], axis=1)
        side = out[out > 0.5 * A]
        low, high = float(cloud[:, 2].min()), float(cloud[:, 2].max())
        if not (len(rods) == n and out.max() <= A + MESH and np.abs(side - A).max() <= MESH
                and abs(low - (PLATE[1] - SEAT)) <= MESH and abs(high - top) <= MESH):
            raise common.FigureError(f"N = {n}: the {NAMES[j]} rod built is not an upright cylinder of radius a about "
                                     f"its centre from its plate to the plane of the tops")
    least = {}
    for j, k in pairs(n):
        meet = float(np.linalg.norm(clouds[j][:, None, :] - clouds[k][None, :, :], axis=2).min())
        into = min(float(np.linalg.norm(clouds[j][:, :2] - centres[k], axis=1).min()),
                   float(np.linalg.norm(clouds[k][:, :2] - centres[j], axis=1).min()))
        touching = (j, k) in made["touching"]
        apart = distance(made, j, k) - 2 * A
        if not (into >= A - MESH and (meet <= MESH if touching else meet >= apart - MESH)):
            raise common.FigureError(f"N = {n}: the {NAMES[j]} and {NAMES[k]} rods as built are said to "
                                     f"{'touch' if touching else 'stay apart'}, and the least distance between their "
                                     f"meshes is {meet:.2e}, with a point of one {into:.4f} from the other's axis")
        least[f"{NAMES[j]}-{NAMES[k]}"] = round(meet / A, 6) + 0.0
    return least


def require_marks(made: dict) -> None:
    """Stop unless each dark line joins the centres of two rods that touch, on the plane of the tops, and only those.

    Each line must run from the centre of one top to the centre of another, LIFT above the plane of the tops, and
    those two centres must be 2a apart; every pair of rods that touches must have its line. The dots, which stand on
    the centres of the tops by construction, must be smaller than a top, wider than a line and rise above it, so that
    each covers the ends of the lines that meet there.
    """
    n, centres, top = made["n"], made["centres"], made["top"]
    joined = set()
    for j, k, start, end in made["lines"]:
        off = max(float(np.abs(start[:2] - centres[j]).max()), float(np.abs(end[:2] - centres[k]).max()),
                  abs(start[2] - top - LIFT), abs(end[2] - top - LIFT))
        if not (off <= TANGENT and abs(distance(made, j, k) - 2 * A) <= TANGENT):
            raise common.FigureError(f"N = {n}: the line from the {NAMES[j]} top to the {NAMES[k]} top does not join "
                                     f"the centres of two rods that touch, on the plane of the tops")
        joined.add((j, k))
    touching = {(j, k) for j, k in pairs(n) if abs(distance(made, j, k) - 2 * A) <= TANGENT}
    if joined != touching:
        raise common.FigureError(f"N = {n}: the lines on the tops join the pairs {sorted(joined)}, and the pairs that "
                                 f"touch are {sorted(touching)}")
    if not (0 < DOT[0] < A and LINE < DOT[0] and LIFT + LINE < DOT[1]):
        raise common.FigureError("a dot on the centre of a top would not cover the ends of the lines that meet there, "
                                 "or would be as wide as the top")


def require_dots(made: dict, dots: list) -> None:
    """Stop unless each dot built stands on the centre of its top: centred there, of radius DOT[0], on the plane."""
    for j, dot in enumerate(dots):
        cloud = points_of(dot)
        out = np.linalg.norm(cloud[:, :2] - made["centres"][j], axis=1)
        if not (len(dots) == made["n"] and out.min() <= MESH and abs(out.max() - DOT[0]) <= MESH
                and abs(cloud[:, 2].min() - made["top"]) <= MESH
                and abs(cloud[:, 2].max() - made["top"] - DOT[1]) <= MESH):
            raise common.FigureError(f"N = {made['n']}: the dot on the {NAMES[j]} top does not stand on its centre")


def gap(made: dict) -> tuple[np.ndarray, np.ndarray]:
    """The two ends of the double arrow: on the edges of the marked rods' tops, on the line through their centres."""
    j, k = MARKED
    first, second = made["centres"][j], made["centres"][k]
    along = (second - first) / np.linalg.norm(second - first)
    return np.array([*(first + A * along), made["top"]]), np.array([*(second - A * along), made["top"]])


def require_gap(made: dict, start: np.ndarray, end: np.ndarray) -> float:
    """Stop unless the double arrow spans the gap between the marked tops, along their diagonal; returns the gap.

    Its ends must lie in the plane of the tops, each on the edge of one marked top (a from its centre), and on the
    straight line through the two centres, between them; its length must be the distance between the centres less
    2a, and more than the rounding of the distances, so that the two tops do not touch.
    """
    j, k = MARKED
    first, second = made["centres"][j], made["centres"][k]
    across = second - first
    sideways = [abs(float(across[0] * (point[1] - first[1]) - across[1] * (point[0] - first[0])))
                / float(np.linalg.norm(across)) for point in (start, end)]
    off = max(abs(float(np.linalg.norm(start[:2] - first)) - A), abs(float(np.linalg.norm(end[:2] - second)) - A),
              abs(start[2] - made["top"]), abs(end[2] - made["top"]), *sideways)
    length = float(np.linalg.norm(end - start))
    if not (off <= TANGENT and abs(length - (distance(made, j, k) - 2 * A)) <= TANGENT and length > TANGENT
            and (end[:2] - start[:2]) @ across > 0):
        raise common.FigureError(f"the double arrow does not span the gap between the {NAMES[j]} and {NAMES[k]} tops "
                                 f"along their diagonal (departure {off:.3e}, length {length:.6f})")
    return length


def require_words(made: dict, general: dict) -> str:
    """Stop unless the words under a bundle give its number of rods and say "not all can touch" just where that holds.

    The words are "$N = n$" with n the number of rods built. They add "not all can touch" only for a bundle of four
    rods or more, some pair of whose rods as drawn does not touch, and only while the general fact holds: four points
    pairwise at one distance have a positive Cayley-Menger determinant, so no four of the rods can have tops that
    touch pairwise in one plane. For N = 2 and N = 3 every pair must touch. Returns the words.
    """
    n = len(made["centres"])
    every = len(made["touching"]) == len(pairs(n))
    positive = general["Cayley-Menger determinant of four points pairwise at distance d, in units of d^6"] > 0
    if n != made["n"] or (n < 4 and not every) or (n >= 4 and (every or not positive)):
        raise common.FigureError(f"N = {n}: the words under the bundle would not say truly whether all its rods can "
                                 f"touch one another")
    return f"$N = {n}$" if n < 4 else f"$N = {n}$: not all can touch"


def require_named_apart(made: dict) -> str:
    """Stop unless the two rods named at the gap do not touch as drawn; returns the words lettered there.

    The words say "do not", of the square as drawn, and not "cannot": with every side of the square still touching,
    the two rods across one diagonal could be brought together, the other two then standing 2 sqrt(3) a apart.
    """
    j, k = MARKED
    if (j, k) in made["touching"] or not distance(made, j, k) > 2 * A:
        raise common.FigureError(f"the words at the gap say that the {NAMES[j]} and {NAMES[k]} rods do not touch, "
                                 f"and their centres are {distance(made, j, k) / A:.6f} a apart")
    return "these two do not touch"


def built(stage: studio.Stage, made: dict) -> tuple[dict, np.ndarray]:
    """Put a bundle on the stage: its plate, its rods, the dots on the centres of their tops and the lines between them.

    Returns the meshes built, by part, and the points the camera must show: the rims of the plate and of the tops.
    """
    n, axis, top = made["n"], made["axis"], made["top"]
    up = np.array([0.0, 0.0, 1.0])
    ink = stage.material("satin", MARK)
    parts = {"plate": stage.disc(axis + 0.5 * PLATE[1] * up, up, PLATE[0], stage.metal(roughness=ROUGH),
                                 thickness=PLATE[1], name=f"Plate, N = {n}")}
    parts["rods"] = [stage.cylinder([*centre, PLATE[1] - SEAT], [*centre, top], A, stage.enamel(colour),
                                    name=f"The {name} rod, N = {n}", sides=SIDES)
                     for centre, colour, name in zip(made["centres"], COLOURS, NAMES)]
    parts["dots"] = [stage.disc([*centre, top + 0.5 * DOT[1]], up, DOT[0], ink, thickness=DOT[1],
                                name=f"Dot on the centre of the {name} top, N = {n}", sides=48)
                     for centre, name in zip(made["centres"], NAMES)]
    parts["lines"] = [stage.tube(np.linspace(start, end, 8), LINE, ink, closed=False, sides=12,
                                 name=f"Line from the {NAMES[j]} top to the {NAMES[k]} top, N = {n}")
                      for j, k, start, end in made["lines"]]
    circle = np.stack([np.cos(geometry.angles(96)), np.sin(geometry.angles(96)), np.zeros(96)], axis=1)
    seen = [axis + PLATE[0] * circle + height * up for height in (0.0, PLATE[1])]
    seen += [np.array([*centre, top]) + A * circle for centre in made["centres"]]
    return parts, np.concatenate(seen)


def require_placed(bundles: list[dict], parts: list[dict]) -> float:
    """Stop unless the plates stand on the floor clear of each other, each bundle on its own plate; returns the gap.

    No mesh may reach below the floor, every rod must stand inside the rim of its plate, and the plates of
    neighbouring bundles must not meet. Returns the least clear distance between two plates.
    """
    lowest = min(float(points_of(mesh)[:, 2].min()) for meshes in parts for group in meshes.values()
                 for mesh in (group if isinstance(group, list) else [group]))
    inside = max(float(np.linalg.norm(made["centres"] - made["axis"][:2], axis=1).max()) + A for made in bundles)
    clear = min(float(np.linalg.norm(second["axis"] - first["axis"])) - 2 * PLATE[0]
                for first, second in zip(bundles[:-1], bundles[1:]))
    if not (lowest >= -MESH and inside < PLATE[0] and clear > 0):
        raise common.FigureError(f"the bundles are not placed as said: lowest point {lowest:.4f}, a rod reaching "
                                 f"{inside:.4f} from its axis on a plate of radius {PLATE[0]}, plates {clear:.4f} "
                                 f"apart")
    return clear


def require_seen_from_above(stage: studio.Stage, bundles: list[dict], parts: list[dict]) -> float:
    """Stop unless the camera looks down on the plane of the tops and nothing but the marks rises above that plane.

    Seen from above that plane, every point of it in front of the camera can be hidden only by something above it;
    the dots and lines are the only such things, so every top is seen whole but for them. Returns the height of the
    camera above the plane of the tops.
    """
    top = max(made["top"] for made in bundles)
    highest = max(float(points_of(mesh)[:, 2].max()) for meshes in parts for mesh in [meshes["plate"], *meshes["rods"]])
    above = float(stage.scene.camera.location.z) - top
    if not (above > 0 and highest <= top + MESH and all(abs(made["top"] - top) <= TANGENT for made in bundles)):
        raise common.FigureError(f"the tops are said to be seen from above, whole: the camera stands {above:.3f} above "
                                 f"their plane, and the plates and rods reach {highest - top:.2e} above it")
    return above


def double_arrow(stage: studio.Stage, start: np.ndarray, end: np.ndarray) -> None:
    """Ask the stage to draw, over the picture, a thin double arrow between two points of the scene."""

    def draw(ax, project) -> None:
        """Draw the double arrow between the places where the camera sees its two ends, white edged in dark."""
        ax.annotate("", xy=project(end), xytext=project(start), xycoords="data", textcoords="data",
                    arrowprops=dict(arrowstyle="<|-|>,head_length=0.45,head_width=0.2", color="white", lw=1.2,
                                    shrinkA=0.0, shrinkB=0.0, mutation_scale=8,
                                    path_effects=[patheffects.withStroke(linewidth=2.3, foreground=MARK)]),
                    annotation_clip=False)

    stage.overlay(draw)


def leader_label(stage: studio.Stage, words: str, at: np.ndarray, where: tuple[float, float]) -> None:
    """Letter a point of the scene from a place of the picture, with a leader between them.

    The middle of the words stands at the fractions ``where`` of the picture's width and height, wherever the camera
    sees the point.
    """
    x, y = stage.project(at)
    width = 72.0 * common.TEXT_WIDTH_IN                                   # the printed picture, in printer's points
    height = width * stage.scene.render.resolution_y / stage.scene.render.resolution_x
    stage.label(words, at, offset=((where[0] - x) * width, (where[1] - y) * height), leader=True)


def main() -> None:
    """Build the three bundles, check what the figure says of them, photograph them and letter them."""
    bundles = [bundle(n, np.array([(place - (len(BUNDLES) - 1) / 2) * PITCH, 0.0, 0.0]))
               for place, n in enumerate(BUNDLES)]
    record = {}
    for made in bundles:
        if made["n"] < 4:
            record[f"N = {made['n']}"] = {"distances between centres, in units of a": require_pairwise_tangent(made)}
    square = bundles[BUNDLES.index(4)]
    record["N = 4"] = {"distances between centres, in units of a": require_square(square)}
    general = require_no_four_in_a_plane(2 * A, np.column_stack([square["centres"],
                                                                 np.full(4, square["top"])]))
    for made in bundles:
        require_marks(made)
        made["words"] = require_words(made, general)
    start, end = gap(square)
    spanned = require_gap(square, start, end)
    named = require_named_apart(square)

    stage = studio.Stage(__file__, extent=PITCH + PLATE[0], aspect=2.4)
    parts, seen = zip(*[built(stage, made) for made in bundles])
    for made, meshes in zip(bundles, parts):
        record[f"N = {made['n']}"].update({
            "least distance between the meshes of each pair as built, in units of a":
                require_rods(made, meshes["rods"]),
            "pairs that touch": [f"{NAMES[j]}-{NAMES[k]}" for j, k in made["touching"]],
            "words lettered": made["words"]})
    for made, meshes in zip(bundles, parts):
        require_dots(made, meshes["dots"])
    clear = require_placed(bundles, list(parts))
    stage.camera(azimuth=AZIMUTH, elevation=ELEVATION, fit=np.concatenate(seen), lens=LENS, margin=MARGIN, room=ROOM)
    above = require_seen_from_above(stage, bundles, list(parts))

    for made in bundles:
        stage.label(made["words"], (stage.project(made["axis"])[0], WORDS_Y), va="baseline")
    middle = 0.5 * (start + end)
    leader_label(stage, named, middle, (stage.project(middle)[0] + GAP_WORDS[0], GAP_WORDS[1]))
    double_arrow(stage, start, end)

    record["N = 4"].update({"rods across the marked diagonal": f"{NAMES[MARKED[0]]}-{NAMES[MARKED[1]]}",
                            "gap across the marked diagonal, in units of a": round(spanned / A, 12) + 0.0,
                            "words at the gap": named})
    stage.computed.update(record)
    stage.computed.update(general)
    stage.computed.update({"radius a of the rods": A, "height of the rods over a": round(TALL / A, 12),
                           "least clear distance between two plates": round(clear, 6),
                           "height of the camera above the plane of the tops": round(above, 6)})
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
