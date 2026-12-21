"""Figure 18: cages of N strands twisted rigidly, for N = 2, 3 and 4 (Section 5, Proposition 5.1).

What it is for: a rendered model of the rigid twist of Proposition 5.1, with k = 1. Three upright cages stand side by
side, with N = 2, 3 and 4 strands. In each, strand j is the helix
(rho cos(a_N + 2 pi j / N + 2 pi z / (N H)), rho sin(a_N + 2 pi j / N + 2 pi z / (N H)), z), 0 <= z <= H, about the
axis of its chamber: at every height the strands stand at the corners of a regular N-gon, which turns rigidly
through one N-th of a turn from the bottom to the top, anticlockwise seen from above in all three cages, so that
strand j ends over the starting corner of strand j + 1. The strands are tubes in blue, orange, green and purple, in
the order of j, so that each can be followed from its corner at the bottom to the next corner at the top. Each cage
stands between two steel end plates inside a clear glass cylinder, the chamber. The strands are held in steel
collars on the inner faces of the plates. The top plate hides the upper ends of the strands from a camera that looks
down on it, so on its outer face a domed cap over each corner of the top slice takes the colour of the strand that
ends under it: the reader finds each strand's end there, one corner on from its start. Thin grey lines join the caps
into the top slice's regular N-gon (for N = 2, a diameter), and a grey arrow runs along the circle through the
corners from the cap over the starting corner of the blue strand to the blue cap over its end: the turn through
2 pi / N by which the end slices differ. The fixed angle a_N = -pi/2 - pi/N turns each whole cage about its axis so
that the blue strand and the arrow pass across the front, towards the camera; a rigid turn of the whole cage changes
nothing that the proposition speaks of. Under each cage its N and its turn are lettered in words.

What is to scale: no result is drawn. The strands follow the formula above, and the turn of the end slices,
2 pi / N, is drawn as it is; the even rate at which the N-gon turns up the chamber is one choice among many, since
the proposition asks only that every slice meet the strands at a regular N-gon. The radius rho, the height H, the
thickness of the strands and every part of the chambers are chosen for illustration. The figure shows the rigid
twist of each cage and that N such twists make one full turn; it shows nothing more of the braid group, and nothing
that compares one N with another.

Sources: Proposition 5.1 cites Artin (doi:10.2307/1969218) and Birman, Gebhardt and Gonzalez-Meneses
(doi:10.1016/j.jalgebra.2007.02.002), the entries Artin1947 and Birman2007 of the paper, for the braid group B_N, its
full twist and its periodic braids. The figure draws only the geometry that the proposition states and takes
nothing else from them.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig17_twisted_cages.jpg``, ``.blend`` and ``.json``; the record holds, for each cage, its
N and k, the words lettered and the share of a turn they name, the turn of the end slices measured along the blue
strand and the turn marked by the arrow, the number of twists in a row after which the strands are back at their
own corners and the turn they have made by then, the largest departures from a regular N-gon found, the least
distance between two strands in tube diameters, the room left between the strands or collars and the glass, and,
for each cap on the top plate, the strand that ends under it and the strand that starts at that corner; and, for
the whole picture, the sizes drawn and the least clear distance between the plates of neighbouring chambers.

Guards (each stops the script and nothing is written): those of ``figures/studio.py``, and
* at every height drawn, the N strands stand at the corners of a regular N-gon about the axis of the chamber: every
  strand is rho from the axis, neighbouring strands are 2 rho sin(pi / N) apart, and the angle about the axis from
  strand j to strand j + 1 is 2 pi / N, so that the corners follow one another in the order of j
  (``require_polygon``);
* the top of each strand is its bottom turned through 2 pi / N about the axis, and is the starting corner of strand
  j + 1 (mod N); every strand turns through exactly that angle, measured along it, anticlockwise seen from above,
  in all three cages (``require_next_corner``);
* N such twists in a row, each cage put on a copy of itself, bring every strand back to its own corner at the N-th
  twist and not before, after turning through exactly 2 pi (``require_full_turn``);
* the strands do not touch: the least distance between the centre lines of two strands, less what the spacing of
  the points drawn could hide, exceeds two tube diameters; every strand and every collar lies inside the glass,
  nearer to the axis than its inner wall; and every strand runs from the inner face of one plate to that of the
  other, between which the glass stands (``require_apart_and_inside``);
* the caps stand over the corners of the top slice; each grey line lies on the chord from the top of strand j to
  the top of strand j + 1, so that the lines are the sides of the top slice's N-gon in order; and the arrow lies on
  the top plate at the distance rho from the axis, turns steadily in the sense of the strands, and runs from beside
  the cap over the blue strand's starting corner to beside the cap over its top corner, so that it spans the turn
  of the end slices (``require_marks``);
* each cap takes the colour of the one strand whose upper end lies under it, and not that of the strand that starts
  at that corner, and the caps of a cage are one in each strand's colour (``require_caps``);
* the words lettered under a cage name the share of a turn measured on it, k / N (``require_words``);
* the plates of neighbouring chambers stand apart (``require_row``).

How it is run: ``python figures/fig17_twisted_cages.py`` from the repository's root; with ``FILAMENT_RENDER=draft``
it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np

import common
import geometry
import studio

CAGES = (2, 3, 4)            # the number N of strands of each cage, from left to right
K = 1                        # the whole number k of Proposition 5.1: the end slices differ by a turn through 2 pi k / N
WORDS = {2: (Fraction(1, 2), "half a turn"), 3: (Fraction(1, 3), "a third of a turn"),
         4: (Fraction(1, 4), "a quarter of a turn")}
                             # the turn lettered under a cage of N strands: its share of a whole turn, and in words
CORNER = 0.36                # rho, the distance of every strand from the axis of its chamber
HEIGHT = 1.50                # H, the height of the strands, from the inner face of one plate to that of the other
POINTS = 241                 # the points of each strand's centre line, equally spaced in height
STRAND = 0.042               # the radius of a strand's tube
COLOURS = (common.BLUE, common.ORANGE, studio.GREEN, studio.PURPLE)       # the strands' colours, in the order of j
NAMES = ("blue", "orange", "green", "purple")                             # the same colours in words, for the record
GLASS = (0.54, 0.016)        # the chamber's glass: its inner radius and the thickness of its wall
PLATE = (0.62, 0.075)        # an end plate: its radius and its thickness
SEAT = 0.004                 # how far the glass, the collars and the caps are set into the plates
COLLAR = (0.082, 0.036)      # the steel collar that holds the end of a strand: its radius and its height
CAP = (0.055, 0.030)         # the domed cap over each corner on the top plate: its radius and height
ARROW = (0.019, 0.056, 0.15)  # the arrow of the turn on the top plate: the radius of its tube, of its head, and the
                             # length of its head
SIDE = 0.008                 # the radius of the thin lines that join the caps into the N-gon of the top slice
GAP = 0.022                  # the clear distance from the arrow and from the lines of the N-gon to the caps
MARK = common.GREY           # the colour of the arrow and of the N-gon: grey, the colour of what is shown for reference
ROUGH = 0.62                 # the roughness of the plates' steel, which keeps the three plates from mirroring different
                             # parts of the studio; the collars keep the studio's shinier steel
PITCH = 1.85                 # the distance between the axes of neighbouring chambers
AZIMUTH, ELEVATION, LENS = 0.0, 33.0, 160.0      # the camera: degrees round the model and above it, and its lens
FRONT = np.radians(AZIMUTH) - np.pi / 2          # the side of a chamber that faces the camera, as an angle about
                                                 # its axis
ROOM = (0.0, 0.0, 0.13, 0.015)           # the parts of the picture kept free at its left, right, bottom and top
MARGIN = 1.05                # the camera's margin about the model
WORDS_Y = 0.045              # the baseline of the lettering under the cages, as a fraction of the picture's height
TOLERANCE = 1e-9             # for what is said to be equal


def phase(n: int) -> float:
    """The angle a_N of the blue strand's starting corner about the axis, which centres its turn on the front."""
    return FRONT - np.pi * K / n


def about(points: np.ndarray, axis: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The distance of points from a chamber's upright axis, and their angle about it, anticlockwise seen from above."""
    relative = np.asarray(points, dtype=float)[..., :2] - axis[:2]
    return np.linalg.norm(relative, axis=-1), np.arctan2(relative[..., 1], relative[..., 0])


def wrapped(angle) -> np.ndarray:
    """An angle, or an array of angles, brought into the range from -pi to pi."""
    return np.angle(np.exp(1j * np.asarray(angle, dtype=float)))


def turned(points: np.ndarray, axis: np.ndarray, angle: float) -> np.ndarray:
    """Points turned through an angle about a chamber's upright axis, anticlockwise seen from above."""
    points = np.array(points, dtype=float)
    relative = points[..., :2] - axis[:2]
    cos, sin = np.cos(angle), np.sin(angle)
    points[..., 0] = axis[0] + cos * relative[..., 0] - sin * relative[..., 1]
    points[..., 1] = axis[1] + sin * relative[..., 0] + cos * relative[..., 1]
    return points


def sweep(strand: np.ndarray, axis: np.ndarray) -> float:
    """The angle through which a strand turns about the axis from its bottom to its top, measured along it."""
    angle = np.unwrap(about(strand, axis)[1])
    return float(angle[-1] - angle[0])


def strands(n: int, axis: np.ndarray) -> list[np.ndarray]:
    """The centre lines of the N strands of a cage whose axis meets the floor at the given point.

    Strand j is the helix (rho cos(a_N + 2 pi j / N + 2 pi k z / (N H)), rho sin(...), z) about the axis, lifted onto
    the inner face of the bottom plate, through POINTS points equally spaced in z from 0 to H.
    """
    z = HEIGHT * np.arange(POINTS) / (POINTS - 1)
    lines = []
    for corner in geometry.angles(n):                             # the angles 2 pi j / N, in the order of j
        angle = phase(n) + corner + 2 * np.pi * K * z / (n * HEIGHT)
        lines.append(np.stack([axis[0] + CORNER * np.cos(angle), axis[1] + CORNER * np.sin(angle), PLATE[1] + z],
                              axis=1))
    return lines


def require_polygon(cage: dict) -> dict:
    """Stop unless at every height drawn the strands stand at the corners of a regular N-gon about the axis.

    The points of the strands that have the same number make a slice, and must be at one height. Every strand must
    be rho from the axis, the distance from strand j to strand j + 1 (mod N) must be 2 rho sin(pi / N), and the angle
    about the axis from strand j to strand j + 1, anticlockwise seen from above, must be 2 pi / N, so that the corners
    follow one another in the order of j. Returns the largest departures found.
    """
    n, axis = cage["n"], cage["axis"]
    points = np.stack(cage["strands"])                            # strand, height, coordinate
    distance, angle = about(points, axis)
    side = np.linalg.norm(np.roll(points, -1, axis=0) - points, axis=2)
    step = wrapped(np.roll(angle, -1, axis=0) - angle - 2 * np.pi / n)
    off = {"height of a slice": float(np.ptp(points[:, :, 2], axis=0).max()),
           "distance from the axis": float(np.abs(distance - CORNER).max()),
           "distance between neighbouring strands": float(np.abs(side - 2 * CORNER * np.sin(np.pi / n)).max()),
           "angle from one corner to the next": float(np.abs(step).max())}
    if not max(off.values()) <= TOLERANCE:
        raise common.FigureError(f"N = {n}: the strands do not stand at the corners of a regular {n}-gon at every "
                                 f"height drawn; the largest departures are {off}")
    return off


def require_next_corner(cage: dict) -> float:
    """Stop unless the end slices differ by the rigid turn 2 pi k / N and each strand ends over the next one's corner.

    Seen from above, the top of strand j must be its bottom turned through 2 pi k / N about the axis, and must be the
    bottom of strand j + k (mod N). Every strand must turn through 2 pi k / N exactly, measured along it, which is
    anticlockwise seen from above in every cage. Returns the turn measured along the blue strand.
    """
    n, axis, lines = cage["n"], cage["axis"], cage["strands"]
    turn = 2 * np.pi * K / n
    worst = 0.0
    for j, line in enumerate(lines):
        top, following = line[-1, :2], lines[(j + K) % n][0, :2]
        worst = max(worst, float(np.abs(top - turned(line[0], axis, turn)[:2]).max()),
                    float(np.abs(top - following).max()), abs(sweep(line, axis) - turn))
    if not (turn > 0 and worst <= TOLERANCE):
        raise common.FigureError(f"N = {n}: the end slices do not differ by a turn through 2 pi k / N "
                                 f"anticlockwise, with each strand ending over the next one's corner; the largest "
                                 f"departure is {worst:.3e}")
    return sweep(lines[0], axis)


def require_full_turn(cage: dict) -> tuple[int, float]:
    """Stop unless N twists in a row bring every strand back to its own corner after exactly one full turn.

    The cage is put on copies of itself: a strand that ends at a corner of the top of one copy goes on as the strand
    that starts at that corner of the bottom of the copy above. Each strand is followed from its starting corner,
    adding up the angle through which it turns about the axis, measured along the strands. It must reach its own
    corner again at the N-th copy and not before, and the angle added up must be 2 pi. Returns the number of twists
    after which the strands are back, and the largest of the angles added up.
    """
    n, axis, lines = cage["n"], cage["axis"], cage["strands"]
    starts = np.array([line[0, :2] for line in lines])
    largest, back = 0.0, set()
    for j in range(n):
        corner, total, home = starts[j], 0.0, []
        for twist in range(1, n + 1):
            found = np.flatnonzero(np.linalg.norm(starts - corner, axis=1) <= TOLERANCE)
            if len(found) != 1:
                raise common.FigureError(f"N = {n}: after {twist - 1} twists strand {j} ends where no single strand "
                                         f"of the cage starts")
            line = lines[int(found[0])]
            total += sweep(line, axis)
            corner = line[-1, :2]
            if np.linalg.norm(corner - starts[j]) <= TOLERANCE:
                home.append(twist)
        if home != [n] or abs(total - 2 * np.pi) > TOLERANCE:
            raise common.FigureError(f"N = {n}: {n} twists in a row bring strand {j} back to its own corner after "
                                     f"the twists {home}, having turned through {np.degrees(total):.6f} degrees; "
                                     f"the figure says once, after the last of the {n}, and through 360 degrees")
        largest, back = max(largest, total), back | set(home)
    return back.pop(), largest


def collars(cage: dict) -> list[tuple[np.ndarray, np.ndarray]]:
    """The steel collars that hold the ends of the strands: the bottom and the top of the axis of each.

    One stands on the inner face of the bottom plate under each strand's lower end, and one hangs from the inner
    face of the top plate over each strand's upper end; each is set SEAT into its plate.
    """
    bottom, top = PLATE[1], PLATE[1] + HEIGHT
    made = []
    for line in cage["strands"]:
        low, high = line[0, :2], line[-1, :2]
        made.append((np.array([*low, bottom - SEAT]), np.array([*low, bottom + COLLAR[1]])))
        made.append((np.array([*high, top - COLLAR[1]]), np.array([*high, top + SEAT])))
    return made


def require_apart_and_inside(cage: dict) -> dict:
    """Stop unless the strands do not touch and lie inside the glass; returns what was measured.

    The tube of a strand is swept along the polyline through its points, so the least distance between the centre
    lines of two strands is at least the least distance between their points less half the longest step along each.
    That bound must exceed two tube diameters. Every point of every tube, and of every collar, must be nearer to the
    axis than the inner wall of the glass, every strand must run from the inner face of the bottom plate to that of
    the top plate, and the glass must stand between those faces, set into both plates.
    """
    n, axis, lines = cage["n"], cage["axis"], cage["strands"]
    steps = [float(np.linalg.norm(np.diff(line, axis=0), axis=1).max()) for line in lines]
    least = np.inf
    for a in range(n):
        for b in range(a + 1, n):
            gap = float(np.linalg.norm(lines[a][:, None, :] - lines[b][None, :, :], axis=2).min())
            least = min(least, gap - 0.5 * (steps[a] + steps[b]))
    if not least > 2 * (2 * STRAND):
        raise common.FigureError(f"N = {n}: two strands come within {least:.4f} of each other, centre line to centre "
                                 f"line, not more than two tube diameters ({4 * STRAND:.4f})")
    reach = max(max(float(about(line, axis)[0].max()) + STRAND for line in lines),
                max(float(about(foot, axis)[0]) + COLLAR[0] for foot, _ in collars(cage)))
    if not reach < GLASS[0]:
        raise common.FigureError(f"N = {n}: a strand or a collar reaches {reach:.4f} from the axis, not inside the "
                                 f"glass, whose inner radius is {GLASS[0]}")
    bottom, top = PLATE[1], PLATE[1] + HEIGHT
    ends = max(abs(min(float(line[:, 2].min()) for line in lines) - bottom),
               abs(max(float(line[:, 2].max()) for line in lines) - top))
    glass = cage["glass"]
    if not (ends <= TOLERANCE and abs(glass[0] - (bottom - SEAT)) <= TOLERANCE
            and abs(glass[0] + glass[1] - (top + SEAT)) <= TOLERANCE):
        raise common.FigureError(f"N = {n}: the strands do not run from the inner face of one plate to that of the "
                                 f"other, within the glass")
    return {"least distance between two strands, in tube diameters": round(least / (2 * STRAND), 4),
            "room between the strands or collars and the glass": round(GLASS[0] - reach, 6)}


def cap_feet(cage: dict) -> np.ndarray:
    """The centres of the feet of the caps on the top plate: over the corners of the top slice, on its outer face.

    The cap j stands over the upper end of strand j.
    """
    face = 2 * PLATE[1] + HEIGHT
    return np.array([[line[-1, 0], line[-1, 1], face] for line in cage["strands"]])


def caps(cage: dict) -> list[tuple[np.ndarray, str]]:
    """The caps on the top plate: the centre of the foot of each, and its colour, that of the strand ending under it."""
    return [(foot, colour) for foot, colour in zip(cap_feet(cage), COLOURS)]


def require_caps(cage: dict) -> dict[str, str]:
    """Stop unless each cap takes the colour of the strand whose upper end lies under it; returns what each cap marks.

    Under the centre of each cap's foot, one strand and only one must end, and the cap must have its colour; one strand
    and only one must start at that corner, and the cap must not have its colour, so that the caps show where each
    strand ends and not where it began. The caps must be N, one in each strand's colour.
    """
    n, lines = cage["n"], cage["strands"]
    marked = {}
    for number, (foot, colour) in enumerate(caps(cage)):
        ending = [j for j, line in enumerate(lines) if np.linalg.norm(line[-1, :2] - foot[:2]) <= TOLERANCE]
        starting = [j for j, line in enumerate(lines) if np.linalg.norm(line[0, :2] - foot[:2]) <= TOLERANCE]
        if not (len(ending) == 1 and len(starting) == 1 and colour == COLOURS[ending[0]]
                and colour != COLOURS[starting[0]]):
            raise common.FigureError(f"N = {n}: cap {number} on the top plate is not in the colour of the one strand "
                                     f"that ends under it (strands ending there {ending}, starting there {starting})")
        marked[NAMES[COLOURS.index(colour)]] = (f"the {NAMES[ending[0]]} strand ends under it, and the "
                                                f"{NAMES[starting[0]]} strand starts at that corner")
    if len(marked) != n:
        raise common.FigureError(f"N = {n}: the top plate carries caps in {len(marked)} colours, not one for each strand")
    return marked


def arrow(cage: dict) -> tuple[np.ndarray, np.ndarray]:
    """The centre line of the arrow of the turn on the top plate, and the tip of its head.

    It lies on the outer face of the top plate, at the distance rho from the axis, and runs anticlockwise, seen from
    above, from the corner over the blue strand's start to the corner over its end: its tail stands CAP[0] + GAP
    from the first cap's centre, and the tip of its head as far from the second's. The head is a cone ARROW[2] long.
    """
    n, axis = cage["n"], cage["axis"]
    start, end = phase(n), phase(n) + 2 * np.pi * K / n
    clear = 2 * np.arcsin((CAP[0] + GAP) / (2 * CORNER))          # the angle about the axis of a chord that long
    head = 2 * np.arcsin(ARROW[2] / (2 * CORNER))
    height = 2 * PLATE[1] + HEIGHT + ARROW[0]
    along = np.linspace(start + clear, end - clear - head, 64)
    line = np.stack([axis[0] + CORNER * np.cos(along), axis[1] + CORNER * np.sin(along),
                     np.full(len(along), height)], axis=1)
    tip = np.array([axis[0] + CORNER * np.cos(end - clear), axis[1] + CORNER * np.sin(end - clear), height])
    return line, tip


def sides(cage: dict) -> list[tuple[np.ndarray, np.ndarray]]:
    """The thin lines that join the caps into the regular N-gon of the top slice: the two ends of each.

    The line j runs along the chord from the cap over the top of strand j to that over the top of strand j + 1
    (mod N), SIDE above the top plate's outer face, and stops CAP[0] + GAP short of each cap's centre. For N = 2
    the two corners are joined once.
    """
    n = cage["n"]
    feet = cap_feet(cage) + np.array([0.0, 0.0, SIDE])
    made = []
    for j in range(n if n > 2 else 1):
        first, second = feet[j], feet[(j + 1) % n]
        along = (second - first) / np.linalg.norm(second - first)
        made.append((first + (CAP[0] + GAP) * along, second - (CAP[0] + GAP) * along))
    return made


def require_marks(cage: dict) -> float:
    """Stop unless the marks on the top plate are the N-gon of the top slice and the turn of the end slices.

    The caps must stand over the tops of the strands, on the outer face of the top plate. Each line of the N-gon
    must lie SIDE above that face on the chord from the top of strand j to the top of strand j + 1, in that order,
    with a positive length, CAP[0] + GAP from each end of the chord. The arrow's centre line and the tip of its head
    must lie ARROW[0] above that face, rho from the axis, and turn steadily in the sense in which the strands turn.
    Its tail must be CAP[0] + GAP from the cap over the blue strand's starting corner, and the tip of its head as
    far from the cap over that strand's top corner. Returns the angle about the axis from the first of those caps
    to the second, which is the turn the arrow marks.
    """
    n, axis, blue = cage["n"], cage["axis"], cage["strands"][0]
    face = 2 * PLATE[1] + HEIGHT
    tops = np.array([line[-1, :2] for line in cage["strands"]])
    lines = sides(cage)
    if len(lines) != (n if n > 2 else 1):
        raise common.FigureError(f"N = {n}: the top plate carries {len(lines)} lines of the {n}-gon")
    for j, (start, end) in enumerate(lines):
        first, second = tops[j], tops[(j + 1) % n]
        chord = float(np.linalg.norm(second - first))
        along = (second - first) / chord
        expected = (first + (CAP[0] + GAP) * along, second - (CAP[0] + GAP) * along)
        off = max(float(np.abs(start[:2] - expected[0]).max()), float(np.abs(end[:2] - expected[1]).max()),
                  abs(start[2] - face - SIDE), abs(end[2] - face - SIDE))
        if not (off <= TOLERANCE and chord > 2 * (CAP[0] + GAP)):
            raise common.FigureError(f"N = {n}: line {j} on the top plate is not the side of the {n}-gon from the "
                                     f"top of strand {j} to that of strand {(j + 1) % n} (departure {off:.3e})")
    feet = cap_feet(cage)
    over = [int(np.argmin(np.linalg.norm(feet[:, :2] - corner[:2], axis=1))) for corner in (blue[0], blue[-1])]
    line, tip = arrow(cage)
    path = np.concatenate([line, tip[None, :]])
    distance, angle = about(path, axis)
    off = max(float(np.abs(feet[:, :2] - np.array([s[-1, :2] for s in cage["strands"]])).max()),
              float(np.abs(feet[:, 2] - face).max()),
              float(np.abs(feet[over[0], :2] - blue[0, :2]).max()),
              float(np.abs(feet[over[1], :2] - blue[-1, :2]).max()),
              float(np.abs(distance - CORNER).max()), float(np.abs(path[:, 2] - face - ARROW[0]).max()),
              abs(float(np.linalg.norm(line[0, :2] - feet[over[0], :2])) - CAP[0] - GAP),
              abs(float(np.linalg.norm(tip[:2] - feet[over[1], :2])) - CAP[0] - GAP))
    steady = bool((np.diff(np.unwrap(angle)) > 0).all())
    marked = float(wrapped(about(feet[over[1]], axis)[1] - about(feet[over[0]], axis)[1]) % (2 * np.pi))
    if not (off <= TOLERANCE and steady and abs(marked - 2 * np.pi * K / n) <= TOLERANCE):
        raise common.FigureError(f"N = {n}: the arrow on the top plate does not span the turn of the end slices "
                                 f"from cap to cap (departure {off:.3e}, steady {steady}, turn marked "
                                 f"{np.degrees(marked):.6f} degrees)")
    return marked


def require_words(n: int, turn: float) -> str:
    """Stop unless the words lettered under a cage name the share of a turn measured on it; returns the lettering."""
    share, words = WORDS[n]
    if not (share == Fraction(K, n) and abs(turn / (2 * np.pi) - float(share)) <= TOLERANCE):
        raise common.FigureError(f"N = {n}: the words {words!r} name {share} of a turn, and the turn measured is "
                                 f"{turn / (2 * np.pi):.9f} of a turn")
    return f"$N = {n}$: {words}"


def require_row(cages: list[dict]) -> float:
    """Stop unless the plates of neighbouring chambers stand apart; returns the least clear distance between them."""
    clear = min(float(np.linalg.norm(second["axis"] - first["axis"])) - 2 * PLATE[0]
                for first, second in zip(cages[:-1], cages[1:]))
    if not clear > 0:
        raise common.FigureError(f"the plates of two neighbouring chambers overlap by {-clear:.3f}")
    return clear


def cage(n: int, axis: np.ndarray) -> dict:
    """A cage of N strands about the given axis, once the guards that need no camera have passed."""
    made = {"n": n, "axis": np.asarray(axis, dtype=float), "glass": (PLATE[1] - SEAT, HEIGHT + 2 * SEAT)}
    made["strands"] = strands(n, made["axis"])
    off = require_polygon(made)
    turn = require_next_corner(made)
    twists, full = require_full_turn(made)
    room = require_apart_and_inside(made)
    marked = require_marks(made)
    ends = require_caps(made)
    made["words"] = require_words(n, turn)
    made["record"] = {
        "k": K, "words lettered": made["words"], "share of a turn the words name": str(WORDS[n][0]),
        "turn of the end slices measured along the blue strand, in degrees": round(float(np.degrees(turn)), 9),
        "turn marked by the arrow, in degrees": round(float(np.degrees(marked)), 9),
        "twists in a row after which every strand is back at its own corner": twists,
        "turn after those twists, in degrees": round(float(np.degrees(full)), 9),
        "largest departures from a regular N-gon": {key: float(f"{value:.3e}") for key, value in off.items()},
        **room,
        "the caps on the top plate, by their colour": ends}
    return made


def built(stage: studio.Stage, cage: dict) -> np.ndarray:
    """Put a cage on the stage: its plates, its glass, its strands and their collars, its caps, lines and arrow.

    Returns the points the camera must show: the rims of the plates, the tops of the caps and the arrow.
    """
    n, axis = cage["n"], cage["axis"]
    plate, steel = stage.metal(roughness=ROUGH), stage.metal()
    glass, grey = stage.glass(), stage.material("satin", MARK)
    up = np.array([0.0, 0.0, 1.0])
    top = PLATE[1] + HEIGHT
    stage.disc(axis + 0.5 * PLATE[1] * up, up, PLATE[0], plate, thickness=PLATE[1], name=f"Bottom plate, N = {n}")
    stage.disc(axis + (top + 0.5 * PLATE[1]) * up, up, PLATE[0], plate, thickness=PLATE[1], name=f"Top plate, N = {n}")
    stage.shell(axis + cage["glass"][0] * up, up, GLASS[0], cage["glass"][1], GLASS[1], glass,
                name=f"Glass chamber, N = {n}")
    for j, (line, colour) in enumerate(zip(cage["strands"], COLOURS)):
        stage.tube(line, STRAND, stage.enamel(colour), closed=False, name=f"Strand {j}, N = {n}")
    for number, (foot, head) in enumerate(collars(cage)):
        stage.cylinder(foot, head, COLLAR[0], steel, name=f"Collar {number}, N = {n}")
    dome = [(0.0, -SEAT), (CAP[0], -SEAT), (CAP[0], 0.3 * CAP[1])]
    dome += [(CAP[0] * np.cos(a), 0.3 * CAP[1] + 0.7 * CAP[1] * np.sin(a))
             for a in np.linspace(0, np.pi / 2, 10)[1:]]
    for number, (foot, colour) in enumerate(caps(cage)):
        stage.turned(dome, foot, up, stage.enamel(colour), name=f"Cap {number}, N = {n}", sides=40)
    for number, (start, end) in enumerate(sides(cage)):
        stage.tube(np.linspace(start, end, 8), SIDE, grey, closed=False, sides=12,
                   name=f"Side {number} of the {n}-gon of the top slice")
    line, tip = arrow(cage)
    stage.tube(line, ARROW[0], grey, closed=False, sides=16, name=f"Arrow of the turn, N = {n}")
    stage.cone(line[-1], tip - line[-1], ARROW[1], grey, name=f"Head of the arrow of the turn, N = {n}")
    rim = np.stack([np.cos(geometry.angles(96)), np.sin(geometry.angles(96)), np.zeros(96)], axis=1) * PLATE[0]
    seen = [axis + rim + height * up for height in (0.0, PLATE[1], top, top + PLATE[1])]
    seen += [cap_feet(cage) + CAP[1] * up, line, tip[None, :]]
    return np.concatenate(seen)


def main() -> None:
    """Build the three cages, check what the figure says of them, photograph them and letter them."""
    cages = [cage(n, np.array([(place - (len(CAGES) - 1) / 2) * PITCH, 0.0, 0.0])) for place, n in enumerate(CAGES)]
    clear = require_row(cages)

    stage = studio.Stage(__file__, extent=PITCH + PLATE[0], aspect=2.2)
    seen = [built(stage, made) for made in cages]
    stage.camera(azimuth=AZIMUTH, elevation=ELEVATION, fit=np.concatenate(seen), lens=LENS, margin=MARGIN, room=ROOM)
    for made in cages:
        stage.label(made["words"], (stage.project(made["axis"])[0], WORDS_Y), va="baseline")
        stage.computed[f"N = {made['n']}"] = made["record"]
    stage.computed.update({
        "distance rho of the strands from the axis": CORNER, "height H of the strands": HEIGHT,
        "radius of a strand's tube": STRAND, "inner radius of the glass": GLASS[0],
        "least clear distance between the plates of two chambers": round(clear, 6)})
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
