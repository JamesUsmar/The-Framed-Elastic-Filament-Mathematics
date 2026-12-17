"""Figure 4: the linking number, shown on three rings whose normal field winds 0, 1 and 2 times (Section 2).

What it is for: a rendered model of the sentence of Section 2 that the normalised field v / |v| makes of the curve a
framed curve with an integer linking number Lk, and of the plain words after it: the linking number counts how many
times the arrow winds round the string in one trip round the loop. Three round flat rings gamma lie side by side,
each a blue tube. On each, a unit normal field v = cos(theta) e1 + sin(theta) e2 is written in the frame of
``figures/geometry.py`` with theta = Lk phi + theta0, for Lk = 0, 1 and 2. The field is shown as a band that runs
from the ring to the ring pushed along the field, gamma + WIDTH v / |v|, an orange tube. The two tubes are two
closed curves: on the first ring the orange one lies inside the blue one and is not linked with it, on the second
it passes once round the blue one, and on the third twice. The band has two faces of different colours, a deep
blue one towards T x v and a lighter, sand-coloured one away from it (chosen to differ in lightness as well as in
colour, so that they can be told apart in greyscale too): the blue one is the upper one where the field leans
towards the middle of the ring, and the sand-coloured one where it leans away from it. As the field turns, the
band turns over: the camera sees the blue face alone on the first ring, each face once on the second and each face
twice on the third.

The rings, the width of the band, the thickness of the tubes and the angles theta0 are chosen for illustration, the
angles so that each band is seen clearly from the camera and the picture shows each orange curve crossing its ring
as seldom as a curve linked Lk times with it can: 2 Lk times, passing under it and over it by turns, so that the
linking number can be read off the picture. The camera stands higher than in most figures, 55 degrees above the
floor, because from lower down the orange curve of the third ring is seen nearly end on where it climbs or falls
along the line of sight. The figure says nothing of energy or stability, and no number is read from a result: the
integer lettered under each ring is the linking number of the framed ring drawn, computed and rounded by the script
and checked by the guards below.

Sources: the linking number of a curve with the same curve pushed along a normal field is the one of the identity
Lk = Wr + Tw, for which Section 2 cites Calugareanu (doi:10.21136/CMJ.1961.100486), White (doi:10.2307/2373348) and
Fuller (doi:10.1073/pnas.68.4.815), the entries Calugareanu1961, White1969 and Fuller1971 of the paper. The figure
shows the linking number alone, not the writhe or the twist.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig04_linking_number.jpg``, ``.blend`` and ``.json``; the record holds, for each ring, the
Gauss linking integral of its two tubes as drawn, the linking number of the framed curve and the integer lettered,
how often the two tubes cross in the picture, the linking number read off those crossings, how often the face of
the band that the camera sees changes, and the angle theta0.

Guards (each stops the script and nothing is written): those of ``figures/studio.py``, and
* each curve is a round flat ring (``require_ring``), and each field has modulus one and is normal to its ring
  (``geometry.require_normal``);
* the linking number of each framed ring, counted in the sense of the frame, is the integer lettered under it
  (``geometry.require_linking``);
* independently, the Gauss linking integral of the two edges of each band as drawn, the centre lines of the blue
  tube and of the orange tube a whole band's width from it, is that integer to within 0.02, with the usual
  right-handed sign, and those two centre lines stay further apart than the two tubes are thick together, so that
  the tubes do not touch (``require_edges_linked``);
* each tube, as built, runs along the curve it stands for, and each band, as built, is the strip between its two
  tubes (``require_tube`` and ``require_band``, measured on the meshes);
* the blue face of each band, as built, is the upper one where the field leans towards the middle of the ring and
  the lower one where it leans away from it, compared wherever the unit field leans by more than a tenth
  (``require_faces``, measured on the mesh);
* no mesh of the model reaches the floor, and neighbouring rings stay clear of each other (``require_placed``);
* as the camera sees them, the centre lines of the two tubes of each ring cross 2 Lk times, the fewest that two
  curves linked Lk times can show, and the signs of those crossings add up to 2 Lk, so that the linking number
  read off the picture is the integer lettered and the orange curve passes under and over its ring by turns
  (``require_diagram``);
* the face of each band that the camera sees changes 2 Lk times in one trip round the ring, so that each face is
  seen Lk times, and on the first ring the blue face is seen all the way round (``require_turns_seen``);
* each leader ends on the tube it names, with nothing between that tube and the camera (``require_seen``).

How it is run: ``python figures/fig04_linking_number.py`` from the repository's root; with ``FILAMENT_RENDER=draft``
it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import numpy as np

import common
import geometry
import studio

POINTS = 720                 # points of each ring
RADIUS = 1.0                 # the radius of each ring
WIDTH = 0.30                 # the width of the band: how far the ring is pushed along the unit field
RINGS = ((0, 0.0), (1, 0.0), (2, 200.0))     # from left to right: Lk, and theta0 in degrees (theta = Lk phi + theta0)
TUBE, EDGE = 0.046, 0.034    # the radii of the blue tube on the ring and of the orange tube on the pushed ring
SIDES = 24                   # the sides of a tube's cross-section
THICKNESS = 0.012            # the thickness of the band
FRONT, BACK = "#46679e", "#e4b68c"   # the two faces of the band: deep blue towards T x v, sand-coloured away from it
HEIGHT = 0.42                # the height of the rings' plane above the floor
PITCH = 2.70                 # the distance between the centres of neighbouring rings
ELEVATION, LENS = 55.0, 200.0        # the camera: degrees above the floor, and a long lens, so that the three rings
                                     # are seen from nearly the same direction
ROOM = (0.0, 0.0, 0.14, 0.09)        # the parts of the picture kept free at its left, right, bottom and top
LINKED = 0.02                # how far a computed linking integral may lie from the integer lettered
TOLERANCE, MESH = 1e-9, 1e-5         # for what is computed, and for what is measured on a mesh (single precision)
LEAN = 0.1                   # the faces of a band are compared where the unit field leans in or out by more than this
NAMED = 1                    # the ring whose two curves are named: the second from the left
NAMES = ((r"the curve pushed along $v$", "pushed", 0.355, (0.255, 0.928)),
         (r"the curve $\gamma$", "ring", 0.070, (0.672, 0.928)))    # the words, the curve they name, how far round
                                                                     # it the leader ends (in turns), and the middle
                                                                     # of the words as fractions of the picture
WORDS_Y = 0.072              # the baseline of the lettering under the rings, as a fraction of the picture's height


def ring(lk: int, start: float) -> tuple[np.ndarray, np.ndarray, float]:
    """A round flat ring about the origin and a unit normal field on it that turns lk times: theta = lk phi + start.

    The angle theta is that of the field in the frame of ``figures/geometry.py`` and ``start`` is theta0 in degrees.
    Stops unless the curve is a round flat ring, the field has modulus one and is normal to it, and the linking
    number of the framed ring is lk. Returns the ring, the field and that linking number as computed.
    """
    curve = geometry.circle(RADIUS, POINTS)
    field = geometry.normal_field(curve, 1.0, lk * geometry.angles(POINTS) + np.radians(start))
    require_ring(curve)
    if np.abs(np.linalg.norm(field, axis=1) - 1.0).max() > TOLERANCE:
        raise common.FigureError("the field drawn is said to have modulus one, and it has not")
    geometry.require_normal(curve, field)
    return curve, field, geometry.require_linking(curve, field, lk)


def require_ring(curve: np.ndarray) -> None:
    """Stop unless the curve is a round flat ring: one height, and one distance RADIUS from its centre."""
    centre = curve.mean(axis=0)
    flat = float(np.abs(curve[:, 2] - centre[2]).max())
    out = float(np.abs(np.linalg.norm(curve - centre, axis=1) - RADIUS).max())
    if flat > TOLERANCE or out > TOLERANCE:
        raise common.FigureError(f"a ring is said to be round and flat: it leaves its plane by {flat:.2e} and its "
                                 f"circle by {out:.2e}")


def pushed(curve: np.ndarray, field: np.ndarray) -> np.ndarray:
    """The curve pushed the width of the band along its normalised field: gamma + WIDTH v / |v|."""
    return curve + WIDTH * field / np.linalg.norm(field, axis=1)[:, None]


def require_edges_linked(curve: np.ndarray, pushoff: np.ndarray, lk: int) -> float:
    """Stop unless the Gauss linking integral of the two edges of a band as drawn is the integer lettered; returns it.

    The integral is taken between the centre lines of the two tubes, the ring and the ring pushed the whole width
    of the band, and has the usual right-handed sign. It uses neither the frame's sense nor the small push-off of
    ``geometry.require_linking``, so that it checks the lettering a second way. The two centre lines must also stay
    further apart than the two tubes are thick together, so that the tubes drawn are two curves that do not touch.
    """
    gap = float(np.linalg.norm(pushoff[:, None, :] - curve[None, :, :], axis=2).min())
    if not gap > TUBE + EDGE:
        raise common.FigureError(f"the two tubes of a ring touch: their centre lines come within {gap:.3f}")
    value = geometry.gauss_linking(curve, pushoff)
    if not abs(value - lk) <= LINKED:
        raise common.FigureError(f"the figure says the two edges of a band are linked {lk} times, and their Gauss "
                                 f"linking integral as drawn is {value:.4f}")
    return value


def points_of(made) -> np.ndarray:
    """The points of a mesh that the stage has built, as an (N, 3) array."""
    return np.array([vertex.co[:] for vertex in made.data.vertices], dtype=float)


def require_tube(made, line: np.ndarray, radius: float, what: str) -> None:
    """Stop unless a tube the stage has built runs along the given curve: each of its points is its radius from it."""
    points = points_of(made)
    nearest = np.empty(len(points))
    for first in range(0, len(points), 4096):
        block = points[first:first + 4096]
        nearest[first:first + 4096] = np.linalg.norm(block[:, None, :] - line[None, :, :], axis=2).min(axis=1)
    if len(points) != SIDES * len(line) or np.abs(nearest - radius).max() > MESH:
        raise common.FigureError(f"the tube built for {what} does not run along it at the radius {radius}")


def require_band(made, curve: np.ndarray, pushoff: np.ndarray) -> None:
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
        raise common.FigureError("the band built is not the strip from the ring to the ring pushed along the field")


def require_faces(made, front, curve: np.ndarray, field: np.ndarray) -> None:
    """Stop unless the front face of the band built is the upper one just where the field leans towards the ring's middle.

    The front face is the sheet of the mesh that carries the first of its two materials, the blue one. Each
    point of that sheet is compared with the nearest point of the band's two edge curves: it must lie above that
    point where the unit field leans inwards by more than LEAN, and below it where it leans outwards by more.
    """
    points, edges = points_of(made), np.concatenate([curve, pushed(curve, field)])
    inward = curve.mean(axis=0) - curve
    lean = (field * inward).sum(1) / np.linalg.norm(inward, axis=1)
    sheet = sorted({index for polygon in made.data.polygons if polygon.material_index == 0
                    for index in polygon.vertices})
    if made.data.materials[0] != front or len(sheet) != 2 * len(curve):
        raise common.FigureError("the front face of a band was not found on its mesh")
    nearest = np.linalg.norm(points[sheet][:, None, :] - edges[None, :, :], axis=2).argmin(axis=1)
    rise, lean = points[sheet][:, 2] - edges[nearest, 2], lean[nearest % len(curve)]
    told = np.abs(lean) > LEAN
    if not told.any() or (rise[told] * lean[told] <= 0.0).any():
        raise common.FigureError("the blue face of a band is not the upper one where the field leans inwards "
                                 "and the lower one where it leans outwards")


def require_placed(models: list[list]) -> None:
    """Stop if a mesh of the model reaches the floor z = 0, or two neighbouring rings do not stay clear of each other."""
    clouds = [np.concatenate([points_of(made) for made in parts]) for parts in models]
    lowest = min(float(cloud[:, 2].min()) for cloud in clouds)
    if not lowest > 0.0:
        raise common.FigureError(f"the model reaches the floor: its lowest point is at the height {lowest:.3f}")
    for left, right in zip(clouds[:-1], clouds[1:]):
        if not float(right[:, 0].min()) > float(left[:, 0].max()):
            raise common.FigureError("two neighbouring rings are not clear of each other")


def require_seen(stage: studio.Stage, made, at: np.ndarray, words: str) -> None:
    """Stop unless the first thing the camera sees in the direction of a point is the tube that is to be named there."""
    eye = np.array(stage.scene.camera.location[:], dtype=float)
    aim = (at - eye) / np.linalg.norm(at - eye)
    hit, _, _, _, met, _ = stage.scene.ray_cast(stage.scene.view_layers[0].depsgraph, tuple(eye), tuple(aim))
    if not hit or met.name != made.name:
        raise common.FigureError(f"the leader of {words!r} would not end on the curve it names, as the camera sees it")


def turn(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """The sense in which a vector of the picture is turned to reach another: positive when anticlockwise."""
    return first[..., 0] * second[..., 1] - first[..., 1] * second[..., 0]


def crossings(stage: studio.Stage, first: np.ndarray, second: np.ndarray) -> tuple[int, int]:
    """How often two closed curves cross each other in the picture, and the sum of the signs of those crossings.

    The curves are taken as the camera sees them, each a closed chain of straight pieces. Where a piece of one
    crosses a piece of the other, the curve nearer the camera passes over the other, and the crossing counts +1 if
    the upper curve's direction is turned anticlockwise, by less than half a turn, to reach the lower curve's, and
    -1 otherwise. Half the sum is the linking number of the two curves as it is read off a picture of them, with
    the usual right-handed sign.
    """
    eye = np.array(stage.scene.camera.location[:], dtype=float)
    flat = [np.array([stage.project(point) for point in line]) for line in (first, second)]
    far = [np.linalg.norm(line - eye, axis=1) for line in (first, second)]
    a, b = flat[0][:, None, :], flat[1][None, :, :]
    da, db = np.roll(flat[0], -1, axis=0)[:, None, :] - a, np.roll(flat[1], -1, axis=0)[None, :, :] - b
    # a piece of one curve crosses a piece of the other where each begins and ends on opposite sides of the other
    a_start, a_end = turn(db, a - b), turn(db, a + da - b)
    b_start, b_end = turn(da, b - a), turn(da, b + db - a)
    i, j = np.nonzero(((a_start > 0) != (a_end > 0)) & ((b_start > 0) != (b_end > 0)))
    along_a = a_start[i, j] / (a_start[i, j] - a_end[i, j])
    along_b = b_start[i, j] / (b_start[i, j] - b_end[i, j])
    far_a = far[0][i] + along_a * (np.roll(far[0], -1)[i] - far[0][i])
    far_b = far[1][j] + along_b * (np.roll(far[1], -1)[j] - far[1][j])
    signs = np.sign(turn(da, db)[i, j]) * np.where(far_a < far_b, 1.0, -1.0)
    return len(i), int(round(float(signs.sum())))


def require_diagram(stage: studio.Stage, curve: np.ndarray, pushoff: np.ndarray, lk: int) -> tuple[int, float]:
    """Stop unless the picture shows the two curves of a ring crossing 2 lk times, alternately over and under.

    Two curves linked lk times cross at least 2 lk times in any picture of them, since half the sum of the signs
    of their crossings is lk. The centre lines of the two tubes must cross exactly 2 lk times as the camera sees
    them, and the signs must add up to 2 lk: every crossing then counts +1, and the orange curve, which enters and
    leaves the outline of the ring by turns, passes under it and over it by turns. Returns the number of crossings
    and the linking number read off the picture.
    """
    number, total = crossings(stage, curve, pushoff)
    if number != 2 * lk or total != 2 * lk:
        raise common.FigureError(f"the picture is to show the two curves of a ring crossing {2 * lk} times and "
                                 f"linked {lk} times: they cross {number} times and the signs of the crossings add "
                                 f"up to {total}")
    return number, total / 2


def require_turns_seen(stage: studio.Stage, curve: np.ndarray, pushoff: np.ndarray, lk: int) -> int:
    """Stop unless the camera sees each face of a band lk times in one trip round its ring, and the front alone if lk is 0.

    Each piece of the band, between two neighbouring rungs from the ring to the pushed ring, shows the camera its
    front, the blue face towards T x v, or its back. The face shown must change 2 lk times round the ring,
    so that the band is seen to turn right over lk times. Returns the number of changes.
    """
    eye = np.array(stage.scene.camera.location[:], dtype=float)
    rung = pushoff - curve
    ahead = np.roll(curve + pushoff, -1, axis=0) - (curve + pushoff)
    middle = 0.25 * (curve + pushoff + np.roll(curve + pushoff, -1, axis=0))
    front = (np.cross(ahead, rung + np.roll(rung, -1, axis=0)) * (eye - middle)).sum(1) > 0
    changes = int((front != np.roll(front, 1)).sum())
    if changes != 2 * lk:
        raise common.FigureError(f"the band of a ring whose field winds {lk} times is to show the camera each of its "
                                 f"faces {lk} times: the face shown changes {changes} times, not {2 * lk}")
    if lk == 0 and not front.all():
        raise common.FigureError("the band of the ring whose field does not wind is to show the camera its blue "
                                 "face, and it shows the other")
    return changes


def leader_label(stage: studio.Stage, words: str, at: np.ndarray, where: tuple[float, float]) -> None:
    """Letter a point of the scene from a place of the picture, with a leader between them.

    The middle of the words stands at the fractions ``where`` of the picture's width and height, wherever the
    camera sees the point.
    """
    x, y = stage.project(at)
    width = 72.0 * common.TEXT_WIDTH_IN                                   # the printed picture, in printer's points
    height = width * stage.scene.render.resolution_y / stage.scene.render.resolution_x
    stage.label(words, at, offset=((where[0] - x) * width, (where[1] - y) * height), leader=True)


def main() -> None:
    """Build the three bands, check what the figure says of them, photograph them and letter them."""
    stage = studio.Stage(__file__, extent=PITCH + RADIUS + WIDTH + EDGE, aspect=2.6)
    blue, orange = stage.enamel(common.BLUE), stage.enamel(common.ORANGE)
    front, back = stage.material("satin", FRONT), stage.material("satin", BACK)
    models, seen, centres, tubes, lettered = [], [], [], [], []
    for place, (lk, start) in enumerate(RINGS):
        curve, field, number = ring(lk, start)
        lettered.append(int(round(number)))
        centre = np.array([(place - (len(RINGS) - 1) / 2) * PITCH, 0.0, HEIGHT])
        curve = curve + centre
        pushoff = pushed(curve, field)
        integral = require_edges_linked(curve, pushoff, lk)
        band = stage.ribbon(curve, field, WIDTH, front, back, thickness=THICKNESS,
                            name=f"Band of the field, Lk = {lk}")
        gamma = stage.tube(curve, TUBE, blue, sides=SIDES, name=f"Ring gamma, Lk = {lk}")
        along = stage.tube(pushoff, EDGE, orange, sides=SIDES, name=f"Ring pushed along v, Lk = {lk}")
        require_tube(gamma, curve, TUBE, "a ring")
        require_tube(along, pushoff, EDGE, "a ring pushed along its field")
        require_band(band, curve, pushoff)
        require_faces(band, front, curve, field)
        models.append([band, gamma, along])
        seen += [points_of(gamma), points_of(along)]
        centres.append(centre)
        tubes.append({"ring": (curve, gamma), "pushed": (pushoff, along)})
        stage.computed[f"Lk = {lk}"] = {
            "Gauss linking integral of the two tubes as drawn": round(integral, 6) + 0.0,
            "linking number of the framed ring": round(number, 6) + 0.0,
            "lettered": f"Lk = {lettered[-1]}", "theta0 in degrees": start}
    require_placed(models)
    stage.computed["width of the band over the radius of the ring"] = WIDTH / RADIUS

    stage.camera(azimuth=0, elevation=ELEVATION, fit=np.concatenate(seen), lens=LENS, margin=1.04, room=ROOM)
    for (lk, _), centre, named, integer in zip(RINGS, centres, tubes, lettered):
        count, read = require_diagram(stage, named["ring"][0], named["pushed"][0], lk)
        changes = require_turns_seen(stage, named["ring"][0], named["pushed"][0], lk)
        stage.computed[f"Lk = {lk}"].update({"crossings of the two tubes in the picture": count,
                                             "linking number read off those crossings": read,
                                             "changes of the face of the band that the camera sees": changes})
        stage.label(rf"$Lk = {integer}$", (stage.project(centre)[0], WORDS_Y), va="baseline")
    for words, which, turns, where in NAMES:
        line, made = tubes[NAMED][which]
        at = line[int(round(turns * POINTS)) % POINTS]
        require_seen(stage, made, at, words)
        leader_label(stage, words, at, where)
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
