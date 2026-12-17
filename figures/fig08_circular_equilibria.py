"""Figure 8: the circular equilibria with Lk = 0, 1, 2 and 3, to one scale (Section 4.1, Theorem 4.1, and Table 1).

What it is for: a rendered model of the four circular equilibria X_*^(Lk) of Theorem 4.1, item 1, at the paper's
parameter record (alpha_T = alpha_K = alpha_theta and lambda of ``params/model.json``, alpha_ex = 0), lying flat
side by side in the order Lk = 0, 1, 2, 3. Each ring is the circle gamma of radius R_*, a blue tube, with its
normal field v, orange arrows of modulus r_0. Theorem 4.1 writes that field with the angle theta = Lk phi in the
frame (e1, e2) of ``figures/geometry.py``; here it is drawn with theta = Lk phi + pi/2, which is the same field
turned through a quarter turn about the tangent. That is a rotation of v by a fixed angle in the normal plane, under
which every term of F_C is invariant (Section 2), and it makes the winding easy to read: the arrows of the ring with
Lk = 0 all stand upright, and those of the others turn Lk times about the tube in one circuit of the ring, from an
upright arrow at phi = 0. The camera looks along the y-axis from above the front, so that the point phi = 0 of every
ring is its right-hand end in the photograph. Under each ring are lettered its linking number, its radius to two
decimals, and what the two criteria of Theorem 4.1 say of it at alpha_ex = 0: the Eckhaus criterion (18), in plain
words the arrow-size test, and the Michell criterion (19), the bending test.

What is to scale: the radii R_* of the four rings, in one scale of length, and the lengths of the arrows, r_0
times the length LENGTH at which a vector of modulus one is drawn (v has no unit of length of its own). The
photograph is taken with a long lens, and it shows the four rings at scales that differ by less than one part in a
hundred. The thickness of the tube, the number of arrows and their spacing, which is the same on the four rings as
nearly as whole numbers of arrows allow, the height at which the rings are held above the floor and the distances
between them are chosen for illustration. The figure shows the equilibria and repeats the outcome of the two
tests; it shows nothing of what becomes of a ring that fails one.

Sources: the radii, the moduli and the two criteria are the paper's own, and Theorem 4.1 cites no work for them. The
linking number that is lettered, and that a guard measures, is that of a curve with the same curve pushed along its
normal field, for which Section 2 cites Calugareanu (doi:10.21136/CMJ.1961.100486), White (doi:10.2307/2373348) and
Fuller (doi:10.1073/pnas.68.4.815), the entries Calugareanu1961, White1969 and Fuller1971 of the paper.

What it reads: ``results/circle.json``, the entry ``table1`` (for each Lk the radius ``R``, the modulus ``r0`` and
the booleans ``eckhaus``, ``michell`` and ``stable``) and the entry ``lambda``; and ``params/model.json`` (through
``common``) for the coefficients, lambda and the linking numbers of Table 1.
What it writes: ``figures/fig08_circular_equilibria.jpg``, ``.blend`` and ``.json``; the record holds, for each
ring, the radius and the modulus drawn and their differences from the closed form, the three booleans, the words
and the radius lettered, the two margins computed here, the linking number measured on the drawn field and the turn
of that field from the one written in the theorem, the number of arrows and their spacing, the place of the ring and
the scale at which the camera sees it; and, for the whole picture, the drawn length of a vector of modulus one, the
radius of the tube, the least clear distance between two rings, the least height of an arrow's tip, how nearly the
point phi = 0 is a ring's right-hand end and the least space between the lettering of two rings.

Guards (each stops the script and nothing is written): those of ``figures/studio.py`` and of ``figures/common.py``
on the result read, and
* the rings drawn are the rows of Table 1 that the parameter record declares, each is in the result, and the result
  was computed at the lambda of the parameter record (``require_table``);
* the radius and the modulus read from ``results/circle.json`` agree to 1e-9 with the closed form (16),
  ``filament.circle.equilibrium``, computed here from ``params/model.json`` (``require_closed_form``);
* the booleans read agree with the signs of the margins of the criteria (18) and (19),
  ``filament.circle.eckhaus_margin`` and ``filament.circle.michell_margin``, computed here, and ``stable`` is true
  exactly when both hold (``require_verdicts``);
* every field drawn is normal to its curve (``geometry.require_normal``) and winds Lk times round it
  (``geometry.require_linking``);
* every field drawn is the field written in Theorem 4.1 turned through a quarter turn about the tangent, its arrow
  at phi = 0 stands upright, and so does every arrow of the ring with Lk = 0 (``require_quarter_turn``);
* what is handed to the studio is to scale: the centre line of every tube is the level circle of the radius read
  about the ring's centre, and every arrow has the length LENGTH times the modulus read (``require_to_scale``);
* the arrows follow one another at the same distance along the four rings, to within one part in fifty, which
  whole numbers of arrows need (``require_same_spacing``);
* the rings do not overlap in the ground plan: the distance between the centres of any two exceeds the sum of
  their radii and of the reach of their arrows, taken as the drawn length of an arrow and the radius of its head,
  whichever way the arrows point (``require_apart``);
* nothing drawn reaches the floor (``require_above_floor``);
* the camera sees the four rings at one scale, to within one part in a hundred (``require_one_scale``);
* the point phi = 0 of every ring is its right-hand end in the photograph, to within a thousandth of the picture's
  width (``require_right_end``);
* the lettering under one ring stays clear of the lettering under the next and of the picture's edges
  (``require_room_for_words``).

How it is run: ``python figures/fig08_circular_equilibria.py`` from the repository's root; with
``FILAMENT_RENDER=draft`` it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath

import common
import geometry
import studio

from filament import circle

RESULT = "circle.json"       # the result file drawn
LINKING = (0, 1, 2, 3)       # the linking numbers of the rings drawn, in their order from left to right
TURN = np.pi / 2             # the fixed angle added to that of Theorem 4.1, so that the arrow at phi = 0 stands upright
TUBE = 0.070                 # the radius of the tube, the same for the four rings
LENGTH = 0.80                # the drawn length of a vector of modulus one (v has no unit of length of its own)
SHAFT = 0.032                # the radius of the shaft of an arrow of modulus one
HEAD = 2.6                   # the radius of an arrow's head, in radii of its shaft
SPACING = 0.252              # the distance along a ring from one arrow to the next, as nearly as whole numbers allow
PER_ARROW = 12               # points of a ring's curve from one arrow to the next
HEIGHT = 0.90                # the height of the rings' plane above the floor
GAP = 0.10                   # the clear distance between the reaches of neighbouring rings in the ground plan
AZIMUTH, ELEVATION, LENS = 0.0, 40.0, 300.0      # the camera: degrees round the model and above it, and its long lens
ROOM = (0.025, 0.0, 0.32, 0.015)         # the parts of the picture kept free at its left, right, bottom and top
MARGIN = 1.04                # the camera's margin about the model
LINES = (0.235, 0.145, 0.060)            # the baselines of the three lines of lettering, as fractions of the height
CLOSED_FORM = 1e-9           # how nearly the numbers read must agree with the closed form (16)
SAME_SPACING = 0.02          # how nearly the spacing of the arrows must be the same on the four rings
ONE_SCALE = 0.01             # how nearly the camera must see the four rings at one scale
RIGHT_END = 0.001            # how nearly the point phi = 0 must be a ring's right-hand end, in widths of the picture
WORD_SPACE = 8.0             # the least space between the lettering of neighbouring rings, in printer's points
TOLERANCE = 1e-9             # for what is said to be equal


def verdict(eckhaus: bool, michell: bool) -> str:
    """The words lettered under a ring, from the outcomes of the Eckhaus criterion (18) and the Michell criterion (19).

    The Eckhaus criterion is the arrow-size test and the Michell criterion the bending test of the paper's plain words.
    """
    if eckhaus and michell:
        return "passes both tests"
    if eckhaus:
        return "fails the bending test"
    if michell:
        return "fails the arrow-size test"
    return "fails both tests"


def require_table(table: dict, result_lambda: float, declared: list, lam: float) -> None:
    """Stop unless the rings drawn are the rows of Table 1, each is in the result, and the result is for this lambda."""
    if list(declared) != list(LINKING):
        raise common.FigureError(f"the figure draws the rings with Lk = {list(LINKING)}, and the parameter record "
                                 f"gives Table 1 the linking numbers {list(declared)}")
    missing = [lk for lk in LINKING if str(lk) not in table]
    if missing:
        raise common.FigureError(f"results/{RESULT} has no row of Table 1 for Lk = {missing}")
    if abs(result_lambda - lam) > TOLERANCE:
        raise common.FigureError(f"results/{RESULT} was computed at lambda = {result_lambda}, and the parameter "
                                 f"record has lambda = {lam}")


def require_closed_form(lk: int, radius: float, modulus: float, c: circle.Coefficients,
                        lam: float) -> tuple[float, float]:
    """Stop unless the radius and the modulus read agree with the closed form (16); returns the two differences."""
    try:
        exact_radius, exact_modulus = circle.equilibrium(c, lk, lam)
    except common.GuardError as error:
        raise common.FigureError(str(error)) from error
    off = abs(radius - exact_radius), abs(modulus - exact_modulus)
    if not max(off) <= CLOSED_FORM:
        raise common.FigureError(f"Lk = {lk}: the radius and the modulus of results/{RESULT} differ from the closed "
                                 f"form (16) by {off[0]:.2e} and {off[1]:.2e}")
    return off


def require_verdicts(lk: int, row: dict, c: circle.Coefficients, lam: float) -> tuple[float, float]:
    """Stop unless the booleans read agree with the signs of the margins of (18) and (19); returns the two margins."""
    margins = circle.eckhaus_margin(c, lk, lam), circle.michell_margin(c, lk, lam)
    for name, margin in zip(("eckhaus", "michell"), margins):
        if not isinstance(row[name], bool) or row[name] != (margin > 0):
            raise common.FigureError(f"Lk = {lk}: results/{RESULT} says {name} is {row[name]}, and the margin of "
                                     f"the criterion is {margin:.6g}")
    if not isinstance(row["stable"], bool) or row["stable"] != (margins[0] > 0 and margins[1] > 0):
        raise common.FigureError(f"Lk = {lk}: results/{RESULT} says stable is {row['stable']}, which is not what "
                                 f"the two criteria give")
    return margins


def equilibria() -> list[dict]:
    """What Table 1 says of each ring, read from the results once the guards on the numbers have passed."""
    model = common.model()
    c = circle.Coefficients(model["alpha_T"], model["alpha_K"], model["alpha_theta"])
    lam = model["lambda"]
    result = common.result(RESULT)
    require_table(result["table1"], result["lambda"], model["linking_numbers"], lam)
    rings = []
    for lk in LINKING:
        row = result["table1"][str(lk)]
        radius, modulus = float(row["R"]), float(row["r0"])
        off = require_closed_form(lk, radius, modulus, c, lam)
        margins = require_verdicts(lk, row, c, lam)
        rings.append({"lk": lk, "radius": radius, "modulus": modulus, "eckhaus": row["eckhaus"],
                      "michell": row["michell"], "stable": row["stable"],
                      "words": verdict(row["eckhaus"], row["michell"]), "margins": margins, "off": off})
    return rings


def require_quarter_turn(lk: int, modulus: float, curve: np.ndarray, field: np.ndarray) -> float:
    """Stop unless a field is that of Theorem 4.1 turned through a quarter turn; returns the turn measured, in degrees.

    Theorem 4.1 writes the field of X_*^(Lk) as r_0 (cos(theta) e1 + sin(theta) e2) with theta = Lk phi. The field
    drawn must be that field turned through a right angle about the tangent, T x v, at every point of the curve; its
    arrow at phi = 0 must stand upright, and on the ring with Lk = 0 every arrow must. The turn returned is the
    angle from the field written to the field drawn, measured about the tangent and averaged over the curve.
    """
    written = geometry.normal_field(curve, modulus, lk * geometry.angles(len(curve)))
    unit, _ = geometry.tangent(curve)
    upright = np.array([0.0, 0.0, modulus])
    off = max(float(np.abs(field - np.cross(unit, written)).max()), float(np.abs(field[0] - upright).max()),
              float(np.abs(field - upright).max()) if lk == 0 else 0.0)
    if not off <= TOLERANCE:
        raise common.FigureError(f"Lk = {lk}: the field drawn is not that of Theorem 4.1 turned through a quarter "
                                 f"turn, upright at phi = 0: it is off by {off:.2e}")
    turns = np.arctan2(np.einsum("ij,ij->i", np.cross(written, field), unit), np.einsum("ij,ij->i", written, field))
    return float(np.degrees(turns).mean())


def framed(ring: dict) -> None:
    """Add to a ring its circle about the origin, its normal field and its arrows, once the guards on them have passed.

    The circle has PER_ARROW points for each arrow, and the number of arrows is the whole number that brings their
    spacing along the circle nearest to SPACING. The field is r_0 (cos(theta) e1 + sin(theta) e2) with
    theta = Lk phi + TURN, so that at phi = 0 it stands upright.
    """
    lk, radius, modulus = ring["lk"], ring["radius"], ring["modulus"]
    arrows = int(round(2 * np.pi * radius / SPACING))
    points = arrows * PER_ARROW
    curve = geometry.circle(radius, points)
    field = geometry.normal_field(curve, modulus, lk * geometry.angles(points) + TURN)
    geometry.require_normal(curve, field)
    ring.update(curve=curve, field=field, chosen=np.arange(arrows) * PER_ARROW, arrows=arrows,
                spacing=2 * np.pi * radius / arrows, linking=geometry.require_linking(curve, field, lk),
                turn=require_quarter_turn(lk, modulus, curve, field))


def require_same_spacing(rings: list[dict]) -> None:
    """Stop unless the arrows follow one another at the same distance along the four rings, to within SAME_SPACING."""
    spacing = [ring["spacing"] for ring in rings]
    spread = (max(spacing) - min(spacing)) / min(spacing)
    if not spread <= SAME_SPACING:
        raise common.FigureError(f"the spacing of the arrows differs between the rings by {spread:.1%}, more than "
                                 f"{SAME_SPACING:.0%}")


def level() -> tuple[np.ndarray, np.ndarray]:
    """The two level directions of the photograph: across it from left to right, and away from the camera."""
    turn = np.radians(AZIMUTH)
    return np.array([np.cos(turn), np.sin(turn), 0.0]), np.array([-np.sin(turn), np.cos(turn), 0.0])


def reach(ring: dict) -> float:
    """How far a ring can reach from its centre in the ground plan, whichever way its arrows point.

    It is the ring's radius, the drawn length of one of its arrows and the radius of an arrow's head: no part of
    the tube or of an arrow is further from the centre than that.
    """
    return ring["radius"] + LENGTH * ring["modulus"] + HEAD * SHAFT


def place(rings: list[dict]) -> float:
    """Give each ring its reach and its centre, and return half the length of the row.

    The rings stand side by side across the photograph, their reaches GAP apart, with their points nearest to the
    camera on one line; the row's middle is over the origin and every ring is held at HEIGHT above the floor.
    """
    across, away = level()
    for ring in rings:
        ring["reach"] = reach(ring)
    row = sum(2 * ring["reach"] for ring in rings) + GAP * (len(rings) - 1)
    largest = max(ring["radius"] for ring in rings)
    left = -0.5 * row
    for ring in rings:
        ring["centre"] = ((left + ring["reach"]) * across + (ring["radius"] - largest) * away
                          + np.array([0.0, 0.0, HEIGHT]))
        left += 2 * ring["reach"] + GAP
    return 0.5 * row


def require_apart(rings: list[dict]) -> float:
    """Stop unless no two rings overlap in the ground plan; returns the least clear distance between two of them.

    Two rings are apart when the distance between their centres exceeds the sum of their radii and of the reach of
    their arrows beyond those radii, which is the sum of the two distances ``reach``.
    """
    least = np.inf
    for i, first in enumerate(rings):
        for second in rings[i + 1:]:
            apart = float(np.linalg.norm((first["centre"] - second["centre"])[:2]))
            clear = apart - first["reach"] - second["reach"]
            if not clear > 0:
                raise common.FigureError(f"the rings with Lk = {first['lk']} and Lk = {second['lk']} overlap in "
                                         f"the ground plan by {-clear:.3f}")
            least = min(least, clear)
    return float(least)


def drawn(ring: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """What is handed to the studio for a ring: the centre line of its tube, and where its arrows start and point."""
    curve = ring["curve"] + ring["centre"]
    return curve, curve[ring["chosen"]], LENGTH * ring["field"][ring["chosen"]]


def require_to_scale(ring: dict) -> None:
    """Stop unless a ring is drawn to scale.

    The centre line of its tube must be the level circle of the radius read, about the ring's centre, and every one
    of its arrows must have the length LENGTH times the modulus read.
    """
    curve, _, vectors = drawn(ring)
    from_centre = curve - ring["centre"]
    off = max(float(np.abs(np.linalg.norm(from_centre[:, :2], axis=1) - ring["radius"]).max()),
              float(np.abs(from_centre[:, 2]).max()),
              float(np.abs(np.linalg.norm(vectors, axis=1) - LENGTH * ring["modulus"]).max()))
    if not off <= TOLERANCE:
        raise common.FigureError(f"the ring with Lk = {ring['lk']} is not drawn to scale: its circle or its arrows "
                                 f"are off by {off:.2e}")


def require_above_floor(rings: list[dict]) -> float:
    """Stop unless every tube and every arrow is clear of the floor z = 0; returns the least height of a tip."""
    lowest = np.inf
    for ring in rings:
        curve, starts, vectors = drawn(ring)
        lowest = min(lowest, float((starts + vectors)[:, 2].min()))
        if not float(curve[:, 2].min()) > TUBE:
            raise common.FigureError(f"the tube of the ring with Lk = {ring['lk']} reaches the floor")
    if not lowest > HEAD * SHAFT:
        raise common.FigureError(f"an arrow reaches the floor: the lowest tip is at the height {lowest:.3f}")
    return float(lowest)


def require_one_scale(stage: studio.Stage, rings: list[dict]) -> list[float]:
    """Stop unless the camera sees the four rings at one scale, to within ONE_SCALE; returns the four scales.

    The scale of a ring is the width of the picture that its diameter across the photograph takes, as a fraction of
    the picture's width, divided by that diameter.
    """
    across, _ = level()
    scales = []
    for ring in rings:
        ends = [stage.project(ring["centre"] + side * ring["radius"] * across)[0] for side in (-1.0, 1.0)]
        scales.append((ends[1] - ends[0]) / (2 * ring["radius"]))
    spread = (max(scales) - min(scales)) / min(scales)
    if not (min(scales) > 0 and spread <= ONE_SCALE):
        raise common.FigureError(f"the camera sees the rings at scales that differ by {spread:.1%}, more than "
                                 f"{ONE_SCALE:.0%}")
    return [float(scale) for scale in scales]


def require_right_end(stage: studio.Stage, rings: list[dict]) -> float:
    """Stop unless the point phi = 0 of every ring is its right-hand end in the photograph, to within RIGHT_END.

    Returns the largest distance, in widths of the picture, by which another point of a ring's centre line is seen
    further to the right than its point phi = 0, where the upright arrow starts.
    """
    worst = 0.0
    for ring in rings:
        curve, _, _ = drawn(ring)
        seen = np.array([stage.project(point)[0] for point in curve])
        beyond = float(seen.max() - seen[0])
        if not beyond <= RIGHT_END:
            raise common.FigureError(f"the point phi = 0 of the ring with Lk = {ring['lk']} is not its right-hand "
                                     f"end in the photograph: another point is {beyond:.4f} of the width beyond it")
        worst = max(worst, beyond)
    return worst


def width(text: str, size: float) -> float:
    """The width of a piece of lettering in the paper's face, in printer's points."""
    return float(TextPath((0, 0), text, size=size, prop=FontProperties(family=common.LETTERING)).get_extents().width)


def require_room_for_words(lettering: list[tuple[float, list[tuple[str, float]]]]) -> float:
    """Stop unless the lettering under one ring stays clear of that under the next; returns the least space, in points.

    Each entry is the place of a ring's lettering across the picture, as a fraction of its width, and its lines,
    each with its size; a line is centred on that place. The space to either edge of the picture counts as well.
    """
    common.style()
    page = common.TEXT_WIDTH_IN * 72
    spans = []
    for x, lines in lettering:
        half = 0.5 * max(width(text, size) for text, size in lines)
        spans.append((x * page - half, x * page + half))
    least = min([second[0] - first[1] for first, second in zip(spans[:-1], spans[1:])]
                + [spans[0][0], page - spans[-1][1]])
    if not least >= WORD_SPACE:
        raise common.FigureError(f"the lettering under the rings is too close: {least:.1f} points between two "
                                 f"neighbours or to the picture's edge, less than {WORD_SPACE:.0f}")
    return float(least)


def main() -> None:
    """Build the four rings, photograph them and letter them."""
    rings = equilibria()
    for ring in rings:
        framed(ring)
    require_same_spacing(rings)
    half_row = place(rings)
    clear = require_apart(rings)
    for ring in rings:
        require_to_scale(ring)
    lowest = require_above_floor(rings)

    stage = studio.Stage(__file__, extent=half_row, aspect=3.0)
    blue, orange, seen = stage.enamel(common.BLUE), stage.enamel(common.ORANGE), []
    for ring in rings:
        curve, starts, vectors = drawn(ring)
        stage.tube(curve, TUBE, blue, name=f"Ring gamma with Lk = {ring['lk']}")
        stage.arrows(starts, vectors, orange, shaft=SHAFT, head=HEAD, full=LENGTH,
                     name=f"Normal field v with Lk = {ring['lk']}")
        seen += [curve, starts + vectors]

    stage.camera(azimuth=AZIMUTH, elevation=ELEVATION, fit=np.concatenate(seen), lens=LENS, margin=MARGIN, room=ROOM)
    scales = require_one_scale(stage, rings)
    beyond = require_right_end(stage, rings)
    lettering = []
    for ring in rings:
        x = stage.project(ring["centre"])[0]
        lines = [(f"$Lk = {ring['lk']}$", common.BASE_PT), (f"$R_{{*}} = {ring['radius']:.2f}$", common.BASE_PT),
                 (ring["words"], common.SMALL_PT)]
        for (text, size), y in zip(lines, LINES):
            stage.label(text, (x, y), va="baseline", size=size)
        lettering.append((x, lines))
    space = require_room_for_words(lettering)

    stage.computed.update({
        "rings": {str(ring["lk"]): {
            "radius R_*": ring["radius"], "modulus r_0": ring["modulus"], "eckhaus": ring["eckhaus"],
            "michell": ring["michell"], "stable": ring["stable"], "words lettered": ring["words"],
            "radius lettered": f"{ring['radius']:.2f}",
            "margin of the Eckhaus criterion (18)": round(ring["margins"][0], 9),
            "margin of the Michell criterion (19)": round(ring["margins"][1], 9),
            "difference of the radius and of the modulus from the closed form (16)": list(ring["off"]),
            "linking number measured on the drawn field": round(ring["linking"], 6),
            "turn of the drawn field from that written in Theorem 4.1, in degrees": round(ring["turn"], 6),
            "arrows": ring["arrows"], "spacing of the arrows along the ring": round(ring["spacing"], 6),
            "centre": [round(float(coordinate), 6) for coordinate in ring["centre"]],
            "scale in the picture": round(scale, 6)} for ring, scale in zip(rings, scales)},
        "drawn length of a vector of modulus one": LENGTH, "radius of the tube": TUBE,
        "least clear distance between two rings in the ground plan": round(clear, 6),
        "least height of an arrow's tip above the floor": round(lowest, 6),
        "most by which a ring is seen to reach to the right of its point phi = 0, in widths of the picture":
            round(beyond, 6),
        "least space between the lettering of two rings, in points": round(space, 2)})
    stage.finish([RESULT], "plot of computed numbers")


if __name__ == "__main__":
    main()
