"""Figure 23: one, two and three separate strands, and the extra energy per strand that the other strands add (Section 7.4).

What it is for: a rendered model of the extension of F_C to several separate closed loops that Section 7.4 examines:
F_C extended by its own terms alone, the Moebius energy of the union of the loops, a modelling choice that adds no
coefficient. Under it the energy of N loops is the sum of their energies one by one and alpha_ex times the sum, over
the ordered pairs i != j, of the mutual term M(gamma_i, gamma_j), the double integral of
ds dt / |gamma_i(s) - gamma_j(t)|^2 (Definition B of the record behind that section,
``proofs/obstructions/4-n3-charge/note.md``). Three groups stand from left to right: one ring, two rings and three
rings. Every ring is the circle X_*^(0) of Theorem 4.1, of linking number zero, whose radius R_* and modulus r_0
are computed here by the closed form (16) at the declared coefficients: a blue tube with a few orange arrows of its
field. Theorem 4.1 writes that field r_0 (cos(Lk phi) e1 + sin(Lk phi) e2), which for Lk = 0 is r_0 e1 and points
to the centre; it is drawn here turned through a half turn about the tangent, a rotation of v by a fixed angle in
the normal plane, under which every term of F_C is invariant (Section 2), so that the arrows point straight
outwards, where they can be seen, and keep one angle in the frame all round. In a group the rings are level,
coaxial and stacked at one spacing h, the same in both stacks, and are held a little above the floor; this is the
arrangement of Rule U of the record, a stack of free circles. Beside each group a block stands on a grey plate,
and its height above the plate is SCALE times the mutual energy per loop of the group as drawn,
(1 / N) times the sum over i != j of M(gamma_i, gamma_j), on one vertical scale for the three groups: nothing for
one ring, whose plate is bare, a block for two rings and a taller block for three. M is computed here by
quadrature on the curves drawn and is checked against the closed form for coaxial circles of the record,
4 pi^2 R1 R2 / sqrt(((R1 - R2)^2 + h^2)((R1 + R2)^2 + h^2)). The words name the groups, mark the bare plate
"none" and the block of two rings "extra energy per strand from the other strands", and say at the foot that F_C is
extended from one strand to several in one chosen way, because F_C itself is defined for one strand and the extension
is a modelling choice.

What is to scale: in one scale of length, the radii R_* of the rings and their spacing h; and the heights of the
blocks above their plates, which are in proportion to the mutual energy per loop of the rings as drawn. The unit of
that vertical scale is arbitrary: alpha_ex has no declared value, and the scale is fixed by the height chosen for
the tallest block. Every arrow is r_0 times the length LENGTH at which a vector of modulus one is drawn; v has no
unit of length of its own, so LENGTH is chosen. The spacing h, the height at which the rings are held, the thickness
of the tube, the number of arrows, the sizes of the blocks and of the plates and the places of the groups are chosen
for illustration. The figure shows one arrangement under one extension of F_C. The rings are not offered as a
minimiser of the energy of several loops, and nothing is shown of other arrangements, other extensions or other
numbers of loops.

Sources: the Moebius energy of a closed curve is that of Freedman, He and Wang (doi:10.2307/2946626), the entry
Freedman1994 of the paper. Its extension to several loops, the Moebius energy of their union, is taken from
Section 7.4, where it is a modelling choice, and from Definition B of the record; the figure cites no work for it.
The closed form for two coaxial circles is that of the record (Part B3), from the integral of dphi / (A - B cos phi)
over [0, 2 pi], which is 2 pi / sqrt(A^2 - B^2).

What it reads: ``params/model.json`` (through ``common``): the coefficients alpha_T, alpha_K, alpha_theta and
lambda, from which ``filament.circle.equilibrium`` gives R_* and r_0 of the circle X_*^(0). No result file is read.
What it writes: ``figures/fig23_separate_loops.jpg``, ``.blend`` and ``.json``; the record holds the radius and the
modulus of the rings, the spacing h, for every group the linking number measured on each ring's field, every
ordered pair's M by quadrature and by the closed form with their relative difference, the mutual energy per loop and
the height of the block drawn for it, the vertical scale, and the least clearances checked.

Guards (each stops the script and nothing is written): those of ``figures/studio.py``, and
* the closed form (16) must give the circle X_*^(0) at the declared coefficients, or the guard of
  ``filament.circle.equilibrium`` stops the script (``free_circle``);
* every field drawn is normal to its ring (``geometry.require_normal``), has linking number zero with it
  (``geometry.require_linking``), is the field of Theorem 4.1 for Lk = 0 turned through a half turn about the
  tangent, and lies level and points straight outwards from the ring's axis with the modulus r_0
  (``require_framed``);
* every ring is the level circle of radius R_* about its group's axis, at the height LIFT + k h, k = 0, 1, 2
  counted up its stack from the lowest ring: the rings of a group are coaxial and equally spaced, at one spacing h
  in every group (``require_stacks``);
* for every ordered pair i != j of rings of a group, M(gamma_i, gamma_j) computed by quadrature on the curves drawn
  agrees with the closed form for coaxial circles to a relative 1e-6, and every M is positive
  (``require_mutual``);
* the mutual energy per loop drawn is exactly zero for one ring and increases strictly from one ring to two and
  from two to three (``require_per_loop``);
* the height of every block above its plate, measured on the mesh as built, is SCALE times the mutual energy per
  loop of its group, every block stands on its plate, and the plate of the single ring is bare (``require_heights``);
* nothing touches what it should not: the tubes and arrows of two rings of a stack stay apart, every plate stays
  clear of the reach of every ring's arrows, and nothing reaches the floor but the plates and the blocks
  (``require_clear``).

How it is run: ``python figures/fig23_separate_loops.py`` from the repository's root; with
``FILAMENT_RENDER=draft`` it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import numpy as np

import common
import geometry
import studio

from filament import circle

GROUPS = (1, 2, 3)           # the number of rings in each group, from left to right
NAMES = ("one strand", "two strands", "three strands")   # the words lettered under the groups
LINKING = 0                  # the linking number of every ring
OUTWARD = np.pi              # the angle theta of every field drawn, in the frame of Theorem 4.1: the theorem's field
                             # for Lk = 0, theta = 0, which points to the centre, turned through a half turn about
                             # the tangent, so that the arrows point straight outwards
POINTS = 360                 # points of each ring's curve
ARROWS = 8                   # arrows drawn on each ring, at equal steps of phi
FIRST = 0.5                  # the place of the first arrow, in those steps from phi = 0, which keeps every arrow off
                             # the line of sight
SPACING = 0.90               # the spacing h between neighbouring rings of a stack, the same in every group
LIFT = 0.40                  # the height of the lowest ring of every stack above the floor
TUBE = 0.060                 # the radius of the tube
LENGTH = 0.44                # the drawn length of a vector of modulus one (v has no unit of length of its own)
SHAFT = 0.026                # the radius of the shaft of an arrow of modulus one
HEAD = 2.6                   # the radius of an arrow's head, in radii of its shaft (the studio's setting)
PITCH = 5.00                 # the distance between the axes of neighbouring groups
BESIDE = 2.10                # the distance from a group's axis to the middle of its plate and block
PLATE = (0.84, 0.84, 0.040)  # a plate: its length, its depth and its thickness
BLOCK = (0.62, 0.62)         # a block: its length and its depth
TALLEST = 1.90               # the drawn height of the tallest block, which fixes the one vertical scale
EDGE = (0.008, 0.020)        # the rounding of the edges of a plate and of a block
PLASTER = "#d9d6d0"          # the colour of the blocks, plaster
PLATES = common.GREY         # the colour of the plates, satin: grey, the zero of the energy drawn
AZIMUTH, ELEVATION, LENS = -8.0, 27.0, 160.0     # the camera: degrees to the right and above, and its long lens
ROOM = (0.0, 0.0, 0.10, 0.02)            # the parts of the picture kept free at its left, right, bottom and top
MARGIN = 1.05                # the camera's margin about the model
NAMES_Y = 0.165              # the baseline of the names of the groups, as a fraction of the picture's height
FOOTER = r"$F_C$ extended from one strand to several in one chosen way"   # the words at the foot of the picture
FOOTER_Y = 0.03              # the height of the foot of those words, as a fraction of the picture's height
AGREE = 1e-6                 # how nearly M by quadrature must agree with the closed form, relatively
BUILT = 1e-6                 # how nearly a mesh as built must have the height asked for (Blender keeps its points
                             # in single precision)
TOLERANCE = 1e-9             # for what is said to be equal


def free_circle() -> tuple[float, float]:
    """The radius R_* and the modulus r_0 of the circle X_*^(0), by the closed form (16) at the declared coefficients.

    Stops where the closed form has no such circle.
    """
    model = common.model()
    c = circle.Coefficients(model["alpha_T"], model["alpha_K"], model["alpha_theta"])
    try:
        return circle.equilibrium(c, LINKING, model["lambda"])
    except common.GuardError as error:
        raise common.FigureError(str(error)) from error


def ring(radius: float, modulus: float, axis: float, height: float) -> tuple[np.ndarray, np.ndarray]:
    """One ring of a stack and its field: the level circle of the given radius about the vertical line x = axis, y = 0.

    The circle is run through anticlockwise seen from above, at the given height; the field has the given modulus
    and the angle OUTWARD in the frame of Theorem 4.1 (``geometry.normal_field``).
    """
    curve = geometry.circle(radius, POINTS) + np.array([axis, 0.0, height])
    return curve, geometry.normal_field(curve, modulus, OUTWARD)


def groups(radius: float, modulus: float) -> list[dict]:
    """The three groups as the figure draws them: for each, its number of rings, its axis, its rings and its plate.

    The whole model is centred on x = 0: the groups stand PITCH apart and each plate BESIDE to the right of its
    group's axis.
    """
    shift = 0.5 * (BESIDE + 0.5 * PLATE[0] - (radius + LENGTH * modulus))
    made = []
    for place, count in enumerate(GROUPS):
        axis = (place - (len(GROUPS) - 1) / 2) * PITCH - shift
        made.append({"count": count, "axis": axis, "plate": np.array([axis + BESIDE, 0.0]),
                     "rings": [ring(radius, modulus, axis, LIFT + k * SPACING) for k in range(count)]})
    return made


def require_framed(curve: np.ndarray, field: np.ndarray, axis: float, modulus: float) -> float:
    """Stop unless a ring's field is normal to it, has linking number zero with it, and is the field of X_*^(0) turned.

    The field must be the field of Theorem 4.1 for Lk = 0, r_0 (cos(Lk phi) e1 + sin(Lk phi) e2), turned through a
    half turn about the tangent, and it must point straight outwards: level and along the horizontal line from the
    ring's axis to the point, with the modulus r_0. Returns the linking number measured.
    """
    geometry.require_normal(curve, field)
    measured = geometry.require_linking(curve, field, LINKING)
    theorem = geometry.normal_field(curve, modulus, LINKING * geometry.angles(len(curve)))
    away = curve[:, :2] - np.array([axis, 0.0])
    away /= np.linalg.norm(away, axis=1)[:, None]
    off = max(float(np.abs(field + theorem).max()), float(np.abs(field[:, :2] - modulus * away).max()),
              float(np.abs(field[:, 2]).max()))
    if off > TOLERANCE:
        raise common.FigureError(f"a field drawn is not the field of Theorem 4.1 for Lk = 0 turned through a half "
                                 f"turn, pointing straight outwards with the modulus r_0: it is off by {off:.2e}")
    return measured


def require_stacks(made: list[dict], radius: float) -> None:
    """Stop unless every ring is the level circle of radius R_* about its group's axis, at the height LIFT + k h.

    Here k = 0, 1, 2 counts the rings up a stack from the lowest.

    This is what the figure says of the stacks: in a group the rings are equal, coaxial and equally spaced, and the
    spacing h is the same in every group.
    """
    for group in made:
        for k, (curve, _) in enumerate(group["rings"]):
            level = float(np.abs(curve[:, 2] - (LIFT + k * SPACING)).max())
            round_ = float(np.abs(np.hypot(curve[:, 0] - group["axis"], curve[:, 1]) - radius).max())
            if level > TOLERANCE or round_ > TOLERANCE:
                raise common.FigureError(f"ring {k + 1} of the group of {group['count']} is not the level circle of "
                                         f"radius R_* about its axis at its height (off by {max(level, round_):.2e})")


def mutual(first: np.ndarray, second: np.ndarray) -> float:
    """M(gamma_i, gamma_j) by quadrature on two curves as drawn: the sum of ds dt / |gamma_i(s) - gamma_j(t)|^2.

    The curves are closed and sampled at equal steps of phi, so the sum is the trapezoidal rule in both variables,
    with ds = |d gamma / d phi| d phi from the spectral derivative of ``figures/geometry.py``.
    """
    ds = geometry.tangent(first)[1] * 2 * np.pi / len(first)
    dt = geometry.tangent(second)[1] * 2 * np.pi / len(second)
    gap = first[:, None, :] - second[None, :, :]
    return float(ds @ (1.0 / (gap ** 2).sum(axis=2)) @ dt)


def coaxial(r1: float, r2: float, h: float) -> float:
    """The closed form of M for coaxial circles of radii r1 and r2 whose planes are h apart (the record, Part B3)."""
    return float(4 * np.pi ** 2 * r1 * r2 / np.sqrt(((r1 - r2) ** 2 + h ** 2) * ((r1 + r2) ** 2 + h ** 2)))


def require_mutual(group: dict, radius: float) -> tuple[list[dict], float]:
    """The mutual terms of a group as drawn and its mutual energy per loop, (1 / N) times the sum over i != j of M.

    Stops unless, for every ordered pair i != j of its rings, M by quadrature on the curves drawn is positive and
    agrees with the closed form for coaxial circles of radius R_* whose planes are |i - j| h apart, to the relative
    AGREE. Returns a record of each pair and the energy per loop, computed from the values by quadrature.
    """
    curves = [curve for curve, _ in group["rings"]]
    pairs, total = [], 0.0
    for i, first in enumerate(curves):
        for j, second in enumerate(curves):
            if i == j:
                continue
            found, exact = mutual(first, second), coaxial(radius, radius, abs(i - j) * SPACING)
            if not (found > 0 and exact > 0):
                raise common.FigureError(f"the mutual term of rings {i + 1} and {j + 1} of the group of "
                                         f"{group['count']} is not positive: {found:.6g}")
            off = abs(found - exact) / exact
            if off > AGREE:
                raise common.FigureError(f"the mutual term of rings {i + 1} and {j + 1} of the group of "
                                         f"{group['count']} is {found:.9g} by quadrature and {exact:.9g} by the "
                                         f"closed form, which differ by {off:.2e} of it")
            pairs.append({"rings": [i + 1, j + 1], "planes apart": round(abs(i - j) * SPACING, 9),
                          "M by quadrature": round(found, 9), "M by the closed form": round(exact, 9),
                          "relative difference": float(f"{off:.3e}")})
            total += found
    return pairs, total / len(curves)


def require_per_loop(values: list[float]) -> None:
    """Stop unless the mutual energy per loop is exactly zero for one ring and rises strictly with each ring added."""
    if values[0] != 0.0:
        raise common.FigureError(f"the mutual energy per loop of one ring is {values[0]!r}, not zero")
    for fewer, more, count in zip(values[:-1], values[1:], GROUPS[1:]):
        if not more > fewer:
            raise common.FigureError(f"the mutual energy per loop of {count} rings, {more:.6g}, is not more than "
                                     f"that of {count - 1}, {fewer:.6g}")


def require_clear(made: list[dict], radius: float, modulus: float) -> dict:
    """Stop unless nothing touches what it should not; returns the least clearances found.

    The tubes and arrow heads of two rings of a stack must stay apart, every plate must stay clear of the reach of
    every ring's arrows in the ground plan (the reach being the length of an arrow beyond the ring), and every ring,
    with its tube and arrow heads, must stay above the floor.
    """
    thick = max(TUBE, HEAD * SHAFT * modulus)
    reach = radius + LENGTH * modulus
    apart, plates, floor = np.inf, np.inf, np.inf
    for group in made:
        curves = [curve for curve, _ in group["rings"]]
        for i, first in enumerate(curves):
            floor = min(floor, float(first[:, 2].min()) - thick)
            for second in curves[i + 1:]:
                gap = first[:, None, :] - second[None, :, :]
                apart = min(apart, float(np.sqrt((gap ** 2).sum(axis=2).min())) - 2 * thick)
        low, high = group["plate"] - 0.5 * np.array(PLATE[:2]), group["plate"] + 0.5 * np.array(PLATE[:2])
        for other in made:
            axis = np.array([other["axis"], 0.0])
            plates = min(plates, float(np.linalg.norm(np.clip(axis, low, high) - axis)) - reach)
    found = {"least clear distance between two rings of a stack": round(apart, 6),
             "least clear distance between a plate and the reach of the arrows": round(plates, 6),
             "least height above the floor of a tube or an arrow head": round(floor, 6)}
    if not (apart > 0 and plates > 0 and floor > 0):
        raise common.FigureError(f"something touches what it should not: {found}")
    return found


def top(made) -> float:
    """The height of the highest point of a mesh as built: its highest point, moved to the object's place."""
    points = np.zeros(3 * len(made.data.vertices))
    made.data.vertices.foreach_get("co", points)
    return float(points.reshape(-1, 3)[:, 2].max() + made.location.z)


def bottom(made) -> float:
    """The height of the lowest point of a mesh as built: its lowest point, moved to the object's place."""
    points = np.zeros(3 * len(made.data.vertices))
    made.data.vertices.foreach_get("co", points)
    return float(points.reshape(-1, 3)[:, 2].min() + made.location.z)


def require_heights(columns: list[tuple], values: list[float], scale: float) -> list[float]:
    """Stop unless the height of every block above its plate, as built, is SCALE times its group's energy per loop.

    Every block must stand on its plate, and a group whose energy per loop is zero must have a bare plate. Returns
    the heights measured.
    """
    measured = []
    for (plate, block), value, count in zip(columns, values, GROUPS):
        if block is None:
            if value != 0.0:
                raise common.FigureError(f"the plate of the group of {count} is bare, and its energy per loop is "
                                         f"{value:.6g}")
            measured.append(0.0)
            continue
        floor, height = top(plate), top(block) - top(plate)
        if abs(bottom(block) - floor) > BUILT:
            raise common.FigureError(f"the block of the group of {count} does not stand on its plate: its foot is at "
                                     f"{bottom(block):.6f} and the top of the plate at {floor:.6f}")
        if abs(height - scale * value) > BUILT * max(1.0, scale * value):
            raise common.FigureError(f"the block of the group of {count} rises {height:.6f} above its plate, and "
                                     f"SCALE times its energy per loop is {scale * value:.6f}")
        measured.append(height)
    return measured


def column(stage: studio.Stage, group: dict, height: float, materials: tuple) -> tuple:
    """The plate beside a group and, unless the height is zero, the block of that height standing on it, as built."""
    plaster, satin = materials
    x, y = group["plate"]
    plate = stage.box((x, y, 0.5 * PLATE[2]), PLATE, satin, name=f"Plate of the group of {group['count']}",
                      bevel=EDGE[0])
    block = None
    if height > 0:
        block = stage.box((x, y, PLATE[2] + 0.5 * height), (BLOCK[0], BLOCK[1], height), plaster,
                          name=f"Block of the group of {group['count']}", bevel=EDGE[1])
    return plate, block


def main() -> None:
    """Build the three groups and their blocks, check what the figure says of them, photograph and letter them."""
    stage = studio.Stage(__file__, extent=0.5 * (2 * PITCH + 4.0) + 0.6, aspect=2.4)
    radius, modulus = free_circle()
    made = groups(radius, modulus)
    require_stacks(made, radius)
    records, values = [], []
    for group in made:
        linking = [require_framed(curve, field, group["axis"], modulus) for curve, field in group["rings"]]
        pairs, value = require_mutual(group, radius)
        records.append({"rings": group["count"], "linking numbers measured": [round(lk, 6) + 0.0 for lk in linking],
                        "ordered pairs": pairs, "mutual energy per loop, (1/N) sum over i != j of M": round(value, 9)})
        values.append(value)
    require_per_loop(values)
    clear = require_clear(made, radius, modulus)
    scale = TALLEST / max(values)

    blue, orange = stage.enamel(common.BLUE), stage.enamel(common.ORANGE)
    materials = (stage.material("matte", PLASTER), stage.material("satin", PLATES))
    chosen = np.round((np.arange(ARROWS) + FIRST) * POINTS / ARROWS).astype(int) % POINTS
    seen, columns = [], []
    for group, value in zip(made, values):
        for k, (curve, field) in enumerate(group["rings"]):
            name = f"ring {k + 1} of the group of {group['count']}"
            stage.tube(curve, TUBE, blue, name=f"Loop gamma, {name}")
            stage.arrows(curve[chosen], LENGTH * field[chosen], orange, shaft=SHAFT, full=LENGTH, head=HEAD,
                         name=f"Field v, {name}")
            seen.extend(curve + np.array([0.0, 0.0, TUBE]))
            seen.extend(curve - np.array([0.0, 0.0, TUBE]))
            seen.extend(curve[chosen] + LENGTH * field[chosen])
        columns.append(column(stage, group, scale * value, materials))
        x, y = group["plate"]
        for corner in ((-1, -1), (1, -1), (-1, 1), (1, 1)):
            seen.append((x + 0.5 * corner[0] * PLATE[0], y + 0.5 * corner[1] * PLATE[1], 0.0))
            seen.append((x + 0.5 * corner[0] * BLOCK[0], y + 0.5 * corner[1] * BLOCK[1], PLATE[2] + scale * value))
    heights = require_heights(columns, values, scale)

    for record, height in zip(records, heights):
        record["height of the block above its plate"] = round(height, 6)
    stage.computed.update({
        "radius R_* of every ring, by the closed form (16) at Lk = 0": radius,
        "modulus r_0 of every field, by the closed form (16) at Lk = 0": modulus,
        "spacing h of the rings of a stack": SPACING, "height of the lowest ring above the floor": LIFT,
        "groups": records, "drawn height per unit of mutual energy per loop (SCALE)": round(scale, 9),
        "drawn length of a vector of modulus one": LENGTH, "radius of the tube": TUBE, **clear})

    stage.camera(azimuth=AZIMUTH, elevation=ELEVATION, fit=np.array(seen), lens=LENS, margin=MARGIN, room=ROOM)
    for group, name in zip(made, NAMES):
        stage.label(name, (stage.project((group["axis"], 0.0, 0.0))[0], NAMES_Y), va="baseline")
    bare = made[0]["plate"]
    stage.label("none", (bare[0], bare[1], PLATE[2]), offset=(0, 22), va="bottom", leader=True,
                size=common.SMALL_PT)
    middle = made[1]
    stage.label("extra energy per strand\nfrom the other strands",
                (middle["plate"][0] - 0.25 * BLOCK[0], middle["plate"][1] - 0.5 * BLOCK[1],
                 PLATE[2] + heights[1]), offset=(-14, 34), va="bottom", leader=True, size=common.SMALL_PT)
    stage.label(FOOTER, (0.5, FOOTER_Y), va="bottom")
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
