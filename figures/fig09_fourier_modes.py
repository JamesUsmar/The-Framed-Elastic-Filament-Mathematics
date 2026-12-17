"""Figure 9: the moves of the ring that cost no energy, and the three groups of its deformations (Sections 4.1, 4.4).

What it is for: a rendered model of eight copies of the circular equilibrium with Lk = 0 of Theorem 4.1, the ring,
in two rows of four. Each copy has been moved or deformed, and a thin frosted circle marks the ring as it was; where
the curve itself has not moved, in the fourth and the sixth picture, that circle lies inside the tube. The ring is
drawn with its arrows upright, theta = pi/2 in the frame (e1, e2) of ``figures/geometry.py``: that is the field of
the theorem turned through a quarter turn about the tangent, a rotation of v by a fixed angle in the normal plane,
under which every term of F_C is invariant (Section 2).

The upper row, in grey, shows the moves that leave the energy as it was. Each is applied to the curve and its arrows
together as an exact symmetry of F_C: a slide, which is a translation in the ring's plane; a lift, a translation
along its axis; a tilt, a rotation about a level axis through its centre; and a turn of the arrow, every arrow
turned through one angle about the tangent. The turn drawn is the quarter turn that brings the upright arrows back
to the field of the theorem, v = r_0 e1, so that the fourth picture is the equilibrium as Theorem 4.1 writes it.
These are the six directions that the slice Sigma of equation (32) removes, two slides, one lift, two tilts and one
turn (step (iv) of the proof of Proposition 4.5), which is why the slide and the tilt are lettered "two directions";
the two slides and the two tilts are the four geometric modes with n = 1, which the proof of Theorem 4.1 finds to be
exact rigid-motion zero modes.

The lower row, in blue and orange, shows examples from the three blocks into which Theorem 4.1, item 2, splits the
second variation, one from each of the first two and two from the third. They are drawn in the chart of equation
(31) about the upright ring, gamma = R_*((1 + u) cos phi, (1 + u) sin phi, w) and
v = (r_0 + rho)(cos(pi/2 + theta) e1 + sin(pi/2 + theta) e2): the homogeneous mode n = 0, the ring larger and its
arrows longer (u and rho constant); the internal amplitude modes n >= 1, shown for n = 1, the arrow's size varying
round the ring (rho = A cos phi); and the geometric bending-writhe modes n >= 2, shown for n = 2 twice, a bend in the
ring's plane (u = A cos 2 phi) and a bend out of it (w = A cos 2 phi). In the last the arrow's angle follows the
curve as eliminating delta theta prescribes: for Lk = 0 the angle enters the second variation only through
psi = theta + w, so theta = -w is drawn.

What is to scale and what is not: this is a schematic, and nothing in it is to be measured. The eight pictures are
examples on the ring with Lk = 0. The amounts of the moves and the amplitudes of the deformations are exaggerated so
that they can be seen, and the thickness of the tubes, the number of arrows, the drawn length of a vector of modulus
one, the side from which the camera looks and the places of the pictures are chosen for illustration. The camera
has a long lens, so that the eight rings are seen at nearly one scale. Each row has its heading at the left, set on
its side beside a thin rule. Nothing in the picture says which deformations are unstable, and no energy is lettered.

Sources: the statements illustrated are the paper's own (the invariances of Section 2, Theorem 4.1 and Proposition
4.5); no cited work is drawn on.

What it reads: ``results/circle.json``, the entry ``table1`` for Lk = 0 (the radius ``R``, the modulus ``r0`` and
the energy ``E``) and the entry ``lambda``; and ``params/model.json`` (through ``common``) for the coefficients
alpha_T, alpha_K, alpha_theta and lambda.
What it writes: ``figures/fig09_fourier_modes.jpg``, ``.blend`` and ``.json``; the record holds the ring as it was
read (its radius, its modulus and its energy E_0), the energy of each of the eight configurations less E_0, that of
the undisturbed ring less E_0 and that of the last picture with the arrow's angle left as it was, the six integrals
of equation (32) for each configuration, the amounts and amplitudes drawn, the drawn length of a vector of modulus
one, the place of the camera and the scales at which it sees the rings, the row headings, and the least spaces left
between the models and the floor, between the pictures and about the lettering.

Guards (each stops the script and nothing is written): those of ``figures/studio.py`` and of ``figures/common.py``
on the result read, and
* the ring drawn is the row Lk = 0 of Table 1, computed at the lambda of the parameter record, and its radius and
  modulus agree with the closed form (16), ``filament.circle.equilibrium`` (``require_ring``);
* the undisturbed ring is the round circle of radius R_* in a level plane with every arrow upright and of modulus
  r_0, and that field is the field of Theorem 4.1 for Lk = 0, v = r_0 e1, turned through a quarter turn about the
  tangent (``require_upright``); the fourth picture shows the theorem's field itself (``require_theorem``);
* every field handed to the studio is normal to its curve (``geometry.require_normal``, in ``weighed``);
* the energy G, which is F_C at alpha_ex = 0, is computed for each configuration as it is drawn, from its geometry
  alone, by ``geometry.length``, ``geometry.curvature`` and ``geometry.covariant_derivative`` and without the chart
  (``energy``), and the undisturbed ring has G = E_0, the energy read, to 1e-6 (``require_rest``);
* each of the four grey configurations has G = E_0 to 1e-6 (``require_free``), and is the undisturbed ring moved as
  its lettering says: shifted by one level vector, shifted by one vertical vector, turned about a level axis through
  its centre, or left in place with every arrow turned through the angle ``TURN`` (``require_moved``);
* each of the four coloured configurations has G greater than E_0 by more than 1e-3 (``require_cost``);
* in the last picture the energy with theta = -w is lower than with theta = 0 at the same w, which is what
  eliminating delta theta means (``require_eliminated``);
* each grey move leaves the slice of equation (32) in the integrals that belong to it and in no other, two for a
  slide, one for a lift, two for a tilt and one for a turn, and each coloured deformation lies in the slice, all six
  integrals being zero (``require_slice``);
* each coloured deformation is the single Fourier mode that its lettering says, in the coordinates of its block
  (``require_mode``);
* nothing drawn reaches the floor (``require_above_floor``);
* the camera sees the eight rings at one scale, to within one part in twenty (``require_one_scale``);
* in the photograph no picture runs into another (``require_apart``), and no lettering or rule runs into other
  lettering, into a model or out of the picture (``require_clear_lettering``).

How it is run: ``python figures/fig09_fourier_modes.py`` from the repository's root; with ``FILAMENT_RENDER=draft``
it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

from typing import Callable

import numpy as np
from matplotlib import patheffects
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath

import common
import geometry
import studio

from filament import circle

RESULT = "circle.json"       # the result file read
LK = 0                       # the linking number of the ring drawn
UPRIGHT = np.pi / 2          # the angle of the undisturbed arrows in the frame (e1, e2): along e2, the vertical
POINTS = 480                 # points of each curve
ARROWS = 20                  # arrows drawn along each curve
# Lengths of the model, in radii of the ring.
TUBE = 0.055                 # the radius of the tube
REFERENCE = 0.028            # the radius of the frosted circle that marks the ring as it was
FROST = 0.50                 # how nearly opaque the frosted circle is
LENGTH = 0.55                # the drawn length of a vector of modulus one (v has no unit of length of its own)
SHAFT = 0.024                # the radius of the shaft of an arrow of modulus one
HEAD = 2.6                   # the radius of an arrow's head, in radii of its shaft
HEIGHT = 0.60                # the height of the undisturbed ring above the floor
PITCH = (2.70, 5.20)         # from one picture to the next across the photograph, and from one row to the other
# The moves of the upper row, exaggerated so that they can be seen. Directions are in degrees from phi = 0.
SLIDE = (0.45, -60.0)        # the slide: how far, and in which direction of the ring's plane
LIFT = 0.45                  # the lift along the ring's axis
TILT = (22.0, 40.0)          # the tilt: its angle in degrees, and the direction of its level axis
TURN = -90.0                 # the turn of every arrow about the tangent, in degrees: back to the theorem's v = r_0 e1
# The deformations of the lower row, in the chart of equation (31), exaggerated so that they can be seen.
GROW = (0.22, 0.40)          # n = 0: the constants u and rho
VARY = 0.50                  # the amplitude modes, n = 1: rho = VARY cos(phi)
OVAL = 0.22                  # the bending modes, n = 2, in the plane: u = OVAL cos(2 phi)
SADDLE = 0.30                # the bending modes, n = 2, out of the plane: w = SADDLE cos(2 phi), theta = -w
# The photograph and its lettering.
AZIMUTH, ELEVATION, LENS = -25.0, 38.0, 300.0    # the camera: degrees round the model and above it, and its long lens
ROOM = (0.060, 0.025, 0.105, 0.015)      # the parts of the picture kept free at its left, right, bottom and top
MARGIN = 1.03                # the camera's margin about the model
ASPECT = 1.7                 # the width of the picture over its height
HEADINGS = ("cost no energy", "change the shape")        # the headings of the upper and of the lower row
HEADING, RULE = 11.0, 20.5   # a heading, set on its side, and the rule beside its row: points from the picture's left
DROP = 13.5                  # from the lowest point of a row of models to the baseline of its lettering, in points
LEADING = 12.5               # from one baseline of the lettering to the next, in points
OVER = 4.0                   # how far a row's rule reaches beyond its models and below its lettering, in points
PAD = 4.0                    # the clear space kept about every piece of lettering, in points
CLEAR = 8.0                  # the least distance between the centre lines of two pictures in the photograph: points
# How nearly what is said to hold must hold.
FREE = 1e-6                  # an energy that is said not to change
COST = 1e-3                  # the least rise of an energy that is said to change
CLOSED_FORM = 1e-9           # the numbers read against the closed form (16)
EXACT = 1e-9                 # for what is said to be equal or zero
PRESENT = 1e-3               # the least size of what is said to be there
ONE_SCALE = 0.05             # how nearly the camera must see the eight rings at one scale

SLICE = ("u cos", "u sin", "w cos", "w sin", "w", "theta")      # the six integrals of equation (32), in their order


def page() -> np.ndarray:
    """The width and the height of the printed picture, in printer's points."""
    return np.array([common.TEXT_WIDTH_IN * 72, common.TEXT_WIDTH_IN * 72 / ASPECT])


def require_ring(result: dict, model: dict) -> tuple[float, float, float]:
    """Stop unless the result has the ring with Lk = 0 at the declared lambda and it is the closed form (16).

    Returns the radius R_*, the modulus r_0 and the energy E_0 that the result gives.
    """
    if str(LK) not in result["table1"]:
        raise common.FigureError(f"results/{RESULT} has no row of Table 1 for Lk = {LK}")
    if abs(result["lambda"] - model["lambda"]) > EXACT:
        raise common.FigureError(f"results/{RESULT} was computed at lambda = {result['lambda']}, and the parameter "
                                 f"record has lambda = {model['lambda']}")
    row = result["table1"][str(LK)]
    radius, modulus, energy_read = float(row["R"]), float(row["r0"]), float(row["E"])
    c = circle.Coefficients(model["alpha_T"], model["alpha_K"], model["alpha_theta"])
    try:
        exact = circle.equilibrium(c, LK, model["lambda"])
    except common.GuardError as error:
        raise common.FigureError(str(error)) from error
    off = max(abs(radius - exact[0]), abs(modulus - exact[1]))
    if not off <= CLOSED_FORM:
        raise common.FigureError(f"the radius and the modulus of results/{RESULT} for Lk = {LK} differ from the "
                                 f"closed form (16) by {off:.2e}")
    return radius, modulus, energy_read


def ring() -> dict:
    """The ring with Lk = 0: its radius, modulus and energy, read from the results once ``require_ring`` has passed."""
    model = common.model()
    radius, modulus, energy_read = require_ring(common.result(RESULT), model)
    return {"radius": radius, "modulus": modulus, "energy": energy_read, "model": model}


def energy(curve: np.ndarray, field: np.ndarray, model: dict) -> float:
    """G, the functional F_C of equation (4) at alpha_ex = 0, of a curve and its normal field, from their geometry.

    G = alpha_T L + alpha_K int |K|^2 ds + alpha_theta int |nabla_s^perp v|^2 ds + (lambda / 4) int (|v|^2 - 1)^2 ds.
    The length, the curvature vector and the covariant derivative are those of ``figures/geometry.py``, which take
    the points of the curve and the vectors of the field and know nothing of the chart of equation (31); the
    integrals over arc length are sums over the points, which are exact to rounding for the smooth closed curves
    drawn here.
    """
    _, speed = geometry.tangent(curve)
    step = speed * 2 * np.pi / len(curve)
    bending = float((geometry.curvature(curve) ** 2).sum(1) @ step)
    turning = float((geometry.covariant_derivative(curve, field) ** 2).sum(1) @ step)
    size = float((((np.asarray(field, dtype=float) ** 2).sum(1) - 1.0) ** 2) @ step)
    return (model["alpha_T"] * geometry.length(curve) + model["alpha_K"] * bending + model["alpha_theta"] * turning
            + 0.25 * model["lambda"] * size)


def bearing(degrees: float) -> np.ndarray:
    """The level unit vector at the given angle, in degrees, anticlockwise from the direction phi = 0 of the chart."""
    return np.array([np.cos(np.radians(degrees)), np.sin(np.radians(degrees)), 0.0])


def rotation(axis: np.ndarray, angle: float) -> np.ndarray:
    """The matrix of the rotation through an angle, in radians, about an axis through the origin (Rodrigues)."""
    k = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    cross = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3) + np.sin(angle) * cross + (1 - np.cos(angle)) * cross @ cross


def deformed(base: dict, u=0.0, w=0.0, rho=0.0, theta=0.0) -> tuple[np.ndarray, np.ndarray]:
    """The curve and the field of equation (31) about the upright ring, for arrays or constants u, w, rho and theta.

    gamma = R_*((1 + u) cos phi, (1 + u) sin phi, w) and v = (r_0 + rho)(cos(pi/2 + theta) e1 + sin(pi/2 + theta) e2)
    in the frame of Theorem 4.1; with all four zero it is the undisturbed ring with its arrows upright.
    """
    curve = geometry.chart(base["radius"], u, w, n=POINTS)
    return curve, geometry.normal_field(curve, base["modulus"] + rho, UPRIGHT + theta)


def carried(curve: np.ndarray, field: np.ndarray, turn: np.ndarray,
            shift: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """A rigid motion of a curve and its field: the points turned about the origin and shifted, the arrows turned."""
    return curve @ turn.T + shift, field @ turn.T


def turned(curve: np.ndarray, field: np.ndarray, angle: float) -> tuple[np.ndarray, np.ndarray]:
    """Every arrow turned through one angle, in radians, about the tangent in its normal plane; the curve stays."""
    unit, _ = geometry.tangent(curve)
    return curve.copy(), np.cos(angle) * field + np.sin(angle) * np.cross(unit, field)


def pictures(base: dict) -> list[dict]:
    """The eight configurations about the ring's axis, each with its lettering, its place and what the guards expect.

    ``removed`` names the integrals of equation (32) that a move makes non-zero, by their places in ``SLICE`` (none
    for a deformation, which lies in the slice); ``mode``, ``least`` and ``parts`` give the Fourier mode drawn, the
    least mode of its block and the coordinates of the chart in which it lies. ``left`` is the bend out of the
    plane with the arrow's angle left as it was in the frame, with which ``require_eliminated`` compares it.
    """
    radius = base["radius"]
    phi = geometry.angles(POINTS)
    rest = deformed(base)
    still, nowhere = np.eye(3), np.zeros(3)
    saddle = SADDLE * np.cos(2 * phi)
    return [
        {"name": "slide", "words": "slide (two directions)", "row": 0, "column": 0, "removed": (0, 1),
         "state": carried(*rest, still, SLIDE[0] * radius * bearing(SLIDE[1]))},
        {"name": "lift", "words": "lift", "row": 0, "column": 1, "removed": (4,),
         "state": carried(*rest, still, np.array([0.0, 0.0, LIFT * radius]))},
        {"name": "tilt", "words": "tilt (two directions)", "row": 0, "column": 2, "removed": (2, 3),
         "state": carried(*rest, rotation(bearing(TILT[1]), np.radians(TILT[0])), nowhere)},
        {"name": "turn the arrow", "words": "turn the arrow", "row": 0, "column": 3, "removed": (5,),
         "state": turned(*rest, np.radians(TURN))},
        {"name": "grow or shrink", "words": "grow or shrink", "row": 1, "column": 0, "removed": (),
         "mode": 0, "least": 0, "parts": ("u", "rho"), "state": deformed(base, u=GROW[0], rho=GROW[1])},
        {"name": "the arrow's size varies", "words": "the arrow's size varies", "row": 1, "column": 1, "removed": (),
         "mode": 1, "least": 1, "parts": ("rho",), "state": deformed(base, rho=VARY * np.cos(phi))},
        {"name": "bend in the plane", "words": "bend in the plane", "row": 1, "column": 2, "removed": (),
         "mode": 2, "least": 2, "parts": ("u",), "state": deformed(base, u=OVAL * np.cos(2 * phi))},
        {"name": "bend out of the plane", "words": "bend out of the plane", "row": 1, "column": 3, "removed": (),
         "mode": 2, "least": 2, "parts": ("w", "theta"), "state": deformed(base, w=saddle, theta=-saddle),
         "left": deformed(base, w=saddle)},
    ]


def block(picture: dict) -> str:
    """The second line under a deformation: the Fourier modes of its block, as Theorem 4.1 numbers them."""
    return "$n = 0$" if picture["least"] == 0 else rf"$n \geq {picture['least']}$"


def theorem_field(base: dict) -> np.ndarray:
    """The field of Theorem 4.1 on the undisturbed circle for Lk = 0: v = r_0 e1 in the frame of ``geometry``."""
    return geometry.normal_field(deformed(base)[0], base["modulus"], LK * geometry.angles(POINTS))


def require_upright(base: dict) -> None:
    """Stop unless the undisturbed ring stands upright, a quarter turn from the field of Theorem 4.1.

    The curve must be the round circle of radius R_* in a level plane about the axis, every arrow must stand upright
    with the modulus r_0, and the field of the theorem, turned through a quarter turn about the tangent, must be
    that upright field.
    """
    curve, field = deformed(base)
    radius, modulus = base["radius"], base["modulus"]
    quarter = turned(curve, theorem_field(base), np.pi / 2)[1]
    off = {"the round and level circle": max(float(np.abs(np.hypot(curve[:, 0], curve[:, 1]) - radius).max()),
                                             float(np.abs(curve[:, 2]).max())),
           "the upright field": float(np.abs(field - modulus * np.array([0.0, 0.0, 1.0])).max()),
           "the quarter turn from the theorem's field": float(np.abs(quarter - field).max())}
    worst = max(off, key=off.get)
    if not all(value <= EXACT for value in off.values()):
        raise common.FigureError("the undisturbed ring is not drawn upright, as the field of Theorem 4.1 turned "
                                 f"through a quarter turn: {worst} is off by {off[worst]:.2e}")


def require_theorem(made: list[dict], base: dict) -> None:
    """Stop unless the picture "turn the arrow" shows the field of Theorem 4.1 itself, v = r_0 e1 on the circle."""
    shown = next(picture["state"][1] for picture in made if picture["name"] == "turn the arrow")
    off = float(np.abs(shown - theorem_field(base)).max())
    if not off <= EXACT:
        raise common.FigureError("the turn drawn does not bring the upright arrows to the field of Theorem 4.1, "
                                 f"v = r_0 e1: the fourth picture is off by {off:.2e}")


def require_rest(base: dict) -> float:
    """Stop unless the undisturbed ring has the energy read, G = E_0, to FREE; returns G less E_0."""
    curve, field = deformed(base)
    geometry.require_normal(curve, field)
    excess = energy(curve, field, base["model"]) - base["energy"]
    if not abs(excess) <= FREE:
        raise common.FigureError(f"the undisturbed ring has G - E_0 = {excess:.3e}, where results/{RESULT} gives "
                                 f"E_0 = {base['energy']:.9f}")
    return excess


def require_moved(picture: dict, base: dict) -> None:
    """Stop unless a grey configuration is the undisturbed ring moved as its lettering says.

    A slide shifts every point by one level vector and a lift by one vertical vector, the arrows staying as they
    were. A tilt turns the ring and its arrows about a level axis through the centre: the turn is read from where
    the points phi = 0 and phi = pi/2 and the arrow at phi = 0 have gone, it must be a rotation whose axis has no
    vertical part, and it must carry every point and every arrow. A turn of the arrow leaves the curve where it
    was and turns every arrow, without change of length, through the angle TURN about the tangent from where it
    stood, in the sense in which ``turned`` counts it.
    """
    (curve, field), (rest, upright) = picture["state"], deformed(base)
    name, radius, modulus = picture["name"], base["radius"], base["modulus"]
    shift = curve - rest
    if name == "slide":
        off = max(float(np.ptp(shift, axis=0).max()), float(np.abs(shift[:, 2]).max()),
                  float(np.abs(field - upright).max()))
        there = float(np.linalg.norm(shift[0])) / radius
    elif name == "lift":
        off = max(float(np.ptp(shift, axis=0).max()), float(np.abs(shift[:, :2]).max()),
                  float(np.abs(field - upright).max()))
        there = float(abs(shift[0, 2])) / radius
    elif name == "tilt":
        turn = np.stack([curve[0] / radius, curve[POINTS // 4] / radius, field[0] / modulus], axis=1)
        off = max(float(np.abs(turn @ turn.T - np.eye(3)).max()), abs(float(np.linalg.det(turn)) - 1.0),
                  abs(float(turn[1, 0] - turn[0, 1])), float(np.abs(curve - rest @ turn.T).max()),
                  float(np.abs(field - upright @ turn.T).max()))
        there = float(np.linalg.norm(turn[:2, 2]))
    elif name == "turn the arrow":
        unit, _ = geometry.tangent(rest)
        cosine = (field * upright).sum(1) / modulus ** 2
        sine = (field * np.cross(unit, upright)).sum(1) / modulus ** 2
        off = max(float(np.abs(shift).max()), float(np.abs(cosine - np.cos(np.radians(TURN))).max()),
                  float(np.abs(sine - np.sin(np.radians(TURN))).max()),
                  float(np.abs(np.linalg.norm(field, axis=1) - modulus).max()))
        there = float(1.0 - cosine.max())
    else:
        raise common.FigureError(f"the figure has no move called {name!r}")
    if not (off <= EXACT and there > PRESENT):
        raise common.FigureError(f"'{name}' is not the undisturbed ring moved as its lettering says: it is off by "
                                 f"{off:.2e}, and the move itself measures {there:.2e}")


def coordinates(curve: np.ndarray, field: np.ndarray, base: dict) -> dict[str, np.ndarray]:
    """The coordinates of equation (31) of a configuration about the upright ring, with the polar angle of each point.

    ``polar`` is the angle of a point about the ring's axis, ``u`` its distance from the axis in radii of the ring
    less one, ``w`` its height in radii, ``rho`` the modulus of the arrow less r_0, and ``theta`` the angle of the
    arrow in the frame (e1, e2) of the curve less a quarter turn, between -pi and pi.
    """
    polar = np.unwrap(np.arctan2(curve[:, 1], curve[:, 0]))
    _, e1, e2 = geometry.paper_frame(curve)
    angle = np.arctan2((field * e2).sum(1), (field * e1).sum(1)) - UPRIGHT
    return {"polar": polar, "u": np.hypot(curve[:, 0], curve[:, 1]) / base["radius"] - 1.0,
            "w": curve[:, 2] / base["radius"], "rho": np.linalg.norm(field, axis=1) - base["modulus"],
            "theta": (angle + np.pi) % (2 * np.pi) - np.pi}


def slice_integrals(found: dict[str, np.ndarray], name: str) -> np.ndarray:
    """The six integrals of equation (32) for the coordinates of a configuration, in the order of ``SLICE``.

    Equation (32) integrates over the polar angle. A moved ring is not parametrised by its polar angle, so each
    integral is taken over the curve's own parameter by a change of variables, as step (iv) of the proof of
    Proposition 4.5 does. Stops if the polar angle does not increase all the way round, where the chart of
    equation (31) does not describe the curve.
    """
    polar = found["polar"]
    rate = 1.0 + geometry.deriv(polar - geometry.angles(len(polar)))
    if not rate.min() > 0:
        raise common.FigureError(f"'{name}': the chart of equation (31) does not describe the curve, whose polar "
                                 "angle does not increase all the way round")
    step = rate * 2 * np.pi / len(polar)
    cosine, sine = np.cos(polar), np.sin(polar)
    return np.array([(found["u"] * cosine) @ step, (found["u"] * sine) @ step, (found["w"] * cosine) @ step,
                     (found["w"] * sine) @ step, found["w"] @ step, found["theta"] @ step])


def require_slice(picture: dict) -> None:
    """Stop unless a move leaves the slice of equation (32) only as its lettering says, and a deformation lies in it.

    A move must make at least one of the integrals that belong to it non-zero and leave every other at zero; a
    deformation must leave all six at zero.
    """
    found, allowed = picture["integrals"], picture["removed"]
    for place, value in enumerate(found):
        if place not in allowed and not abs(value) <= EXACT:
            raise common.FigureError(f"'{picture['name']}': the integral of {SLICE[place]} in equation (32) should "
                                     f"be zero and is {value:.2e}")
    if allowed and not max(abs(found[place]) for place in allowed) > PRESENT:
        raise common.FigureError(f"'{picture['name']}' is lettered as a move that the slice of equation (32) "
                                 "removes, and it does not leave the slice")


def require_mode(picture: dict, found: dict[str, np.ndarray]) -> None:
    """Stop unless a deformation is the one Fourier mode that its lettering says, in the coordinates of its block.

    The curve must be parametrised by its polar angle, as the chart of equation (31) is; the coordinates named in
    ``parts`` must consist of the mode drawn and of nothing else, the others must vanish, and the mode drawn must
    belong to the block lettered: n = 0 for the homogeneous mode, n >= 1 and n >= 2 for the other two.
    """
    name, mode, least = picture["name"], picture["mode"], picture["least"]
    if not (mode == 0 if least == 0 else mode >= least):
        raise common.FigureError(f"'{name}' draws the mode n = {mode}, which is not in the block lettered")
    if not float(np.abs(found["polar"] - geometry.angles(POINTS)).max()) <= EXACT:
        raise common.FigureError(f"'{name}' is not parametrised by its polar angle")
    for key in ("u", "w", "rho", "theta"):
        weights = np.abs(np.fft.rfft(found[key])) / POINTS
        drawn_mode = float(weights[mode])
        weights[mode] = 0.0
        if not weights.max() <= EXACT:
            raise common.FigureError(f"'{name}': the coordinate {key} has a Fourier mode other than n = {mode}")
        if (key in picture["parts"]) != (drawn_mode > PRESENT):
            raise common.FigureError(f"'{name}': the coordinate {key} is not as the block lettered has it")


def charted(base: dict) -> list[dict]:
    """The eight configurations with their integrals of equation (32), once the guards on what they are have passed."""
    made = pictures(base)
    for picture in made:
        found = coordinates(*picture["state"], base)
        picture["integrals"] = slice_integrals(found, picture["name"])
        require_slice(picture)
        if picture["row"] == 0:
            require_moved(picture, base)
        else:
            require_mode(picture, found)
    return made


def level() -> tuple[np.ndarray, np.ndarray]:
    """The two level directions of the photograph: across it from left to right, and away from the camera."""
    turn = np.radians(AZIMUTH)
    return np.array([np.cos(turn), np.sin(turn), 0.0]), np.array([-np.sin(turn), np.cos(turn), 0.0])


def place(made: list[dict], base: dict) -> float:
    """Give each picture its centre in the two rows of four, and return the radius of the whole model.

    The rows run across the photograph, the upper row behind the lower, and every undisturbed ring is held at
    HEIGHT above the floor.
    """
    across, away = level()
    radius = base["radius"]
    for picture in made:
        picture["centre"] = (((picture["column"] - 1.5) * PITCH[0] * across + (0.5 - picture["row"]) * PITCH[1] * away)
                             * radius + np.array([0.0, 0.0, HEIGHT * radius]))
    return float(np.hypot(1.5 * PITCH[0], 0.5 * PITCH[1]) * radius + 1.5 * radius)


def drawn(picture: dict, base: dict) -> dict[str, np.ndarray]:
    """What is handed to the studio for a picture: its curve, its field, its arrows and the ring as it was.

    Each configuration is set down by a shift that carries the curve, its arrows and the ring as it was together,
    so that the point midway between the middle of the ring as it was and the middle of the ring as it is stands
    over the picture's centre. A shift changes neither its energy nor its Fourier mode.
    """
    (curve, field), rest = picture["state"], deformed(base)[0]
    midway = 0.5 * (curve.mean(0) + rest.mean(0)) * np.array([1.0, 1.0, 0.0])
    origin = picture["centre"] - midway
    curve = curve + origin
    chosen = np.arange(0, POINTS, POINTS // ARROWS)
    return {"curve": curve, "field": field, "starts": curve[chosen],
            "vectors": LENGTH * base["radius"] * field[chosen], "reference": rest + origin}


def require_free(name: str, excess: float) -> None:
    """Stop unless a move of the upper row leaves the energy as it was: G = E_0 to FREE."""
    if not abs(excess) <= FREE:
        raise common.FigureError(f"'{name}' is lettered as costing no energy, and its energy differs from E_0 by "
                                 f"{excess:.3e}")


def require_cost(name: str, excess: float) -> None:
    """Stop unless a deformation of the lower row raises the energy: G greater than E_0 by more than COST."""
    if not excess > COST:
        raise common.FigureError(f"'{name}' is lettered as changing the shape, and its energy is above E_0 by "
                                 f"{excess:.3e} only")


def require_eliminated(picture: dict, base: dict) -> float:
    """Stop unless the bend out of the plane costs less with theta = -w than with theta = 0 at the same w.

    Returns the energy, less E_0, of the same curve with the arrow's angle left as it was in the frame.
    """
    curve, field = picture["left"]
    geometry.require_normal(curve, field)
    if not float(np.abs(curve - picture["state"][0]).max()) <= EXACT:
        raise common.FigureError(f"'{picture['name']}': the two fields compared do not stand on the same curve")
    left = energy(curve, field, base["model"]) - base["energy"]
    if not picture["excess"] < left - COST:
        raise common.FigureError(f"'{picture['name']}': with theta = -w the energy is {picture['excess']:.6f} above "
                                 f"E_0, which is not lower than the {left:.6f} with theta = 0")
    return left


def weighed(made: list[dict], shapes: list[dict], base: dict) -> None:
    """Give each picture the energy of what is drawn for it, less E_0, once the guards on the energies have passed."""
    for picture, shape in zip(made, shapes):
        geometry.require_normal(shape["curve"], shape["field"])
        picture["excess"] = energy(shape["curve"], shape["field"], base["model"]) - base["energy"]
        if picture["row"] == 0:
            require_free(picture["name"], picture["excess"])
        else:
            require_cost(picture["name"], picture["excess"])
        if "left" in picture:
            picture["left excess"] = require_eliminated(picture, base)


def require_above_floor(shapes: list[dict], base: dict) -> float:
    """Stop unless every tube and every arrow is clear of the floor z = 0; returns the least height of a centre line."""
    radius = base["radius"]
    lowest = min(float(shape["curve"][:, 2].min()) for shape in shapes)
    tips = min(float((shape["starts"] + shape["vectors"])[:, 2].min()) for shape in shapes)
    if not (lowest > TUBE * radius and tips > HEAD * SHAFT * radius):
        raise common.FigureError(f"something reaches the floor: the lowest centre line is at {lowest:.3f} and the "
                                 f"lowest tip of an arrow at {tips:.3f}")
    return lowest


def seen(stage: studio.Stage, shape: dict) -> np.ndarray:
    """Where the camera sees a picture's tube, arrows and frosted circle: points of the page, in printer's points."""
    along = np.linspace(0.0, 1.0, 5)[:, None, None]
    shafts = (shape["starts"][None] + along * shape["vectors"][None]).reshape(-1, 3)
    points = np.concatenate([shape["curve"][::4], shape["reference"][::4], shafts])
    return np.array([stage.project(point) for point in points]) * page()


def require_one_scale(stage: studio.Stage, shapes: list[dict]) -> list[float]:
    """Stop unless the camera sees the eight rings at one scale, to within ONE_SCALE; returns the eight scales.

    The scale of a picture is half the width that its frosted circle takes in the photograph: the printer's points
    of the page that go to one radius of the ring.
    """
    scales = []
    for shape in shapes:
        across = np.array([stage.project(point)[0] for point in shape["reference"][::4]]) * page()[0]
        scales.append(0.5 * float(np.ptp(across)))
    spread = (max(scales) - min(scales)) / min(scales)
    if not (min(scales) > 0 and spread <= ONE_SCALE):
        raise common.FigureError(f"the camera sees the rings at scales that differ by {spread:.1%}, more than "
                                 f"{ONE_SCALE:.0%}")
    return scales


def require_apart(views: list[np.ndarray]) -> float:
    """Stop unless no picture runs into another in the photograph; returns the least distance between two, in points."""
    least = np.inf
    for i, first in enumerate(views):
        for second in views[i + 1:]:
            gaps = np.linalg.norm(first[:, None, :] - second[None, :, :], axis=2)
            least = min(least, float(gaps.min()))
    if not least >= CLEAR:
        raise common.FigureError(f"two pictures come within {least:.1f} points of each other in the photograph, "
                                 f"less than {CLEAR:.0f}")
    return least


def ink(text: str, size: float, weight: str = "normal") -> tuple[float, float, float]:
    """The width of a piece of lettering in the paper's face, and its reach below and above its baseline, in points."""
    common.style()
    box = TextPath((0, 0), text, size=size, prop=FontProperties(family=common.LETTERING, weight=weight)).get_extents()
    return float(box.width), float(-box.y0), float(box.y1)


def lettering(stage: studio.Stage, made: list[dict], views: list[np.ndarray]) -> list[dict]:
    """The lettering of the figure, each piece with its place on the page in printer's points.

    Under every picture stand its words, centred under the picture's centre, and under a deformation the modes of
    its block as well; the baselines of a row hang DROP below the lowest point of its models. At the left of each
    row stands its heading, set on its side about the middle of the row, with a rule beside it that runs from the
    top of the row's models to the foot of its lettering (``rule`` gives the two ends of that rule). ``of`` names
    the block to which a piece belongs.
    """
    width = page()[0]
    pieces = []
    for row, words in enumerate(HEADINGS):
        members = [i for i, picture in enumerate(made) if picture["row"] == row]
        low = min(float(views[i][:, 1].min()) for i in members)
        high = max(float(views[i][:, 1].max()) for i in members)
        foot = low
        for i in members:
            x = stage.project(made[i]["centre"])[0] * width
            lines = [made[i]["words"]] + ([block(made[i])] if "mode" in made[i] else [])
            for k, text in enumerate(lines):
                pieces.append({"text": text, "x": x, "y": low - DROP - k * LEADING, "ha": "center",
                               "size": common.BASE_PT, "weight": "normal", "of": made[i]["name"]})
                foot = min(foot, pieces[-1]["y"])
        rule = (foot - OVER, high + OVER)
        pieces.append({"text": words, "x": HEADING, "y": 0.5 * (rule[0] + rule[1]), "ha": "center",
                       "size": common.BASE_PT, "weight": "bold", "of": f"row {row}", "rule": rule})
    return pieces


def boxed(piece: dict) -> tuple[float, float, float, float]:
    """The box that the ink of a piece of lettering takes on the page: its left, bottom, right and top, in points.

    A heading is set on its side, reading upwards, about its place; the other pieces stand on their baselines.
    """
    wide, below, above = ink(piece["text"], piece["size"], piece["weight"])
    if "rule" in piece:
        return (piece["x"] - 0.5 * (below + above), piece["y"] - 0.5 * wide,
                piece["x"] + 0.5 * (below + above), piece["y"] + 0.5 * wide)
    left = piece["x"] - (0.5 * wide if piece["ha"] == "center" else 0.0)
    return left, piece["y"] - below, left + wide, piece["y"] + above


def require_clear_lettering(pieces: list[dict], views: list[np.ndarray]) -> float:
    """Stop unless every piece of lettering is clear of the others, of the models and of the picture's edges.

    Each piece is taken as the box of its ink, and each rule as a box of no width, with PAD of clear space about
    it; a heading and its own rule may stand closer. Returns the least distance, in points, from a point of a model
    to the ink of a piece or to a rule.
    """
    marks = [(piece["text"], piece["of"], boxed(piece)) for piece in pieces]
    marks += [(f"the rule of {piece['text']!r}", piece["of"], (RULE, piece["rule"][0], RULE, piece["rule"][1]))
              for piece in pieces if "rule" in piece]
    width, height = page()
    for text, _, (left, bottom, right, top) in marks:
        if not (left >= PAD and right <= width - PAD and bottom >= PAD and top <= height - PAD):
            raise common.FigureError(f"the lettering {text!r} runs out of the picture")
    for i, (text, of, first) in enumerate(marks):
        for other, its, second in marks[i + 1:]:
            if of != its and (first[0] - PAD < second[2] and second[0] - PAD < first[2]
                              and first[1] - PAD < second[3] and second[1] - PAD < first[3]):
                raise common.FigureError(f"the lettering {text!r} runs into {other!r}")
    points = np.concatenate(views)
    least = np.inf
    for text, _, (left, bottom, right, top) in marks:
        outside = np.maximum(np.maximum(left - points[:, 0], points[:, 0] - right), 0.0)
        beyond = np.maximum(np.maximum(bottom - points[:, 1], points[:, 1] - top), 0.0)
        gap = float(np.hypot(outside, beyond).min())
        if not gap >= PAD:
            raise common.FigureError(f"the lettering {text!r} comes within {gap:.1f} points of a model")
        least = min(least, gap)
    return least


def headings(pieces: list[dict]) -> Callable:
    """What ``stage.overlay`` is to draw over the picture: the two row headings on their sides, and their rules."""
    width, height = page()
    halo = [patheffects.withStroke(linewidth=2.4, foreground="white", alpha=0.8)]

    def draw(ax, project) -> None:
        """Set each heading on its side, reading upwards, and rule a thin line beside its row."""
        for piece in pieces:
            if "rule" in piece:
                ax.text(piece["x"] / width, piece["y"] / height, piece["text"], rotation=90, ha="center",
                        va="center", fontsize=piece["size"], fontweight=piece["weight"], color=common.INK,
                        path_effects=halo)
                ax.plot([RULE / width] * 2, [end / height for end in piece["rule"]], color=common.INK, lw=0.6,
                        solid_capstyle="butt")

    return draw


def main() -> None:
    """Check the eight configurations, build them, photograph them and letter them."""
    base = ring()
    require_upright(base)
    rest = require_rest(base)
    made = charted(base)
    require_theorem(made, base)
    extent = place(made, base)
    shapes = [drawn(picture, base) for picture in made]
    weighed(made, shapes, base)
    lowest = require_above_floor(shapes, base)

    radius = base["radius"]
    stage = studio.Stage(__file__, extent=extent, aspect=ASPECT)
    grey, blue, orange = stage.enamel(common.GREY), stage.enamel(common.BLUE), stage.enamel(common.ORANGE)
    frosted = stage.ghost(alpha=FROST)
    for picture, shape in zip(made, shapes):
        moved = picture["row"] == 0
        stage.tube(shape["reference"], REFERENCE * radius, frosted, name=f"The ring as it was: {picture['name']}")
        stage.tube(shape["curve"], TUBE * radius, grey if moved else blue, name=f"Ring gamma: {picture['name']}")
        stage.arrows(shape["starts"], shape["vectors"], grey if moved else orange, shaft=SHAFT * radius, head=HEAD,
                     full=LENGTH * radius, name=f"Normal field v: {picture['name']}")

    fit = np.concatenate([np.concatenate([shape["curve"], shape["reference"], shape["starts"] + shape["vectors"]])
                          for shape in shapes])
    stage.camera(azimuth=AZIMUTH, elevation=ELEVATION, fit=fit, lens=LENS, margin=MARGIN, room=ROOM)
    scales = require_one_scale(stage, shapes)
    views = [seen(stage, shape) for shape in shapes]
    apart = require_apart(views)
    pieces = lettering(stage, made, views)
    space = require_clear_lettering(pieces, views)
    for piece in pieces:
        if "rule" not in piece:
            stage.label(piece["text"], tuple(np.array([piece["x"], piece["y"]]) / page()), ha=piece["ha"],
                        va="baseline", size=piece["size"], weight=piece["weight"])
    stage.overlay(headings(pieces))

    stage.computed.update({
        "ring": {"Lk": LK, "radius R_*": radius, "modulus r_0": base["modulus"], "E_0 read": base["energy"],
                 "G of the undisturbed ring less E_0": round(rest, 9) + 0.0},
        "energy less E_0": {picture["name"]: round(float(picture["excess"]), 9) + 0.0 for picture in made},
        "energy less E_0 of the bend out of the plane with the arrow's angle left as it was (theta = 0)":
            round(float(made[-1]["left excess"]), 9),
        f"integrals of equation (32), in the order {', '.join(SLICE)}":
            {picture["name"]: [round(float(value), 9) + 0.0 for value in picture["integrals"]] for picture in made},
        "amounts drawn": {"slide, in radii": SLIDE[0], "lift, in radii": LIFT, "tilt, in degrees": TILT[0],
                          "turn of the arrow, in degrees": TURN, "grow or shrink: u and rho": list(GROW),
                          "the arrow's size varies: amplitude of rho": VARY,
                          "bend in the plane: amplitude of u": OVAL,
                          "bend out of the plane: amplitude of w and of theta": SADDLE},
        "camera, in degrees round the model and above it": [AZIMUTH, ELEVATION],
        "drawn length of a vector of modulus one, in radii": LENGTH,
        "scale of each picture, in points to a radius": {picture["name"]: round(scale, 3)
                                                        for picture, scale in zip(made, scales)},
        "row headings, set on their sides at the left": list(HEADINGS),
        "least height of a centre line above the floor": round(lowest, 6),
        "least distance between two pictures in the photograph, in points": round(apart, 2),
        "least distance from a model to the ink of the lettering, in points": round(space, 2)})
    stage.finish([RESULT], "schematic")


if __name__ == "__main__":
    main()
