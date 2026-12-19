"""Figure 3: the five costs that the energy adds up (Section 2, Definition 2.2 and equation (4)).

What it is for: a rendered model of one framed filament (gamma, v), shown five times side by side, each copy
painted along its tube by the density, per unit of arc length, of one term of the functional F_C of equation (4):
the length (density 1), the bending |K|^2, the turning and stretching of the arrow |nabla_s^perp v|^2 (the
covariant derivative of equation (2)), how far the arrow's size is from one (|v|^2 - 1)^2, and the Moebius
self-repulsion, whose density integrates to E_M. A pale tube means little of that cost there and a dark one much.
The fourth copy is lettered as the section's plain words name its term, how far the arrow's size is from one: it is greatest
where |v| is furthest from one, on this shape where the arrow is shortest. Each copy is painted on its own scale,
from the least value of its density to the greatest, so that shades cannot be compared between copies, as the key
under the five says; the first
is one mid shade throughout, because every stretch of the loop costs the same length. The arrows v are drawn on
the third and fourth copies only, whose terms depend on v; the other three terms depend on the curve alone. The
weights alpha and lambda of equation (4) are not used, and no number is lettered.

The shape is chosen for illustration; it was not found by minimising F_C or anything else. The curve is
(h(sin phi) cos phi + LEAN cos 2 phi, HALF_LENGTH sin phi, HEIGHT + w(phi)), an oval whose half-width h tapers
towards the far end, where it bends most sharply, and narrows to a waist where two stretches of it come close; w
lifts it gently out of its plane. It is sampled at points equally spaced along it, which is the constant-speed
parametrisation of Section 2. The field v is written in the frame of ``figures/geometry.py`` as a function of the
distance along the loop: its modulus is one but for a dip at one place, and its angle swings quickly along one
stretch and comes slowly back along the rest.

Source: the density painted on the fifth copy is that of ``geometry.mobius_density``, whose integral is the
Moebius energy of Freedman, He and Wang (doi:10.2307/2946626), the entry Freedman1994 of the paper. Definition 2.2
states, with that reference, that the energy is normalised so that its least value, attained by every round
circle, is 4; the guard ``require_floor_of_mobius`` uses that value.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig03_five_costs.jpg``, ``.blend`` and ``.json``; the record holds the five integrals of
the drawn shape, the least and greatest value of each density, the change of the self-repulsion integral when the
number of points is halved, the least modulus of the field, and the two distances by which the tube's clearance is
judged.

Guards (each stops the script and nothing is written): those of ``figures/studio.py``; the points of the curve must
be equally spaced along it, as every measure of distance along the loop in this script takes them to be
(``require_equal_steps``); the curve and the field must be resolved by those points, so that the derivatives behind
the densities are accurate (``require_resolved``); the field must be normal to the curve
(``geometry.require_normal``); the tube must not touch itself, that is, the tightest bend must have a radius of
more than two tube radii and the least distance between two points that are far apart along the curve must be more
than four tube radii (``require_clear``); each painted density must be finite and nowhere negative
(``require_density``); the Moebius energy of the drawn curve must be at least 4, less a numerical tolerance
(``require_floor_of_mobius``); each density that varies must be greatest where the shape was made to show it, the
bending at the far end, the turning and stretching in the middle of the field's swing, the size term where the
modulus is least and the self-repulsion at the waist (``require_greatest_near``); and neither the tube nor an arrow
may reach the floor (``require_above_floor``).

How it is run: ``python figures/fig03_five_costs.py`` from the repository's root; with ``FILAMENT_RENDER=draft``
it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

import common
import geometry
import studio

POINTS = 476                 # points of the curve, equally spaced along it; a multiple of ARROWS
FINE, PASSES = 2048, 12      # points at which the curve's speed is sampled to space them, and passes of correction
HALF_LENGTH = 1.60           # half the length of the oval, from its middle to either end
WIDTH, TAPER = 0.85, 0.12    # the half-width of the oval before its waist is cut, and its narrowing to the far end
WAIST, WAIST_AT, WAIST_SPAN = 0.50, 0.15, 0.45   # the waist: its depth, and its place and extent in sin phi
LEAN = 0.05                  # a slight sideways bend of the whole oval
HEIGHT = 0.27                # the height above the floor about which the loop rises and falls
LIFT = (0.11, 0.03)          # the lift out of the plane: the amplitudes of its second and third harmonics
DIP, DIP_AT, DIP_SHARPNESS = 0.60, 0.865, 24.0   # the fall of the modulus from one, where it is, how narrow
SWING, SWING_AT, SWING_SHARPNESS = 1.900, 0.545, 0.60   # how far, where and how sharply the angle of v swings
MIDDLE = np.radians(75.0)    # the angle of v in its frame at the middle of the swing: nearly upright
TUBE = 0.065                 # the radius of the tube
ARROWS = 34                  # arrows drawn along a copy
LENGTH = 0.40                # the drawn length of a vector of modulus one (v has no unit of length of its own)
SHAFT = 0.020                # the radius of the shaft of an arrow of modulus one
HEAD = 2.6                   # the radius of an arrow's head, in radii of its shaft
PITCH = 2.05                 # the distance between neighbouring copies
LOW, HIGH = common.PALE, "#0b3d91"   # the paint: pale where a density is least, deep navy where it is greatest
TOLERANCE = 1e-3             # the numerical tolerance of the guard on the Moebius energy
NEAR = 0.03                  # how near its place a density's greatest value must be, as a share of the loop's length
ASPECT = 2.6                 # the width of the picture over its height
WORDS_Y, SYMBOLS_Y, KEY_Y = (0.345, 0.291), 0.196, 0.062   # baselines: two lines of words, the symbols; the key's height
KEY_HALF = (0.060, 0.013)    # half the width and half the height of the key's bar, as fractions of the picture
KEY_X = 0.425                # the middle of the key's bar, set so that the whole key is about centred
KEY_WORDS = ("cost at each point:  least", "most", "each loop has its own scale")
KEY_NOTE_X = 0.580           # where the key's last words start
COSTS = (("length", ("length",), "$L$", False),
         ("bending", ("bending",), r"$\int_\gamma\,|K|^2\,ds$", False),
         ("turning and stretching", ("the arrow’s turning", "and stretching"), r"$\int_\gamma\,|\nabla_s^\perp v|^2\,ds$", True),
         ("size", ("how far the arrow’s", "size is from one"), r"$\int_\gamma\,(|v|^2-1)^2\,ds$", True),
         ("self-repulsion", ("self-repulsion",), "$E_M$", False))   # the term, its words, its symbol, whether v is drawn


def loop(phi: np.ndarray) -> np.ndarray:
    """The points of the curve at the given values of its parameter: a tapered oval with a waist, gently lifted."""
    along = np.sin(phi)
    half = WIDTH - TAPER * along - WAIST * np.exp(-((along - WAIST_AT) / WAIST_SPAN) ** 2)
    lift = LIFT[0] * np.cos(2 * phi) + LIFT[1] * np.sin(3 * phi)
    return np.stack([half * np.cos(phi) + LEAN * np.cos(2 * phi), HALF_LENGTH * along, HEIGHT + lift], axis=1)


def equal_steps(points: int) -> np.ndarray:
    """The parameter values of the given number of points that follow one another at equal distances along the curve.

    The distance along the curve from phi = 0 is the integral of its speed, written here by the harmonics of the
    speed. Each pass moves every point by the error of its distance divided by the speed there.
    """
    speed = geometry.tangent(loop(geometry.angles(FINE)))[1]
    wave = np.arange(1, FINE // 2)
    harmonic = np.fft.rfft(speed)[1:FINE // 2] / FINE
    mean = float(speed.mean())
    phi = geometry.angles(points)
    wanted = mean * phi
    for _ in range(PASSES):
        turn = np.exp(1j * np.outer(phi, wave))
        travelled = mean * phi + 2 * np.real((turn - 1.0) @ (harmonic / (1j * wave)))
        phi = phi - (travelled - wanted) / (mean + 2 * np.real(turn @ harmonic))
    return phi


def filament(points: int = POINTS) -> tuple[np.ndarray, np.ndarray]:
    """The curve, at points equally spaced along it, and its normal field.

    The modulus and the angle of the field are functions of the distance along the loop: the modulus is one but
    for a dip at one place, and the angle swings quickly from leaning outwards, through upright, to pointing
    inwards along one stretch, and comes slowly back along the rest.
    """
    curve = loop(equal_steps(points))
    round_the_loop = geometry.angles(points)        # the distance along the loop, as an angle
    modulus = 1.0 - DIP * np.exp(DIP_SHARPNESS * (np.cos(round_the_loop - 2 * np.pi * DIP_AT) - 1.0))
    turn = round_the_loop - 2 * np.pi * SWING_AT
    angle = MIDDLE - SWING * np.arctan2(SWING_SHARPNESS * np.sin(turn), 1.0 - SWING_SHARPNESS * np.cos(turn))
    return curve, geometry.normal_field(curve, modulus, angle)


def steps(curve: np.ndarray) -> np.ndarray:
    """The arc length that each point of the curve stands for, so that a sum over the points is an integral ds."""
    return geometry.tangent(curve)[1] * 2 * np.pi / len(curve)


def densities(curve: np.ndarray, field: np.ndarray) -> dict[str, np.ndarray]:
    """The density per unit of arc length of each of the five terms of equation (4), without its weight."""
    return {"length": np.ones(len(curve)),
            "bending": (geometry.curvature(curve) ** 2).sum(1),
            "turning and stretching": (geometry.covariant_derivative(curve, field) ** 2).sum(1),
            "size": ((field ** 2).sum(1) - 1.0) ** 2,
            "self-repulsion": geometry.mobius_density(curve)}


def shares(first, second, count: int) -> np.ndarray:
    """The share of a loop of ``count`` equally spaced points between the points of two indices, the shorter way round."""
    between = np.abs(np.asarray(first) - np.asarray(second)) % count
    return np.minimum(between, count - between) / count


def require_equal_steps(curve: np.ndarray, tolerance: float = 1e-9) -> None:
    """Stop unless the points of the curve are equally spaced along it: its speed must be the same at every point."""
    speed = geometry.tangent(curve)[1]
    spread = float((speed.max() - speed.min()) / speed.mean())
    if not spread < tolerance:
        raise common.FigureError(f"the points of the curve are not equally spaced along it: its speed varies by "
                                 f"{spread:.1e} of its mean")


def require_resolved(values: np.ndarray, what: str, tolerance: float = 1e-9) -> None:
    """Stop unless the upper third of the harmonics of a periodic array is negligible beside its largest harmonic."""
    spectrum = np.abs(np.fft.rfft(np.asarray(values, dtype=float), axis=0))
    tail = float(spectrum[len(spectrum) * 2 // 3:].max() / spectrum.max())
    if not tail < tolerance:
        raise common.FigureError(f"{what} is not resolved by {len(values)} points: its highest harmonics are "
                                 f"{tail:.1e} of its largest")


def clearance(curve: np.ndarray) -> tuple[float, float, tuple[int, int]]:
    """The radius of the curve's tightest bend, the least distance between two points far apart along it, and the two.

    Two points are far apart when the curve between them, the shorter way round, is longer than half a turn of the
    tightest bend; nearer points are kept apart by the bend's radius itself.
    """
    bend = float(1.0 / np.sqrt((geometry.curvature(curve) ** 2).sum(1).max()))
    index = np.arange(len(curve))
    along = shares(index[:, None], index[None, :], len(curve)) * geometry.length(curve)
    chord = np.linalg.norm(curve[:, None, :] - curve[None, :, :], axis=2)
    chord[along <= np.pi * bend] = np.inf
    first, second = np.unravel_index(int(np.argmin(chord)), chord.shape)
    return bend, float(chord[first, second]), (int(first), int(second))


def require_clear(curve: np.ndarray, radius: float) -> tuple[float, float, tuple[int, int]]:
    """Stop unless a tube of the given radius about the curve stays clear of itself; returns what ``clearance`` does."""
    bend, least, pair = clearance(curve)
    if not bend > 2 * radius:
        raise common.FigureError(f"the tube folds on itself: its tightest bend has the radius {bend:.3f}, "
                                 f"not more than twice the tube's radius {radius:.3f}")
    if not least > 4 * radius:
        raise common.FigureError(f"the tube touches itself: two stretches of the curve come within {least:.3f}, "
                                 f"not more than four tube radii ({4 * radius:.3f})")
    return bend, least, pair


def require_density(name: str, values: np.ndarray) -> None:
    """Stop unless a density to be painted is finite and nowhere negative."""
    if not np.isfinite(values).all() or float(values.min()) < 0.0:
        raise common.FigureError(f"the density of the term {name!r} is not finite and non-negative everywhere")


def require_floor_of_mobius(energy: float) -> None:
    """Stop unless the Moebius energy is at least 4, its least value (Freedman1994), less the numerical tolerance."""
    if not energy >= 4.0 - TOLERANCE:
        raise common.FigureError(f"the Moebius energy of the drawn curve is {energy:.4f}, below its least value 4")


def require_greatest_near(name: str, values: np.ndarray, places: Sequence[int], where: str) -> None:
    """Stop unless a density is greatest within the share NEAR of the loop's length of one of the points named."""
    gap = float(shares(int(np.argmax(values)), list(places), len(values)).min())
    if not gap <= NEAR:
        raise common.FigureError(f"the density of the term {name!r} is not greatest {where}: its greatest value is "
                                 f"{gap:.3f} of the loop's length from there")


def require_above_floor(points: np.ndarray, reach: float, what: str) -> None:
    """Stop unless every one of the points is more than the given reach above the floor z = 0."""
    lowest = float(np.asarray(points)[:, 2].min())
    if not lowest > reach:
        raise common.FigureError(f"{what} reaches the floor: its lowest point is at the height {lowest:.3f}")


def measured() -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray], dict]:
    """The curve, its field and the five densities, once every guard on them has passed, and the record of them."""
    curve, field = filament()
    require_equal_steps(curve)
    require_resolved(curve, "the curve")
    require_resolved(field, "the field")
    geometry.require_normal(curve, field)
    bend, least, waist = require_clear(curve, TUBE)
    density = densities(curve, field)
    for name, values in density.items():
        require_density(name, values)
    step = steps(curve)
    integral = {name: float(values @ step) for name, values in density.items()}
    require_floor_of_mobius(integral["self-repulsion"])
    modulus = np.linalg.norm(field, axis=1)
    require_greatest_near("bending", density["bending"], [int(np.argmax(curve[:, 1]))], "at the far end of the loop")
    require_greatest_near("turning and stretching", density["turning and stretching"], [round(SWING_AT * POINTS)],
                          "in the middle of the field's swing")
    require_greatest_near("size", density["size"], [int(np.argmin(modulus))], "where the field's modulus is least")
    require_greatest_near("self-repulsion", density["self-repulsion"], waist, "at the waist")
    halved = geometry.mobius_energy(filament(POINTS // 2)[0])
    record = {"integrals": {name: round(value, 6) for name, value in integral.items()},
              "densities": {name: {"least": round(float(values.min()), 6), "greatest": round(float(values.max()), 6)}
                            for name, values in density.items()},
              "change of the self-repulsion integral when the points are halved": round(
                  abs(halved - integral["self-repulsion"]), 6),
              "least modulus of the field": round(float(modulus.min()), 6),
              "radius of the tightest bend": round(bend, 6),
              "least distance between points far apart along the curve": round(least, 6)}
    return curve, field, density, record


def paint(values: np.ndarray) -> np.ndarray:
    """The colours of a tube painted by a density on its own scale; a density that does not vary gets the mid shade."""
    least, most = float(values.min()), float(values.max())
    if most - least <= 1e-12 * max(abs(most), 1.0):
        return studio.ramp(np.full(len(values), 0.5), LOW, HIGH, least=0.0, most=1.0)
    return studio.ramp(values, LOW, HIGH)


def key(stage: studio.Stage) -> None:
    """Add the key under all five copies: a bar of the paint from least to greatest, what it measures, and its scale."""
    (half_width, half_height), x, y = KEY_HALF, KEY_X, KEY_Y

    def draw(ax, project) -> None:
        """Draw the bar of the key over the photograph."""
        shades = LinearSegmentedColormap.from_list("paint", [LOW, HIGH])
        box = (x - half_width, x + half_width, y - half_height, y + half_height)
        ax.imshow(np.linspace(0.0, 1.0, 256)[None, :], cmap=shades, extent=box, aspect="auto", zorder=3)
        ax.add_patch(Rectangle((box[0], box[2]), 2 * half_width, 2 * half_height, fill=False, lw=0.5,
                               ec=common.INK, zorder=4))
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)

    stage.overlay(draw)
    before, after, scale = KEY_WORDS
    stage.label(before, (x - half_width, y), offset=(-4, 0), ha="right", size=common.SMALL_PT)
    stage.label(after, (x + half_width, y), offset=(4, 0), ha="left", size=common.SMALL_PT)
    stage.label(scale, (KEY_NOTE_X, y), ha="left", size=common.SMALL_PT)


def main() -> None:
    """Build the five painted copies, photograph them and letter them."""
    stage = studio.Stage(__file__, extent=2 * PITCH + 1.0, aspect=ASPECT)
    curve, field, density, record = measured()
    chosen = np.arange(ARROWS) * POINTS // ARROWS
    tips = curve[chosen] + LENGTH * field[chosen]
    require_above_floor(curve, TUBE, "the tube")
    require_above_floor(tips, HEAD * SHAFT, "an arrow")

    middle = 0.5 * float(curve[:, 0].min() + curve[:, 0].max())
    near = curve[np.argmin(curve[:, 1])]
    painted, seen, feet = stage.material("painted"), [], []
    for place, (name, _, _, with_field) in enumerate(COSTS):
        shift = np.array([(place - (len(COSTS) - 1) / 2) * PITCH, 0.0, 0.0])
        stage.tube(curve + shift, TUBE, painted, colours=paint(density[name]), name=f"Filament painted by {name}")
        seen.append(curve + shift)
        if with_field:
            stage.arrows(curve[chosen] + shift, LENGTH * field[chosen], stage.enamel(common.ORANGE), shaft=SHAFT,
                         head=HEAD, full=LENGTH, name=f"Normal field v on the copy painted by {name}")
            seen.append(tips + shift)
        feet.append(np.array([middle, near[1], near[2]]) + shift)

    # a long lens from the front, so that the five copies are seen from nearly the same side and look alike
    stage.camera(azimuth=0, elevation=38, fit=np.concatenate(seen), lens=200, margin=1.05,
                 room=(0.0, 0.0, 0.43, 0.02))
    for foot, (_, words, symbol, _) in zip(feet, COSTS):
        x = stage.project(foot)[0]
        for line, y in zip(words, WORDS_Y[-len(words):]):      # one line of words stands on the lower baseline
            stage.label(line, (x, y), va="baseline", size=common.SMALL_PT)
        stage.label(symbol, (x, SYMBOLS_Y), va="baseline", size=common.SMALL_PT)
    key(stage)

    stage.computed.update(record)
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
