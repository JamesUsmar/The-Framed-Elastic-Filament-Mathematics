"""Figure 12: the phase slip, state by state (Section 4.3, Theorem 4.4 and its proof).

What it is for: a rendered model of six states on a path, within the family of planar circular states, from the
circle with Lk = 1 over the saddle of Theorem 4.4 to the circle with Lk = 0, at the paper's parameter record and
alpha_ex = 0. Figure 13 plots the energies of circular states on a path up to that saddle, each held at psi(0) = m;
this figure shows, as rings, six states of the path of steepest descent from the saddle. Each state is a planar
circle gamma, a blue tube, with its normal field v, orange arrows, and the six stand in the order of the path, from
the ring with Lk = 1 on the left to the ring with Lk = 0 on the right: the circle with Lk = 1, a state half way up in
energy, the saddle, the state at which v vanishes at one point, a state half way down, and the circle with Lk = 0.
Each ring is held level just above the top of a round post whose height is its energy above E_0, the energy of the
circle with Lk = 0, so that the row of posts rises to the saddle and falls again; the last ring has no post and lies
just above the base plate, whose top stands for E_0. The reader sees what the proof of Theorem 4.4 says of every path
between the two circles, on this one: the linking number cannot change unless v vanishes at some point. On the first
ring the arrow winds once; at one point of the ring it shrinks as the energy rises; at the saddle it is short and not
zero; a little beyond the saddle, on the way down, it vanishes at that point, which a dark ball marks; and from there
on the arrow does not wind. That point is the right-hand end of every ring in the photograph, and the arrow there is
dark on every ring, so that it can be followed from ring to ring: it points to the centre and shortens up to the
saddle, where it is short and not zero, is gone where the ball is, and then points away from the centre.

The states are those of ``filament.barrier.descent``: the two curves of steepest descent that leave the saddle of
the family of planar circular states along its one unstable direction, in the measure dR^2 + int |d psi|^2 dphi.
They are states on a path through the space of states, not a motion in time: F_C does not itself select a law of
motion (Section 6.1). The path is one path within that family; the lower bounds of Theorem 4.4 hold for every path,
and the least barrier is not known.

Each state is drawn as it is stored: the circle of the stored radius in a level plane, ``geometry.circle``, and
v = Re(psi) e1 + Im(psi) e2 in the frame of Theorem 4.1, ``geometry.paper_frame``, in which e1 points to the centre
of the circle and e2 is the vertical. An arrow is drawn at every fourth of the stored points, counted from the point
where the field vanishes, so that there are 32 on each ring but the fourth, which has 31: an arrow of length zero is
left out. The camera stands in front of the row, so that the point where the arrow shrinks, phi = 0, is the
right-hand end of every ring, where an arrow that points to the centre of its ring or away from it is seen at its
full length.

What is to scale: the radii of the six rings, in one scale of length; the lengths of the arrows, each LENGTH times
|psi| from the surface of the tube to the tip (v has no unit of length of its own); and the heights of the posts,
each SCALE times the energy above E_0, the top of the base plate being E_0. The upright arrow lettered "energy" is
as high as the highest post. The photograph is taken with a long lens, and it shows the rings, and the heights of
the posts, at scales that differ by less than two parts in a hundred. What is for illustration only: the scale of
energy against that of length, the thickness of the tube, of the arrows and of the posts, the height at which every
ring is held above its post (the same for all six), the ball, the base plate, the distances between the rings and the
colours, the dark arrow being one arrow of the same field.
An arrow shorter than SLENDER times LENGTH is the same arrow made smaller, so that its thickness falls with its
length.

Sources: the states and their energies are computed by the paper's own package, ``filament.barrier`` (``saddle`` and
``descent``); the saddle and its energy are those of Theorem 4.4 and of Section 7. The linking number that is
lettered, and that a guard measures, is that of a curve with the same curve pushed along its normal field, for which
Section 2 cites Calugareanu (doi:10.21136/CMJ.1961.100486), White (doi:10.2307/2373348) and Fuller
(doi:10.1073/pnas.68.4.815), the entries Calugareanu1961, White1969 and Fuller1971 of the paper.

What it reads: ``results/barrier.json``: ``descent.states`` (for each of the six states its name, its energy above
E_0 ``excess``, its ``radius``, the parts ``re`` and ``im`` of psi at the stored points and ``min_modulus``),
``descent.vanishing.point``, ``saddle.excess``, ``saddle.radius``, ``saddle.min_modulus`` and
``lower_bound.gap``; and ``params/model.json`` (through ``common``) for the coefficients, lambda and the number of
stored points.
What it writes: ``figures/fig12_phase_slip_states.jpg``, ``.blend`` and ``.json``; the record holds, for each
state, its energy above E_0, its radius and its least modulus as read, the energy computed here from the drawn
curve and field, the height of its post, the winding of psi and the linking number measured, the modulus at the
point where the arrow shrinks and the number of arrows drawn; and, for the whole picture, the scales, the
clearances, the scales at which the camera sees the rings and the posts, and what the guards on the camera's view
and on the lettering found.

Guards (each stops the script and nothing is written): those of ``figures/studio.py`` and of ``figures/common.py``
on the result read, and
* the result holds what the figure reads of it (``states``): the six states are the six named above, in that
  order, each with its energy, its radius and psi at the number of points that the parameter record declares, and
  its stored least modulus is that of the stored psi (``require_states``);
* the energies rise from the first state to the saddle and fall from there to the last; the saddle is the highest;
  the state where the field vanishes lies below the saddle, so that the arrow vanishes after the top; the saddle's
  least modulus exceeds NOT_ZERO, so that the arrow is not zero at the top; the saddle's energy, radius and least
  modulus are ``saddle.excess``, ``saddle.radius`` and ``saddle.min_modulus`` to 1e-9, and the first state's
  energy is ``lower_bound.gap`` to 1e-6; the last state's is zero to 1e-6; and the two states lettered half way
  lie half way in energy (``require_energies``);
* the first and the last state are the circles of the closed form (16) with Lk = 1 and Lk = 0: their radii and
  their moduli agree with ``filament.circle.equilibrium`` to 1e-6 (``require_circles``);
* the field of the fourth state has |psi| < VANISHES at exactly one stored point, the one stored as
  ``descent.vanishing.point``; no other state has such a point; and in the saddle and in the two states half way
  the arrow is shortest at that same point (``require_vanishing``);
* the winding number of psi, computed here by unwrapping its phase, is 1 for the first three states and 0 for the
  last two, on the stored points and on the trigonometric interpolant through them alike, and for those five
  ``geometry.require_linking`` finds the same linking number of the curve with its normal field. The linking
  integral is taken on the interpolant at FINE times the stored points, which is the function whose derivative
  ``filament/barrier.py`` uses; at the stored points alone the integral is not resolved (``require_winding``);
* every field is normal to its curve, at the stored points and on the interpolant (``geometry.require_normal``);
* the energy F_C of equation (4) at alpha_ex = 0, computed here from the curve and the field drawn with the
  derivatives of ``figures/geometry.py``, less E_0 = 2 pi (alpha_T + alpha_K), is the energy read, to 1e-9
  (``require_functional``);
* what is handed to the studio is to scale: the centre line of every tube is the level circle of the radius read
  about the axis of its post; every arrow stands on the surface of the tube at one of the chosen points, along v,
  and its length is LENGTH times |psi| there; no arrow is drawn where the field vanishes and one is drawn at every
  other chosen point; the dark arrow is the one at the point where the field vanishes, one on every ring but the
  fourth and none there; the ball is at the point where the field vanishes; and every post stands on the base plate
  and its height is SCALE times the energy read, the ring being held HELD above its top (``require_to_scale``);
* no arrow and no tube touches a post or the base plate, neighbouring rings stand apart, the base plate lies under
  everything and stands on the floor (``require_clear``);
* the camera sees the six rings at one scale and the heights of the posts at one scale, each to within ONE_SCALE,
  and the rings from left to right in the order of the path (``require_one_scale``);
* the point where the arrow shrinks is the right-hand end of every ring in the photograph, and the arrow drawn
  there is seen at its full length, to within ONE_SCALE (``require_right_end``);
* nothing hides the dark arrow at that point, or the ball there, from the camera: a ray cast from the camera to the
  arrow's shaft and to its head, or to the rim of the ball about the tube, meets that arrow, which is a model of its
  own, or the ball first (``require_seen``);
* the lettering has room: every ring has its lines and each line a baseline, the model is seen above the lines
  under the rings, lines under neighbouring rings are WORD_SPACE apart, and the mark of the energy is the picture
  of an upright line as high as the highest post, with its word inside the picture and the whole of it to the left
  of the first ring (``require_lettering``).

How it is run: ``python figures/fig12_phase_slip_states.py`` from the repository's root; with
``FILAMENT_RENDER=draft`` it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

from typing import Callable

import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath

import common
import geometry
import studio

from filament import circle

RESULT = "barrier.json"      # the result file drawn
NAMES = ("the circle with Lk = 1", "half way up", "the saddle", "where the field vanishes at a point",
         "half way down", "the circle with Lk = 0")          # the six states, as the result names them, in order
READ = ("excess", "radius", "re", "im", "min_modulus")       # what is read of each state besides its name
SADDLE_HOLDS = (("excess", "energy above E_0"), ("radius", "radius"), ("min_modulus", "least modulus"))
                                                             # what is read of the saddle of Theorem 4.4, in words
WORDS = ((r"$Lk = 1$",), ("half way up",), ("the saddle:", "highest energy"),
         ("the arrow", "vanishes at", "one point"), ("half way down",), (r"$Lk = 0$",))
                                                             # the lettering under each state, line by line
MARKED = "energy"            # the word of the upright mark beside the posts
WINDING = (1, 1, 1, None, 0, 0)          # what the figure says of the winding of each state; none where psi vanishes
SADDLE, VANISHING = 2, 3     # the places of the saddle and of the state where the field vanishes in the row
EVERY = 4                    # an arrow is drawn at every fourth stored point
FINE = 8                     # points of a drawn tube, and of the linking integral, for each stored point
LENGTH = 0.90                # the drawn length of a vector of modulus one (v has no unit of length of its own)
SLENDER = 0.15               # an arrow shorter than this share of LENGTH is the same arrow made smaller
TUBE = 0.060                 # the radius of the tube, the same for the six rings
SHAFT = 0.032                # the radius of the shaft of an arrow of full thickness
HEAD, HEAD_LONG = 2.6, 7.0   # the radius and the length of an arrow's head, in radii of its shaft
BALL = 0.120                 # the radius of the ball that marks the point where the field vanishes
SCALE = 1.05                 # the height of a post for one unit of energy above E_0
POST = 0.34                  # the radius of a post
CHAMFER = 0.025              # the bevel of the top edge of a post
HELD = 0.12                  # the height of every ring's plane above the top of its post
GAP = 0.16                   # the clear distance between neighbouring rings across the photograph
PLATE = (2.30, 0.14)         # the base plate: half its depth and its height
ENDS = (0.90, 0.28)          # how far the plate reaches beyond the rings at its left and right ends
EDGE = 0.03                  # the rounding of the plate's edges
MARK = 0.50                  # how far to the left of the rings the mark of the energy stands
PLASTER, DARK = "#d9d6d0", "#262624"     # the colours of the posts and the plate, and of the ball and the arrow
                                         # at the point where the field vanishes
ASPECT = 2.4                 # the picture's width over its height
AZIMUTH, ELEVATION, LENS = 0.0, 36.0, 300.0      # the camera: degrees round the model and above it, and its long lens
ROOM = (0.022, 0.0, 0.215, 0.015)        # the parts of the picture kept free at its left, right, bottom and top
MARGIN = 1.02                # the camera's margin about the model
LINES = (0.150, 0.091, 0.032)            # the baselines of the lines of lettering, as fractions of the picture's height
WORD_AT = 0.62               # the middle of the mark's word, as a share of its arrow from the foot, clear of the plate
WORD_GAP, TICK = 0.011, 0.006            # the mark: from its arrow to its word, and half its foot, in picture widths
NOT_ZERO = 0.05              # the saddle's least modulus must exceed this, for the arrow not to be zero at the top
VANISHES = 1e-6              # the modulus below which the field is said to vanish at a point
RESOLVED = np.pi / 2         # the phase of the interpolant may not change by more than this from point to point
SADDLE_READ, CIRCLE_READ = 1e-9, 1e-6    # how nearly the saddle and the end states must agree with what is read of them
FUNCTIONAL = 1e-9            # how nearly the energy computed here must agree with the energy read
ONE_SCALE = 0.02             # how nearly to scale the camera must see the rings, the posts and the arrow that shrinks
RIGHT_END = 0.001            # how nearly the point where the arrow shrinks must be a ring's right-hand end, in widths
SEEN = 1.25                  # a ray must meet an arrow no further than this many of its radii from the place aimed at
WORD_SPACE = 5.0             # the least space between the lettering under two neighbouring rings, in points
INSIDE = 0.004               # the least distance of the mark from the picture's edge, and from the first ring
CLEAR = 0.02                 # the least clear distance between an arrow or a tube and a post or the plate
TOLERANCE = 1e-9             # for what is said to be equal


def level() -> tuple[np.ndarray, np.ndarray]:
    """The two level directions of the photograph: across it from left to right, and away from the camera."""
    turn = np.radians(AZIMUTH)
    return np.array([np.cos(turn), np.sin(turn), 0.0]), np.array([-np.sin(turn), np.cos(turn), 0.0])


def require_states(stored: list, points: int, vanishing: int) -> None:
    """Stop unless the result holds the six named states in order, each with psi at the declared number of points.

    Each state must hold everything that the figure reads of it, the stored least modulus of each must be that of
    its stored psi, the number of points must be a multiple of EVERY, and the point where the field vanishes must be
    one of them.
    """
    names = [state.get("name") if isinstance(state, dict) else None for state in stored]
    if names != list(NAMES):
        raise common.FigureError(f"results/{RESULT} holds the states {names}, and the figure shows {list(NAMES)}")
    if points % EVERY or not 0 <= vanishing < points:
        raise common.FigureError(f"the {points} stored points do not allow an arrow at every {EVERY}th, counted "
                                 f"from the point {vanishing}")
    for state in stored:
        lacking = [key for key in READ if key not in state]
        if lacking:
            raise common.FigureError(f"{state['name']}: results/{RESULT} does not hold its {', '.join(lacking)}")
        re, im = np.asarray(state["re"], dtype=float), np.asarray(state["im"], dtype=float)
        if re.shape != (points,) or im.shape != (points,) or not (np.isfinite(re).all() and np.isfinite(im).all()):
            raise common.FigureError(f"{state['name']}: psi is not stored at the {points} points of the parameter "
                                     f"record")
        if not abs(float(np.hypot(re, im).min()) - state["min_modulus"]) <= TOLERANCE:
            raise common.FigureError(f"{state['name']}: the stored least modulus is not that of the stored psi")
        if not (np.isfinite(state["excess"]) and state["radius"] > 0):
            raise common.FigureError(f"{state['name']}: the energy or the radius stored is not a usable number")


def require_energies(stored: list, saddle: dict, gap: float) -> None:
    """Stop unless the energies read are what the figure says of them.

    They must rise from the first state to the saddle and fall from there to the last, so that the saddle is the
    highest and the state where the field vanishes lies below it; the saddle's least modulus must exceed NOT_ZERO;
    the saddle's energy, radius and least modulus must be those stored for the saddle of Theorem 4.4, ``saddle``,
    and the first state's energy the gap E_1 - E_0; the last state's must be zero; and each state lettered half
    way must lie half way in energy between the saddle and the circle at its end of the path.
    """
    excess = [float(state["excess"]) for state in stored]
    if not excess[VANISHING] < excess[SADDLE]:
        raise common.FigureError(f"the state where the field vanishes has the energy {excess[VANISHING]!r} above "
                                 f"E_0, which is not below the saddle's, {excess[SADDLE]!r}: the arrow would not "
                                 f"vanish after the top")
    if not max(excess) == excess[SADDLE]:
        raise common.FigureError(f"the saddle is not the highest of the six states: their energies are {excess}")
    rising = all(low < high for low, high in zip(excess[:SADDLE], excess[1:SADDLE + 1]))
    falling = all(high > low for high, low in zip(excess[SADDLE:-1], excess[SADDLE + 1:]))
    if not (rising and falling):
        raise common.FigureError(f"the energies {excess} do not rise to the saddle and fall from it")
    if not stored[SADDLE]["min_modulus"] > NOT_ZERO:
        raise common.FigureError(f"the saddle's least modulus is {stored[SADDLE]['min_modulus']:.3g}, not more "
                                 f"than {NOT_ZERO}: the arrow would be drawn as zero at the top")
    for key, word in SADDLE_HOLDS:
        if not abs(float(stored[SADDLE][key]) - saddle[key]) <= SADDLE_READ:
            raise common.FigureError(f"the saddle of the path has the {word} {float(stored[SADDLE][key])!r}, and "
                                     f"the saddle of Theorem 4.4 has {saddle[key]!r}")
    if not abs(excess[0] - gap) <= CIRCLE_READ:
        raise common.FigureError(f"the first state has the energy {excess[0]!r} above E_0, and the circle with "
                                 f"Lk = 1 has {gap!r}")
    if not abs(excess[-1]) <= CIRCLE_READ:
        raise common.FigureError(f"the last state has the energy {excess[-1]!r} above E_0, and the circle with "
                                 f"Lk = 0 has none")
    for place, end in ((SADDLE - 1, 0), (SADDLE + 2, -1)):
        if not abs(excess[place] - 0.5 * (excess[SADDLE] + excess[end])) <= CIRCLE_READ:
            raise common.FigureError(f"the state lettered {WORDS[place][0]!r} does not lie half way in energy")


def require_circles(stored: list, c: circle.Coefficients, lam: float) -> list[float]:
    """Stop unless the first and the last state are the circles of the closed form (16); returns the differences.

    The first must have the radius R_* and, at every point, the modulus r_0 of the circle with Lk = 1, and the last
    those of the circle with Lk = 0, each to CIRCLE_READ.
    """
    worst = []
    for place, lk in ((0, 1), (-1, 0)):
        try:
            radius, modulus = circle.equilibrium(c, lk, lam)
        except common.GuardError as error:
            raise common.FigureError(str(error)) from error
        state = stored[place]
        off = max(abs(state["radius"] - radius),
                  float(np.abs(np.hypot(state["re"], state["im"]) - modulus).max()))
        if not off <= CIRCLE_READ:
            raise common.FigureError(f"{state['name']}: its radius or its modulus differs from the closed form "
                                     f"(16) by {off:.2e}")
        worst.append(off)
    return worst


def require_vanishing(stored: list, vanishing: int) -> None:
    """Stop unless the field vanishes at exactly one stored point of the fourth state, the one stored, and nowhere else.

    In the saddle and in the two states half way the modulus must be least at that same point, so that the arrow
    that shrinks is the same arrow on every ring.
    """
    moduli = [np.hypot(state["re"], state["im"]) for state in stored]
    zeros = [[int(point) for point in np.nonzero(modulus < VANISHES)[0]] for modulus in moduli]
    if zeros[VANISHING] != [vanishing]:
        raise common.FigureError(f"{stored[VANISHING]['name']}: |psi| is below {VANISHES} at the points "
                                 f"{zeros[VANISHING]}, not at the one point {vanishing}")
    for place, (state, modulus) in enumerate(zip(stored, moduli)):
        if place != VANISHING and zeros[place]:
            raise common.FigureError(f"{state['name']}: |psi| is below {VANISHES} at the points {zeros[place]}")
        if place in (SADDLE - 1, SADDLE, SADDLE + 2) and int(np.argmin(modulus)) != vanishing:
            raise common.FigureError(f"{state['name']}: the arrow is shortest at the point "
                                     f"{int(np.argmin(modulus))}, not at the point {vanishing}")


def refined(values: np.ndarray, factor: int) -> np.ndarray:
    """The trigonometric interpolant through periodic samples, at ``factor`` times as many equally spaced points.

    It is the function whose spectral derivative ``filament/barrier.py`` and ``figures/geometry.py`` take. The
    highest wave of an even number of samples is shared between its two signs. Stops unless the interpolant passes
    through the samples.
    """
    values = np.asarray(values, dtype=float)
    spectrum = np.fft.rfft(values)
    if len(values) % 2 == 0:
        spectrum[-1] *= 0.5
    out = np.fft.irfft(spectrum, factor * len(values)) * factor
    if not float(np.abs(out[::factor] - values).max()) <= TOLERANCE:
        raise common.FigureError("the trigonometric interpolant does not pass through the stored points")
    return out


def framed(radius: float, re: np.ndarray, im: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """A state as a framed curve about the origin: the level circle and its field v in the paper's frame.

    The field is v = Re(psi) e1 + Im(psi) e2. Stops unless it is normal to the curve.
    """
    curve = geometry.circle(radius, len(re))
    _, e1, e2 = geometry.paper_frame(curve)
    field = re[:, None] * e1 + im[:, None] * e2
    geometry.require_normal(curve, field)
    return curve, field


def winding(psi: np.ndarray) -> int:
    """The number of times psi turns about zero in one circuit of the ring, found by unwrapping its phase."""
    phase = np.unwrap(np.angle(np.concatenate([psi, psi[:1]])))
    return int(round(float(phase[-1] - phase[0]) / (2 * np.pi)))


def require_winding(name: str, said: int, psi: np.ndarray, smooth: np.ndarray, curve: np.ndarray,
                    field: np.ndarray) -> float:
    """Stop unless a state's psi winds as the figure says and its field links its curve as often; returns that linking.

    ``psi`` is the field at the stored points and ``smooth`` its trigonometric interpolant, of which ``curve`` and
    ``field`` are the framed curve. The phase of the interpolant must not change by more than RESOLVED from one
    point to the next, so that unwrapping it counts its turns.
    """
    steps = np.abs(np.angle(np.roll(smooth, -1) / smooth))
    if not float(steps.max()) <= RESOLVED:
        raise common.FigureError(f"{name}: the phase of psi is not resolved by the interpolant: it changes by "
                                 f"{np.degrees(steps.max()):.0f} degrees between two points")
    counted = winding(psi), winding(smooth)
    if counted != (said, said):
        raise common.FigureError(f"{name}: the figure says psi winds {said} times, and it winds {counted[0]} times "
                                 f"on the stored points and {counted[1]} times on the interpolant")
    return geometry.require_linking(curve, field, said)


def functional(curve: np.ndarray, field: np.ndarray, c: circle.Coefficients, lam: float) -> float:
    """F_C of equation (4) at alpha_ex = 0 for a framed curve, from the derivatives of ``figures/geometry.py``.

    It is alpha_T L + alpha_K int |K|^2 ds + alpha_theta int |nabla v|^2 ds + (lambda / 4) int (|v|^2 - 1)^2 ds,
    with the covariant derivative of equation (2).
    """
    _, speed = geometry.tangent(curve)
    step = speed * 2 * np.pi / len(curve)
    bending = (geometry.curvature(curve) ** 2).sum(1)
    turning = (geometry.covariant_derivative(curve, field) ** 2).sum(1)
    size = ((field ** 2).sum(1) - 1.0) ** 2
    return float((c.alpha_T + c.alpha_K * bending + c.alpha_theta * turning + 0.25 * lam * size) @ step)


def require_functional(name: str, read: float, curve: np.ndarray, field: np.ndarray, c: circle.Coefficients,
                       lam: float) -> float:
    """Stop unless the energy of the curve and field drawn, less E_0, is the energy read; returns what was computed."""
    computed = functional(curve, field, c, lam) - 2 * np.pi * (c.alpha_T + c.alpha_K)
    if not abs(computed - read) <= FUNCTIONAL:
        raise common.FigureError(f"{name}: the curve and the field drawn have the energy {computed!r} above E_0, "
                                 f"and the energy read is {read!r}")
    return computed


def states() -> list[dict]:
    """The six states as the figure draws them, once the guards on what is read have passed.

    Stops if the result does not hold the states, the point where the field vanishes, the saddle's energy or the
    gap E_1 - E_0. Each state is given its energy above E_0, its radius, psi at the stored points, the framed curve
    through those points and the framed curve of the interpolant, about the origin, the points that carry an arrow,
    the winding and the linking number found, and the energy computed here from the curve and the field.
    """
    model = common.model()
    c = circle.Coefficients(model["alpha_T"], model["alpha_K"], model["alpha_theta"])
    lam, points = model["lambda"], int(model["grid_saddle"])
    result = common.result(RESULT)
    try:
        stored = list(result["descent"]["states"])
        vanishing = int(result["descent"]["vanishing"]["point"])
        saddle = {key: float(result["saddle"][key]) for key, _ in SADDLE_HOLDS}
        gap = float(result["lower_bound"]["gap"])
    except (KeyError, TypeError, ValueError) as error:
        raise common.FigureError(f"results/{RESULT} does not hold what the figure reads of it: {error!r}") from error
    require_states(stored, points, vanishing)
    require_energies(stored, saddle, gap)
    off = require_circles(stored, c, lam)
    require_vanishing(stored, vanishing)
    chosen = (vanishing + EVERY * np.arange(points // EVERY)) % points
    rings = []
    for place, (state, said) in enumerate(zip(stored, WINDING)):
        re, im = np.asarray(state["re"], dtype=float), np.asarray(state["im"], dtype=float)
        curve, field = framed(state["radius"], re, im)
        smooth = refined(re, FINE) + 1j * refined(im, FINE)
        fine_curve, fine_field = framed(state["radius"], smooth.real, smooth.imag)
        linking = None
        if said is not None:
            linking = require_winding(state["name"], said, re + 1j * im, smooth, fine_curve, fine_field)
        computed = require_functional(state["name"], state["excess"], curve, field, c, lam)
        rings.append({"name": state["name"], "place": place, "excess": float(state["excess"]),
                      "radius": float(state["radius"]), "least": float(state["min_modulus"]),
                      "modulus": np.hypot(re, im), "curve": curve, "field": field, "fine": fine_curve,
                      "chosen": chosen, "vanishing": vanishing, "winding": said, "linking": linking,
                      "computed": computed})
    rings[0]["off"], rings[-1]["off"] = off
    return rings


def arrows(ring: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The arrows of a ring about its own centre: the chosen points that carry one, where each starts and its vector.

    An arrow stands on the surface of the tube, TUBE from the centre line along v, and its vector is LENGTH times v;
    a chosen point at which the modulus is below VANISHES carries none.
    """
    carried = ring["chosen"][ring["modulus"][ring["chosen"]] >= VANISHES]
    along = ring["field"][carried] / ring["modulus"][carried][:, None]
    return carried, ring["curve"][carried] + TUBE * along, LENGTH * ring["field"][carried]


def thickness(vectors: np.ndarray) -> np.ndarray:
    """The radius of the shaft of each arrow, as ``Stage.arrows`` draws it with the full length SLENDER times LENGTH."""
    return SHAFT * np.minimum(1.0, np.linalg.norm(vectors, axis=1) / (SLENDER * LENGTH))


def place(rings: list[dict]) -> tuple[float, float]:
    """Give each ring its post and its place in the row, and return the row's ends across the photograph.

    The height of a post is SCALE times the energy read, and its ring is held HELD above its top. The rings stand
    side by side across the photograph, on one line, with GAP of clear space between what neighbouring rings reach
    across it, tube and arrows counted; the middle of the row is over the origin.
    """
    across, _ = level()
    left = 0.0
    for ring in rings:
        _, starts, vectors = arrows(ring)
        reach = np.concatenate([starts @ across, (starts + vectors) @ across])
        wide = HEAD * np.concatenate([thickness(vectors), thickness(vectors)])
        ring["span"] = (min(float((reach - wide).min()), -ring["radius"] - TUBE),
                        max(float((reach + wide).max()), ring["radius"] + TUBE))
        ring["offset"] = left - ring["span"][0]
        left = ring["offset"] + ring["span"][1] + GAP
    middle = 0.5 * (left - GAP)
    for ring in rings:
        ring["offset"] -= middle
        ring["height"] = SCALE * ring["excess"]
        ring["foot"] = ring["offset"] * across + np.array([0.0, 0.0, PLATE[1]])
        ring["top"] = ring["foot"] + np.array([0.0, 0.0, ring["height"]])
        ring["centre"] = ring["top"] + np.array([0.0, 0.0, HELD])
    return rings[0]["offset"] + rings[0]["span"][0], rings[-1]["offset"] + rings[-1]["span"][1]


def drawn(ring: dict) -> dict:
    """What is handed to the studio for a ring: the centre line of its tube, its arrows, its post and its ball.

    ``followed`` marks, among the arrows, the one drawn dark: the arrow at the point where the field vanishes on the
    fourth ring, so that the reader can follow that point from ring to ring.
    """
    carried, starts, vectors = arrows(ring)
    out = {"tube": ring["fine"] + ring["centre"], "carried": carried, "starts": starts + ring["centre"],
           "vectors": vectors, "followed": carried == ring["vanishing"],
           "post": (ring["foot"], ring["top"]) if ring["height"] > CHAMFER else None, "ball": None}
    if ring["place"] == VANISHING:
        out["ball"] = ring["curve"][ring["vanishing"]] + ring["centre"]
    return out


def require_to_scale(ring: dict, shape: dict) -> None:
    """Stop unless what is handed to the studio for a ring is to scale.

    The centre line of the tube must be the level circle of the radius read about the axis of the post, HELD above
    its top, and must pass through the stored points. Every arrow must stand on the surface of the tube at one of
    the chosen points, along v, with the length LENGTH times |psi| there; a chosen point must carry an arrow unless
    the field vanishes there, and then it must carry none. The arrow drawn dark must be the one at the point where
    the field vanishes, on every ring but the fourth, which has none. The ball, on the fourth ring alone, must be at
    the point where the field vanishes. The post must stand on the base plate under the ring's centre, and its height
    must be SCALE times the energy read; a ring whose energy is zero has no post and is held over the plate.
    """
    name, centre = ring["name"], ring["centre"]
    dark = [int(point) for point in shape["carried"][shape["followed"]]]
    if dark != ([] if ring["place"] == VANISHING else [ring["vanishing"]]):
        raise common.FigureError(f"{name}: the arrows drawn dark are those at the points {dark}, and the figure says "
                                 f"the arrow at the point {ring['vanishing']}, on every ring but the fourth")
    from_axis = shape["tube"] - centre
    off = max(float(np.abs(np.linalg.norm(from_axis[:, :2], axis=1) - ring["radius"]).max()),
              float(np.abs(from_axis[:, 2]).max()),
              float(np.abs(from_axis[::FINE] - ring["curve"]).max()))
    if not off <= TOLERANCE:
        raise common.FigureError(f"{name}: the tube is not the level circle of the radius read: off by {off:.2e}")
    chosen, modulus = ring["chosen"], ring["modulus"]
    absent = [int(point) for point in chosen if point not in shape["carried"]]
    said = [ring["vanishing"]] if ring["place"] == VANISHING else []
    if absent != said or any(modulus[point] >= VANISHES for point in absent):
        raise common.FigureError(f"{name}: the chosen points {absent} carry no arrow, and the figure says {said}")
    lengths = np.linalg.norm(shape["vectors"], axis=1)
    feet = shape["starts"] - centre - ring["curve"][shape["carried"]]
    off = max(float(np.abs(lengths - LENGTH * modulus[shape["carried"]]).max()),
              float(np.abs(feet - TUBE * shape["vectors"] / lengths[:, None]).max()),
              float(np.abs(shape["vectors"] - LENGTH * ring["field"][shape["carried"]]).max()))
    if not off <= TOLERANCE:
        raise common.FigureError(f"{name}: the arrows are not drawn to scale: off by {off:.2e}")
    if (shape["ball"] is None) != (ring["place"] != VANISHING):
        raise common.FigureError(f"{name}: the ball marks the state where the field vanishes, and no other")
    if shape["ball"] is not None and not (
            float(np.abs(shape["ball"] - centre - ring["curve"][ring["vanishing"]]).max()) <= TOLERANCE
            and modulus[ring["vanishing"]] < VANISHES):
        raise common.FigureError(f"{name}: the ball is not at the point where the field vanishes")
    foot, top = ring["foot"], ring["top"]
    off = max(abs(foot[2] - PLATE[1]), abs(top[2] - foot[2] - SCALE * ring["excess"]),
              abs(centre[2] - top[2] - HELD), float(np.abs(centre[:2] - foot[:2]).max()),
              float(np.abs(top[:2] - foot[:2]).max()))
    if not off <= TOLERANCE:
        raise common.FigureError(f"{name}: the post is not SCALE times the energy read high under its ring: off "
                                 f"by {off:.2e}")
    if shape["post"] is None:
        if not abs(ring["excess"]) <= CIRCLE_READ:
            raise common.FigureError(f"{name}: a ring without a post must have the energy E_0")
    elif not (float(np.abs(shape["post"][0] - foot).max()) <= TOLERANCE
              and float(np.abs(shape["post"][1] - top).max()) <= TOLERANCE and ring["height"] > 4 * CHAMFER):
        raise common.FigureError(f"{name}: the post built is not the post of its energy, or is too low to be built")


def require_clear(rings: list[dict], shapes: list[dict], ends: tuple[float, float]) -> dict:
    """Stop unless nothing drawn touches what it should not; returns the least clear distances found.

    No arrow may come within CLEAR of its ring's post or of the base plate, its head counted; every tube must
    be clear of its post and of the plate; what neighbouring rings reach across the photograph must be GAP apart;
    the plate must lie under every tube and arrow with room to spare, and stand on the floor.
    """
    _, away = level()
    least = {"arrow to post": np.inf, "arrow to plate": np.inf, "reach of an arrow or tube to the plate's rim": np.inf}
    for ring, shape in zip(rings, shapes):
        along = np.linspace(0.0, 1.0, 17)[None, :, None]
        points = shape["starts"][:, None, :] + along * shape["vectors"][:, None, :]
        wide = HEAD * thickness(shape["vectors"])[:, None]
        from_axis = np.linalg.norm(points[..., :2] - ring["foot"][:2], axis=-1)
        above = points[..., 2] - ring["top"][2]
        if shape["post"] is not None:
            to_post = np.where(above > 0, np.hypot(above, np.maximum(from_axis - POST, 0.0)), from_axis - POST)
            least["arrow to post"] = min(least["arrow to post"], float((to_post - wide).min()))
        least["arrow to plate"] = min(least["arrow to plate"], float((points[..., 2] - PLATE[1] - wide).min()))
        if not (ring["radius"] - TUBE > POST + CLEAR and HELD - TUBE > CLEAR):
            raise common.FigureError(f"{ring['name']}: the tube is not clear of its post or of the plate")
        tips = np.concatenate([shape["starts"], shape["starts"] + shape["vectors"]])
        deep = max(float(np.abs(tips @ away).max()) + HEAD * SHAFT, ring["radius"] + TUBE)
        least["reach of an arrow or tube to the plate's rim"] = min(
            least["reach of an arrow or tube to the plate's rim"], PLATE[0] - deep)
    for first, second in zip(rings[:-1], rings[1:]):
        apart = (second["offset"] + second["span"][0]) - (first["offset"] + first["span"][1])
        if not apart >= GAP - TOLERANCE:
            raise common.FigureError(f"{first['name']} and {second['name']} are {apart:.3f} apart across the "
                                     f"photograph, less than {GAP}")
    if not min(least.values()) > CLEAR:
        raise common.FigureError(f"something drawn is not clear of a post or of the plate: {least}")
    if not (ENDS[0] > MARK > 0 and ENDS[1] > 0 and PLATE[1] > 0 and ends[1] > ends[0]):
        raise common.FigureError("the base plate does not lie under the whole row, or does not stand on the floor")
    return {key: round(value, 6) for key, value in least.items()}


def build(stage: studio.Stage, rings: list[dict], shapes: list[dict],
          ends: tuple[float, float]) -> tuple[np.ndarray, list[dict]]:
    """Put the base plate, the posts, the rings, their arrows and the ball on the stage.

    The arrow at the point where the field vanishes is a model of its own, in the dark enamel of the ball, and the
    other arrows of a ring are one model in orange. Returns the points that the camera must show and, for each
    ring, the models made of its orange arrows, of its dark arrow and of its ball.
    """
    across, away = level()
    plaster, blue, orange = stage.material("matte", PLASTER), stage.enamel(common.BLUE), stage.enamel(common.ORANGE)
    dark = stage.enamel(DARK)
    long = (ends[1] + ENDS[1]) - (ends[0] - ENDS[0])
    middle = 0.5 * ((ends[1] + ENDS[1]) + (ends[0] - ENDS[0]))
    plate = stage.box(middle * across + np.array([0.0, 0.0, 0.5 * PLATE[1]]), (long, 2 * PLATE[0], PLATE[1]),
                      plaster, name="Base plate, whose top is the energy E_0", bevel=EDGE)
    plate.rotation_euler[2] = np.radians(AZIMUTH)
    seen = [(middle + 0.5 * side * long) * across + depth * PLATE[0] * away + np.array([0.0, 0.0, height])
            for side in (-1.0, 1.0) for depth in (-1.0, 1.0) for height in (0.0, PLATE[1])]
    made = []
    for ring, shape in zip(rings, shapes):
        name = ring["name"]
        if shape["post"] is not None:
            foot, top = shape["post"]
            high = float(top[2] - foot[2])
            stage.turned([(0.0, 0.0), (POST, 0.0), (POST, high - CHAMFER), (POST - CHAMFER, high), (0.0, high)],
                         foot, (0.0, 0.0, 1.0), plaster, name=f"Post of {name}", sides=96)
        stage.tube(shape["tube"], TUBE, blue, name=f"Ring gamma: {name}")
        rest, followed = ~shape["followed"], shape["followed"]
        made.append({"arrows": stage.arrows(shape["starts"][rest], shape["vectors"][rest], orange, shaft=SHAFT,
                                            head=HEAD, head_length=HEAD_LONG, full=SLENDER * LENGTH,
                                            name=f"Normal field v: {name}"), "followed": None, "ball": None})
        if followed.any():
            made[-1]["followed"] = stage.arrows(shape["starts"][followed], shape["vectors"][followed], dark,
                                                shaft=SHAFT, head=HEAD, head_length=HEAD_LONG, full=SLENDER * LENGTH,
                                                name=f"Normal field v where it vanishes on the fourth ring: {name}")
        if shape["ball"] is not None:
            made[-1]["ball"] = stage.sphere(shape["ball"], BALL, dark, name="Where the field vanishes")
        seen += [shape["tube"], shape["starts"] + shape["vectors"]]
    return np.concatenate([np.atleast_2d(points) for points in seen]), made


def breadth(stage: studio.Stage, ring: dict) -> float:
    """The scale at which the camera sees a ring: the share of the picture's width for one unit of length across it.

    It is the share of the picture's width that the ring's diameter across the photograph takes, divided by that
    diameter.
    """
    across, _ = level()
    ends = [stage.project(ring["centre"] + side * ring["radius"] * across)[0] for side in (-1.0, 1.0)]
    return (ends[1] - ends[0]) / (2 * ring["radius"])


def require_one_scale(stage: studio.Stage, rings: list[dict]) -> dict:
    """Stop unless the camera sees the rings at one scale and the posts at one scale; returns what it sees.

    The scale of a ring is that of ``breadth``; the scale of a post is the share of the picture's height between
    its foot and its top, divided by the energy it stands for. Each kind must agree among the rings to within
    ONE_SCALE, and the rings must follow one another from left to right in the order of the path.
    """
    widths, heights, places = [], [], []
    for ring in rings:
        widths.append(breadth(stage, ring))
        places.append(stage.project(ring["centre"])[0])
        if ring["height"] > 4 * CHAMFER:
            heights.append((stage.project(ring["top"])[1] - stage.project(ring["foot"])[1]) / ring["excess"])
    if not all(left < right for left, right in zip(places[:-1], places[1:])):
        raise common.FigureError("the rings do not follow one another from left to right in the photograph")
    spread = [(max(scales) - min(scales)) / min(scales) for scales in (widths, heights)]
    if not (min(widths) > 0 and min(heights) > 0 and max(spread) <= ONE_SCALE):
        raise common.FigureError(f"the camera sees the rings at scales that differ by {spread[0]:.1%} and the "
                                 f"posts at scales that differ by {spread[1]:.1%}, more than {ONE_SCALE:.0%}")
    return {"share of the picture's width for one unit of length, ring by ring": [round(w, 6) for w in widths],
            "share of the picture's height for one unit of energy, post by post": [round(h, 6) for h in heights],
            "greatest difference of scale between two rings": round(spread[0], 6),
            "greatest difference of scale between two posts": round(spread[1], 6)}


def require_right_end(stage: studio.Stage, rings: list[dict], shapes: list[dict]) -> tuple[float, float]:
    """Stop unless the arrow that shrinks stands at the right-hand end of every ring and is seen at its full length.

    No other point of a ring's centre line may be seen further to the right than the point where the arrow shrinks,
    by more than RIGHT_END of the picture's width. The arrow drawn at that point must not be foreshortened: its
    length in the picture, at the scale at which its ring is seen, must be LENGTH times |psi| there to within
    ONE_SCALE. Returns the largest distance of the first kind found, in widths of the picture, and the largest share
    by which the length of such an arrow as seen differs from its full length.
    """
    worst, unlike = 0.0, 0.0
    for ring, shape in zip(rings, shapes):
        seen = np.array([stage.project(point)[0] for point in ring["curve"] + ring["centre"]])
        beyond = float(seen.max() - seen[ring["vanishing"]])
        if not beyond <= RIGHT_END:
            raise common.FigureError(f"{ring['name']}: the point where the arrow shrinks is not the ring's "
                                     f"right-hand end in the photograph: another point is {beyond:.4f} of the "
                                     f"width beyond it")
        worst = max(worst, beyond)
        there = shape["carried"] == ring["vanishing"]
        for start, vector in zip(shape["starts"][there], shape["vectors"][there]):
            (x0, y0), (x1, y1) = stage.project(start), stage.project(start + vector)
            long = float(np.hypot(x1 - x0, (y1 - y0) / ASPECT)) / breadth(stage, ring)
            off = abs(long / float(np.linalg.norm(vector)) - 1.0)
            if not off <= ONE_SCALE:
                raise common.FigureError(f"{ring['name']}: the arrow at the point where the field shrinks is seen "
                                         f"{long:.4f} long and is {np.linalg.norm(vector):.4f} long: the camera "
                                         f"foreshortens it")
            unlike = max(unlike, off)
    return worst, unlike


def require_seen(stage: studio.Stage, rings: list[dict], shapes: list[dict], made: list[dict]) -> list[float]:
    """Stop unless the camera sees, on every ring, the dark arrow where the field shrinks, or the ball there.

    A ray is cast from the camera to the middle of the shaft and to the middle of the head of that arrow, on its
    axis, and to the ball. The ball sits on the tube as a bead does, and the tube runs through its nearest side, so
    the ray to the ball is aimed at its rim about the tube, where that rim faces the camera. The first thing each
    ray meets must be that arrow, which is a model of its own, no further from the place aimed at than SEEN times
    the arrow's radius there, or the ball; not a tube, a post or another arrow. Returns, for each ring, the greatest
    distance found from the place aimed at, in radii of what is aimed at.
    """
    scene = stage.scene
    eye = np.array(scene.camera.matrix_world.translation)
    graph = scene.view_layers[0].depsgraph
    worst = []
    for ring, shape, models in zip(rings, shapes, made):
        if shape["ball"] is not None:
            along = geometry.tangent(ring["curve"])[0][ring["vanishing"]]
            towards = (eye - shape["ball"]) / np.linalg.norm(eye - shape["ball"])
            rim = towards - (towards @ along) * along
            aims = [(shape["ball"] + BALL * rim / np.linalg.norm(rim), BALL, models["ball"])]
        else:
            which = int(np.nonzero(shape["carried"] == ring["vanishing"])[0][0])
            start, vector = shape["starts"][which], shape["vectors"][which]
            length = float(np.linalg.norm(vector))
            shaft = float(thickness(vector[None, :])[0])
            tip = min(HEAD_LONG * shaft, 0.5 * length)
            aims = [(start + 0.5 * (length - tip) * vector / length, shaft, models["followed"]),
                    (start + (length - 0.5 * tip) * vector / length, 0.5 * HEAD * shaft, models["followed"])]
        furthest = 0.0
        for aim, radius, wanted in aims:
            way = aim - eye
            far = float(np.linalg.norm(way))
            hit, where, _, _, met, _ = scene.ray_cast(graph, tuple(eye), tuple(way / far), distance=2 * far)
            off = float(np.linalg.norm(np.array(where) - aim)) / radius if hit else np.inf
            if not (hit and met.name == wanted.name and off <= SEEN):
                raise common.FigureError(f"{ring['name']}: the camera does not see the arrow at the point where "
                                         f"the field shrinks, or the ball there: a ray to it first meets "
                                         f"{met.name if hit else 'nothing'!r}, {off:.2f} radii from the place "
                                         f"aimed at")
            furthest = max(furthest, off)
        worst.append(round(furthest, 4))
    return worst


def size(text: str) -> float:
    """The size of type of a line of lettering: the paper's own for mathematics, the smaller for words."""
    return common.BASE_PT if text.startswith("$") else common.SMALL_PT


def width(text: str) -> float:
    """The width of a line of lettering in printer's points, in the lettering's face at its size of type."""
    face = FontProperties(family=common.LETTERING)
    return float(TextPath((0, 0), text, size=size(text), prop=face).get_extents().width)


def require_lettering(stage: studio.Stage, rings: list[dict], shapes: list[dict], seen: np.ndarray,
                      places: list[float], foot: np.ndarray, top: np.ndarray) -> dict:
    """Stop unless the lettering has room under the model and the mark of the energy stands clear at its left.

    Under the rings: every ring must have at least one line of lettering and no more lines than there are
    baselines; every point that the camera is to show must be seen above the first line of the lettering, no
    letter of which rises further above its baseline than its size of type; and the lines under neighbouring
    rings, and the picture's edges, must be WORD_SPACE points apart. The mark is the picture of an upright line of
    the scene from ``foot`` to ``top``: it must be as high in the picture as the highest post, to within
    ONE_SCALE, with its foot above the lettering and its head inside the picture; its word, set on its side at the
    arrow's left in a line no higher than 1.2 times its size, must be shorter than the arrow and lie inside the
    picture; and the whole mark must stand to the left of everything drawn of the first ring. Returns the least
    space between two lines of lettering, in points, and where the mark stands.
    """
    common.style()
    across, _ = level()
    page = common.TEXT_WIDTH_IN * 72
    tall = page / ASPECT
    if not (len(WORDS) == len(rings) and all(1 <= len(words) <= len(LINES) for words in WORDS)):
        raise common.FigureError(f"the lettering does not give each of the {len(rings)} rings between one line and "
                                 f"{len(LINES)}, the number of baselines under the rings")
    ceiling = LINES[0] + common.BASE_PT / tall
    lowest = min(stage.project(point)[1] for point in seen)
    if not lowest >= ceiling:
        raise common.FigureError(f"the model reaches down to {lowest:.3f} of the picture's height, into the "
                                 f"lettering under the rings, which rises to {ceiling:.3f}")
    least = np.inf
    for line in range(len(LINES)):
        spans = [(x * page - 0.5 * width(words[line]), x * page + 0.5 * width(words[line]))
                 for x, words in zip(places, WORDS) if len(words) > line]
        if spans:
            least = min([least, spans[0][0], page - spans[-1][1]]
                        + [second[0] - first[1] for first, second in zip(spans[:-1], spans[1:])])
    if not least >= WORD_SPACE:
        raise common.FigureError(f"the lettering under the rings is too close: {least:.1f} points between two "
                                 f"neighbours or to the picture's edge, less than {WORD_SPACE:.0f}")
    (x0, y0), (x1, y1) = stage.project(foot), stage.project(top)
    post = stage.project(rings[SADDLE]["top"])[1] - stage.project(rings[SADDLE]["foot"])[1]
    if not (post > 0 and abs((y1 - y0) - post) <= ONE_SCALE * post):
        raise common.FigureError(f"the mark of the energy is {y1 - y0:.4f} of the picture high, and the highest "
                                 f"post {post:.4f}")
    left = min(x0, x1) - WORD_GAP - 1.2 * size(MARKED) / page
    if not (y0 >= ceiling and y1 <= 1 - INSIDE and width(MARKED) / tall <= 2 * min(WORD_AT, 1 - WORD_AT) * (y1 - y0)
            and left >= INSIDE):
        raise common.FigureError("the mark of the energy, or its word, does not lie inside the picture above the "
                                 "lettering")
    first = shapes[0]
    reach = np.concatenate([first["starts"], first["starts"] + first["vectors"]])
    reach = reach - HEAD * np.tile(thickness(first["vectors"]), 2)[:, None] * across
    nearest = min(stage.project(point)[0] for point in reach)
    if not max(x0, x1) + TICK + INSIDE <= nearest:
        raise common.FigureError("the mark of the energy does not stand to the left of the first ring")
    return {"least space between the lettering under two rings, or to the picture's edge, in points": round(least, 2),
            "the mark of the energy, from its foot to its head, in the picture": [round(float(v), 4)
                                                                                  for v in (x0, y0, x1, y1)],
            "height of the highest post in the picture": round(post, 4)}


def energy_mark(foot: np.ndarray, top: np.ndarray) -> Callable:
    """What ``stage.overlay`` is to draw beside the posts: an upright arrow as high as the highest post, with its word.

    The arrow runs from the place of ``foot``, a point at the level of the plate's top, to the place of ``top``,
    the same point raised by the height of the highest post.
    """

    def draw(ax, project) -> None:
        """Draw the arrow, a short foot under it, and the word on its side along it, reading upwards."""
        (x0, y0), (x1, y1) = project(foot), project(top)
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), annotation_clip=False,
                    arrowprops=dict(arrowstyle="-|>,head_length=0.6,head_width=0.24", color=common.INK, lw=0.8,
                                    shrinkA=0.0, shrinkB=0.0))
        ax.plot([x0 - TICK, x0 + TICK], [y0, y0], color=common.INK, lw=0.8, solid_capstyle="butt")
        ax.text(x0 + WORD_AT * (x1 - x0) - WORD_GAP, y0 + WORD_AT * (y1 - y0), MARKED, ha="right", va="center",
                rotation=float(np.degrees(np.arctan2((y1 - y0) / ASPECT, x1 - x0))), fontsize=size(MARKED),
                color=common.INK)

    return draw


def main() -> None:
    """Read the six states, check what the figure says of them, build them, photograph them and letter them."""
    rings = states()
    ends = place(rings)
    shapes = [drawn(ring) for ring in rings]
    for ring, shape in zip(rings, shapes):
        require_to_scale(ring, shape)
    clear = require_clear(rings, shapes, ends)

    across, _ = level()
    stage = studio.Stage(__file__, extent=0.5 * (ends[1] - ends[0] + sum(ENDS)), aspect=ASPECT)
    seen, made = build(stage, rings, shapes, ends)
    foot = (ends[0] - MARK) * across + np.array([0.0, 0.0, PLATE[1]])
    top = foot + np.array([0.0, 0.0, rings[SADDLE]["height"]])
    stage.camera(azimuth=AZIMUTH, elevation=ELEVATION, fit=np.concatenate([seen, [foot, top]]), lens=LENS,
                 margin=MARGIN, room=ROOM)
    scales = require_one_scale(stage, rings)
    beyond, unlike = require_right_end(stage, rings, shapes)
    met = require_seen(stage, rings, shapes, made)
    places = [stage.project(ring["foot"])[0] for ring in rings]
    lettering = require_lettering(stage, rings, shapes, seen, places, foot, top)
    stage.overlay(energy_mark(foot, top))
    for x, words in zip(places, WORDS):
        for text, y in zip(words, LINES):
            stage.label(text, (x, y), va="baseline", size=size(text))

    stage.computed.update({
        "states": {ring["name"]: {
            "energy above E_0, read": ring["excess"], "radius, read": ring["radius"],
            "least modulus, read": ring["least"],
            "energy above E_0 of the curve and field drawn, computed here": round(ring["computed"], 12),
            "height of the post": round(ring["height"], 9) + 0.0,
            "winding of psi, by unwrapping its phase": ring["winding"],
            "linking number measured on the interpolant": None if ring["linking"] is None
            else round(ring["linking"], 6) + 0.0,
            "modulus at the point where the arrow shrinks": round(float(ring["modulus"][ring["vanishing"]]), 9),
            "arrows drawn": int(len(shape["carried"])),
            "arrows drawn dark": int(shape["followed"].sum()),
            "lettered": " ".join(words)} for ring, shape, words in zip(rings, shapes, WORDS)},
        "difference of the two circles from the closed form (16)": [rings[0]["off"], rings[-1]["off"]],
        "the saddle less the state where the field vanishes, in energy": round(
            rings[SADDLE]["excess"] - rings[VANISHING]["excess"], 9),
        "point where the field vanishes": rings[VANISHING]["vanishing"],
        "height of a post for one unit of energy": SCALE,
        "drawn length of a vector of modulus one": LENGTH, "radius of the tube": TUBE,
        "height of every ring above the top of its post": HELD,
        "camera, in degrees round the model and above it": [AZIMUTH, ELEVATION],
        "least clear distances": clear, "scales in the photograph": scales,
        "most by which a ring is seen to reach to the right of the point where the arrow shrinks, in widths of the "
        "picture": round(beyond, 6),
        "largest share by which the arrow at that point is seen longer or shorter than its full length": round(
            unlike, 6),
        "how far from the place aimed at a ray from the camera meets the arrow at that point, or the ball, in "
        "radii, ring by ring": met,
        "lettering": lettering})
    stage.finish([RESULT], "plot of computed numbers")


if __name__ == "__main__":
    main()
