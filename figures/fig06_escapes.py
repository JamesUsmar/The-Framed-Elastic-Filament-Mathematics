"""Figure 6: four ways a sequence of loops could fail to settle, and what the proof does about each (Section 3).

What it is for: a rendered model of the first lines and of Steps 1 and 3 of the proof of Theorem 3.1. The proof
takes a sequence of loops gamma_n, each with its field, whose energy stays below a bound, F_C <= M, and shows that
a subsequence of it settles towards a limiting loop that is still embedded. Four scenes stand in a row, one for
each of four ways in which a sequence of loops could fail to do so; the proof's other bounds, which keep the loops
from crumpling without limit and control their fields, are not shown. In each scene a solid blue tube is a loop, an
admissible shape, and thinner tubes of frosted grey are copies of it, shown for reference, that run towards a limit
that is not reached:

* growing without limit: larger and larger copies about the solid loop. The tension term gives L <= M / alpha_T.
* shrinking to a point: smaller and smaller copies inside the solid loop, down to a dot. The bending term gives,
  with Fenchel's theorem, L >= 4 pi^2 alpha_K / M.
* touching itself: copies whose waist narrows until, in the last of them, the two stretches of the loop meet. The
  Moebius term gives E_M <= M / alpha_ex, alpha_ex being positive as Definition 2.2 fixes it, and that bound keeps
  the limit embedded.
* sliding away: copies of the loop moved farther and farther to one side, away from the camera. This is not a
  matter of energy, which does not change when a loop is moved: the proof moves each loop back, gamma_n(0) = 0.

The figure shows the curve alone and no field v, because these steps of the proof concern the curve. Every shape is
chosen for illustration and nothing is to scale: no loop is offered as a minimiser of F_C, the copies are a list of
shapes and not a motion, the bound M has no value here and nothing measured is lettered. The loop is the flat curve
(h(sin phi) cos phi, HALF_LENGTH sin phi), whose half-width h narrows to a waist across its middle. In the first two
scenes the copies are that loop made larger or smaller about its middle. In the third they are the loop with its
waist closed half way and all the way; they leave the solid loop only about the waist, and at its two ends their
thinner tubes lie inside its tube. In the fourth the loop is turned a quarter of a turn and made smaller, and its
copies are the same curve moved.

Sources: that a bound on the Moebius energy keeps the limit of the loops embedded is the statement for which Step 3
cites Freedman, He and Wang (doi:10.2307/2946626) and von der Mosel (doi:10.1016/S0294-1449(99)80010-9), the entries
Freedman1994 and vonderMosel1999 of the paper. The Moebius energies in the record are computed by
``geometry.mobius_energy``, which follows the first of them, at points equally spaced along each loop
(``even_points``): at points spaced unequally its sum converges only slowly.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig06_escapes.jpg``, ``.blend`` and ``.json``; the record holds, for each scene, the
length, the bending integral and the Moebius energy of every loop drawn, the solid loop first (the Moebius energy
of the last copy of the third scene, whose stretches meet, is not computed), the change of each Moebius energy when
every second of its equally spaced points is left out, which says how far that energy is to be trusted, the radius
of the solid loop's tightest bend and the least distance between two of its points far apart along it, and also the
least widths of the waist in the third scene, the distances by which the copies of the fourth are moved, and the
rectangle of the floor that each scene covers.

Guards (each stops the script and nothing is written): those of ``figures/studio.py``, and
* every solid loop is embedded with clearance: its tightest bend has a radius of more than two tube radii, and the
  least distance between two of its points far apart along it is more than four tube radii; the same is asked of
  every copy, for its thinner tube, but of the last copy of the third scene, which is asked only not to fold on
  itself (``require_embedded``, in ``scene``);
* every loop drawn is resolved by its points, the upper third of its harmonics being negligible beside its largest,
  so that the derivatives behind the lengths and the bends are accurate (``require_resolved``, in ``scene``), the
  number of its points is even, so that every second point is the loop at half as many (``measures``), and the
  points at which its Moebius energy is computed lie equally spaced along it, to 1e-9 of their spacing
  (``even_points``);
* in the first scene the lengths (``geometry.length``) rise strictly from the solid loop through its copies, and in
  the second they fall strictly while the bending integrals rise strictly (``require_strictly``); the copies of
  both scenes are the solid loop made larger or smaller about one point, which in the second is the dot
  (``require_scaled``), and neighbouring loops, and the dot and the smallest loop, stay clear of each other
  (``require_apart``);
* in the third scene the least width of the waist falls strictly from the solid loop through its copies, each
  least width is measured across the waist, it is zero, to 1e-9, for the last copy and for no other, and the
  Moebius energy rises along the loops whose stretches do not meet, by more than its changes when the points are
  halved (``require_closing``); at the two ends of the loop each copy's tube lies inside the solid loop's tube
  (``require_hidden``);
* in the fourth scene each copy is the solid loop moved, point for point to 1e-9, the copies are moved farther and
  farther in one horizontal direction, the length (``geometry.length``), the bending integral and the Moebius
  energy of each copy are those of the solid loop to 1e-9 (``require_moved``), and neighbouring loops stay clear
  of each other (``require_apart``);
* the four scenes cover equal rectangles of the floor, neighbouring scenes stay clear of each other, and neither a
  tube nor the dot reaches the floor (``require_layout``).

How it is run: ``python figures/fig06_escapes.py`` from the repository's root; with ``FILAMENT_RENDER=draft``
it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import numpy as np

import common
import geometry
import studio

POINTS = 720                 # points of each loop
WIDTH, HALF_LENGTH = 1.22, 1.90      # the loop at scale one: the half-width its middle would have without a waist,
                                     # and half its length from end to end
TAPER = 0.10                 # the far end of the loop is this much narrower than its middle, the near end as much wider
WAIST, SPAN = 0.42, 0.42     # the waist of the loop: its depth as a share of the half-width, and its extent in sin phi
TUBE, COPY = 0.050, 0.040    # the radii of the tube of a solid loop and of the tube of a frosted copy
HEIGHT = 0.11                # the height of every loop's centre line above the floor
GROWING = (0.50, 0.74, 1.00)         # first scene: the scales of the solid loop and of its copies
SHRINKING = (1.00, 0.62, 0.30)       # second scene: the scales of the solid loop and of its copies
DOT = 0.075                  # second scene: the radius of the dot
PINCH = 0.34                 # third scene: the extent in sin phi of the part of the waist that closes
CLOSING = (0.0, 0.5, 1.0)    # third scene: how far the waist is closed in the solid loop and in its copies; at one
                             # the two stretches meet
ENDS = 0.80                  # third scene: where |sin phi| is at least this, a copy's tube lies inside the solid one
MOVED = 2                    # fourth scene: the number of copies
PITCH = 2.32                 # the distance between the middles of neighbouring scenes
CLEAR = 1.5                  # two tubes are clear of each other when their centre lines are farther apart than this
                             # many times their two radii together
FROSTED = dict(alpha=0.45, roughness=0.35, coat_weight=1.0, coat_roughness=0.08, shadow=0.7)    # the copies'
                             # material: the studio's frosted plastic, denser and under a clear coat, so that a thin
                             # tube of it catches the light, and with a lighter shadow on the floor
ELEVATION, LENS = 54.0, 200.0        # the camera: degrees above the floor, and a long lens, so that the four scenes
                                     # are seen from nearly the same direction
ROOM = (0.0, 0.0, 0.17, 0.100)       # the parts of the picture kept free at its left, right, bottom and top
TOLERANCE = 1e-9             # for what is said to be equal, or zero
RESOLVED = 1e-9              # a loop is resolved by its points when the upper third of its harmonics is below this
                             # share of its largest harmonic
PASSES = 8                   # the passes of Newton's method that space a loop's points equally along it
TITLE_Y, RELATION_Y, HEAD_Y = 0.112, 0.036, 0.935    # the baselines of the lettering, as fractions of the height
HYPOTHESIS = r"for loops with energy $F_C \leq M$"   # the bound under which the relations lettered hold
SCENES = (("growing without limit", r"$L \leq M/\alpha_T$"),
          ("shrinking to a point", r"$L \geq 4\pi^2\alpha_K/M$"),
          ("touching itself", r"$E_M \leq M/\alpha_{\mathrm{ex}}$"),
          ("sliding away", r"moved back: $\gamma(0) = 0$"))      # the title of each scene and the relation under it


def loop(closed: float = 0.0) -> np.ndarray:
    """The loop at scale one, flat in the plane z = 0 and centred at the origin, its waist closed as far as asked.

    It is the curve (h(sin phi) cos phi, HALF_LENGTH sin phi, 0), whose half-width at t = sin phi is
    h(t) = WIDTH (1 - TAPER t) (1 - WAIST exp(-(t / SPAN)^2)) (1 - closed exp(-(t / PINCH)^2)). The waist is across
    the middle of the loop, t = 0, where its two stretches are 2 WIDTH (1 - WAIST) (1 - closed) apart. With
    ``closed`` equal to one they meet there, at the points phi = 0 and phi = pi of the curve, and touch without
    crossing. Towards its two ends the loop is the same whatever ``closed`` is, to within exp(-(t / PINCH)^2).
    """
    phi = geometry.angles(POINTS)
    along = np.sin(phi)
    half = (WIDTH * (1.0 - TAPER * along) * (1.0 - WAIST * np.exp(-(along / SPAN) ** 2))
            * (1.0 - closed * np.exp(-(along / PINCH) ** 2)))
    return np.stack([half * np.cos(phi), HALF_LENGTH * along, np.zeros(POINTS)], axis=1)


def steps(curve: np.ndarray) -> np.ndarray:
    """The arc length that each point of a loop stands for, so that a sum over the points is an integral ds."""
    return geometry.tangent(curve)[1] * 2 * np.pi / len(curve)


def require_resolved(curve: np.ndarray, what: str) -> None:
    """Stop unless a loop is resolved by its points: the upper third of its harmonics negligible beside the largest.

    The lengths, the bends and the bending integrals rest on derivatives taken by harmonics (``geometry.deriv``),
    which are accurate only then. The loop's mean place is left out, so that a loop moved is judged as the loop
    itself.
    """
    spectrum = np.abs(np.fft.rfft(curve, axis=0))[1:]
    tail = float(spectrum[len(spectrum) * 2 // 3:].max() / spectrum.max())
    if not tail < RESOLVED:
        raise common.FigureError(f"{what} is not resolved by its {len(curve)} points: its highest harmonics are "
                                 f"{tail:.1e} of its largest")


def even_points(curve: np.ndarray) -> np.ndarray:
    """The same loop at as many points, but equally spaced along it, read from its harmonics.

    The loop's points are equally spaced in phi and resolve it (``require_resolved``), so that its harmonics give
    it at every phi. The distance along it from its first point is the integral of its speed, also written by its
    harmonics, and each of PASSES passes of Newton's method moves every point by the error of its distance divided
    by the speed there. Stops unless, after the last pass, no point's distance along the loop is off by more than
    the share TOLERANCE of the spacing.
    """
    count = len(curve)
    wave = np.fft.fftfreq(count, 1 / count)
    shape = np.fft.fft(curve, axis=0) / count
    harmonic = np.fft.fft(geometry.tangent(curve)[1]) / count
    mean, others = float(harmonic[0].real), wave != 0
    phi = geometry.angles(count)
    wanted = mean * phi
    for done in range(PASSES + 1):
        turn = np.exp(1j * np.outer(phi, wave[others]))
        error = mean * phi + np.real((turn - 1.0) @ (harmonic[others] / (1j * wave[others]))) - wanted
        if done < PASSES:
            phi = phi - error / (mean + np.real(turn @ harmonic[others]))
    if not float(np.abs(error).max()) <= TOLERANCE * mean * 2 * np.pi / count:
        raise common.FigureError(f"the points of a loop could not be spaced equally along it: a distance along it is "
                                 f"off by {np.abs(error).max():.2e}")
    return np.real(np.exp(1j * np.outer(phi, wave)) @ shape)


def measures(curve: np.ndarray, meets: bool = False) -> dict:
    """The length of a loop, its bending integral (of |K|^2 ds) and, unless its stretches meet, its Moebius energy.

    The Moebius energy is computed at points equally spaced along the loop (``even_points``), at which the sum of
    ``geometry.mobius_energy`` is accurate. With it goes its change when every second of those points is left out,
    which says how far the number is to be trusted. Stops if the number of points is odd, because every second
    point of the loop is then not the loop at half as many points.
    """
    if len(curve) % 2:
        raise common.FigureError(f"a loop has {len(curve)} points, an odd number, so that every second point of it "
                                 f"is not the loop at half as many points")
    out = {"length": geometry.length(curve), "bending": float((geometry.curvature(curve) ** 2).sum(1) @ steps(curve)),
           "Moebius": None, "halved": None}
    if not meets:
        even = even_points(curve)
        out["Moebius"] = geometry.mobius_energy(even)
        out["halved"] = abs(geometry.mobius_energy(even[::2]) - out["Moebius"])
    return out


def clearance(curve: np.ndarray) -> tuple[float, float, tuple[int, int]]:
    """The radius of a loop's tightest bend, the least distance between two points far apart along it, and the two.

    Two points are far apart when the loop between them, the shorter way round, is longer than half a turn of the
    tightest bend; nearer points are kept apart by the bend's radius itself.
    """
    step = steps(curve)
    bend = float(1.0 / np.sqrt((geometry.curvature(curve) ** 2).sum(1).max()))
    place = np.concatenate([[0.0], np.cumsum((step[:-1] + step[1:]) / 2)])
    along = np.abs(place[:, None] - place[None, :])
    along = np.minimum(along, float(step.sum()) - along)
    chord = np.linalg.norm(curve[:, None, :] - curve[None, :, :], axis=2)
    chord[along <= np.pi * bend] = np.inf
    first, second = np.unravel_index(int(np.argmin(chord)), chord.shape)
    return bend, float(chord[first, second]), (int(first), int(second))


def require_embedded(curve: np.ndarray, radius: float, what: str, meets: bool = False) -> tuple[float, float]:
    """Stop unless a tube of the given radius about a loop stays clear of itself; returns the two distances judged.

    The tightest bend must have a radius of more than two tube radii, and the least distance between two points far
    apart along the loop must be more than four tube radii. A loop whose two stretches are said to meet is asked
    the first of these only.
    """
    bend, least, _ = clearance(curve)
    if not bend > 2 * radius:
        raise common.FigureError(f"{what} folds on itself: its tightest bend has the radius {bend:.3f}, not more "
                                 f"than twice the tube's radius {radius:.3f}")
    if not meets and not least > 4 * radius:
        raise common.FigureError(f"{what} is not embedded with clearance: two of its stretches come within "
                                 f"{least:.3f}, not more than four tube radii ({4 * radius:.3f})")
    return bend, least


def require_strictly(values, rising: bool, what: str) -> None:
    """Stop unless the numbers given rise strictly from each to the next, or fall strictly if ``rising`` is false."""
    change = np.diff(np.asarray(values, dtype=float))
    if not ((change > 0).all() if rising else (change < 0).all()):
        raise common.FigureError(f"{what} are said to {'rise' if rising else 'fall'} strictly, and they are "
                                 f"{[round(float(value), 6) for value in values]}")


def require_apart(first: np.ndarray, second: np.ndarray, radii: float, what: str) -> None:
    """Stop unless two tubes are clear of each other: their centre lines farther apart than CLEAR times their radii."""
    gap = float(np.linalg.norm(first[:, None, :] - second[None, :, :], axis=2).min())
    if not gap > CLEAR * radii:
        raise common.FigureError(f"{what} are not clear of each other: they come within {gap:.3f}, not more than "
                                 f"{CLEAR * radii:.3f}")


def require_scaled(solid: np.ndarray, copy: np.ndarray, centre: np.ndarray, scale: float) -> None:
    """Stop unless a copy is the solid loop made larger or smaller by the given scale about the given point."""
    off = float(np.abs((copy - centre) - scale * (solid - centre)).max())
    if not off <= TOLERANCE:
        raise common.FigureError(f"a copy is said to be the solid loop at the scale {scale:.4f} about one point, "
                                 f"and it is {off:.2e} from that")


def scene(title: str, loops: list[np.ndarray], dot: np.ndarray | None = None, meets: bool = False) -> dict:
    """A scene as the figure keeps it: its solid loop, its copies, its dot if it has one, and what was measured.

    ``loops`` holds the solid loop first and then its copies; ``meets`` says that the two stretches of the last
    copy meet. Stops unless every loop is resolved by its points (``require_resolved``) and is embedded with
    clearance for its own tube (``require_embedded``).
    """
    last = len(loops) - 1
    names = [f"the solid loop of the scene {title!r}"] + [f"copy {place} of the scene {title!r}"
                                                          for place in range(1, len(loops))]
    for curve, name in zip(loops, names):
        require_resolved(curve, name)
    bend, least = require_embedded(loops[0], TUBE, names[0])
    for place, copy in enumerate(loops[1:], start=1):
        require_embedded(copy, COPY, names[place], meets=meets and place == last)
    measured = [measures(curve, meets=meets and place == last) for place, curve in enumerate(loops)]
    return {"title": title, "solid": loops[0], "copies": loops[1:], "dot": dot, "measured": measured,
            "bend": bend, "least": least, "more": {}}


def growing() -> dict:
    """The first scene: the loop at a small scale, solid, and larger and larger copies about it.

    Stops unless the lengths rise strictly from the solid loop through its copies, each copy is the solid loop made
    larger about its middle, and neighbouring loops stay clear of each other.
    """
    made = scene(SCENES[0][0], [scale * loop() for scale in GROWING])
    loops = [made["solid"]] + made["copies"]
    require_strictly([m["length"] for m in made["measured"]], True, "the lengths of the loops of the first scene")
    for copy, scale in zip(loops[1:], GROWING[1:]):
        require_scaled(loops[0], copy, np.zeros(3), scale / GROWING[0])
    for inner, outer in zip(loops[:-1], loops[1:]):
        require_apart(inner, outer, TUBE + COPY, "two neighbouring loops of the first scene")
    return made


def shrinking() -> dict:
    """The second scene: the loop at scale one, solid, and smaller and smaller copies inside it, down to a dot.

    Stops unless the lengths fall strictly and the bending integrals rise strictly from the solid loop through its
    copies, each copy is the solid loop made smaller about the dot, and the loops and the dot stay clear of each
    other.
    """
    dot = np.zeros(3)
    made = scene(SCENES[1][0], [scale * loop() for scale in SHRINKING], dot=dot)
    loops = [made["solid"]] + made["copies"]
    require_strictly([m["length"] for m in made["measured"]], False, "the lengths of the loops of the second scene")
    require_strictly([m["bending"] for m in made["measured"]], True,
                     "the bending integrals of the loops of the second scene")
    for copy, scale in zip(loops[1:], SHRINKING[1:]):
        require_scaled(loops[0], copy, dot, scale / SHRINKING[0])
    for outer, inner in zip(loops[:-1], loops[1:]):
        require_apart(outer, inner, TUBE + COPY, "two neighbouring loops of the second scene")
    require_apart(loops[-1], dot[None, :], DOT + COPY, "the dot and the smallest loop of the second scene")
    return made


def require_closing(loops: list[np.ndarray], measured: list[dict]) -> list[float]:
    """Stop unless the waist narrows strictly from loop to loop and closes in the last alone; returns the least widths.

    The least width of a loop's waist is the least distance between two of its points far apart along it
    (``clearance``). The two points must stand across the waist, one on each stretch and both within SPAN of the
    middle in sin phi. The least width must fall strictly along the loops and be zero, to TOLERANCE, for the last
    one and for no other. The Moebius energy of the loops whose stretches do not meet must rise from each to the
    next by more than the changes of the two energies when the points are halved (``measures``), taken together.
    """
    phi = geometry.angles(POINTS)
    widths = []
    for curve in loops:
        _, least, (first, second) = clearance(curve)
        across = np.cos(phi[first]) * np.cos(phi[second]) < 0
        if not across or max(abs(np.sin(phi[first])), abs(np.sin(phi[second]))) > SPAN:
            raise common.FigureError("the two nearest stretches of a loop of the third scene are not across its waist")
        widths.append(least)
    require_strictly(widths, False, "the least widths of the waist in the third scene")
    if not widths[-1] <= TOLERANCE:
        raise common.FigureError(f"the two stretches of the last copy of the third scene are said to meet, and they "
                                 f"are {widths[-1]:.2e} apart")
    if not min(widths[:-1]) > TOLERANCE:
        raise common.FigureError("the two stretches of a loop of the third scene meet before the last copy")
    energy = np.array([m["Moebius"] for m in measured[:-1]])
    doubt = np.array([m["halved"] for m in measured[:-1]])
    if not (np.diff(energy) > doubt[:-1] + doubt[1:]).all():
        raise common.FigureError(f"the Moebius energies of the loops of the third scene whose stretches do not meet "
                                 f"are said to rise by more than their changes when the points are halved, and "
                                 f"they are {energy.round(4).tolist()}, with the changes {doubt.round(4).tolist()}")
    return widths


def require_hidden(solid: np.ndarray, copy: np.ndarray) -> None:
    """Stop unless, at the two ends of the loop, a copy's tube lies inside the tube of the solid loop.

    The ends are where |sin phi| is at least ENDS. There each point of the copy must be within TUBE - COPY of the
    same point of the solid loop.
    """
    ends = np.abs(np.sin(geometry.angles(POINTS))) >= ENDS
    off = float(np.linalg.norm(copy[ends] - solid[ends], axis=1).max())
    if not off < TUBE - COPY:
        raise common.FigureError(f"at the ends of the loop a copy of the third scene leaves the solid loop's tube: "
                                 f"its centre line is {off:.4f} from the solid loop's")


def touching() -> dict:
    """The third scene: the loop at scale one, solid, and copies whose waist narrows until the two stretches meet.

    Stops unless the waist closes as ``require_closing`` asks and the copies' tubes are hidden at the two ends.
    """
    made = scene(SCENES[2][0], [loop(closed) for closed in CLOSING], meets=True)
    widths = require_closing([made["solid"]] + made["copies"], made["measured"])
    for copy in made["copies"]:
        require_hidden(made["solid"], copy)
    made["more"]["least widths of the waist, the solid loop first"] = [round(width, 6) for width in widths]
    return made


def require_moved(solid: np.ndarray, copies: list[np.ndarray], measured: list[dict]) -> list[float]:
    """Stop unless each copy is the solid loop moved, farther and farther one way; returns how far each is moved.

    Each copy less the solid loop must be one vector at every point, to TOLERANCE. Those vectors must be
    horizontal, point one way and grow strictly. The length, the bending integral and the Moebius energy of each
    copy must be those of the solid loop, to TOLERANCE.
    """
    moves = []
    for copy in copies:
        shift = copy - solid
        if not float(np.abs(shift - shift.mean(axis=0)).max()) <= TOLERANCE:
            raise common.FigureError("a copy of the fourth scene is said to be the solid loop moved, and its shape "
                                     "differs")
        moves.append(shift.mean(axis=0))
    moves = np.array(moves)
    far = np.linalg.norm(moves, axis=1)
    require_strictly(np.concatenate([[0.0], far]), True,
                     "the distances by which the copies of the fourth scene are moved")
    one_way = moves @ moves[0] / (far * far[0])
    if not (np.abs(moves[:, 2]) <= TOLERANCE).all() or not (one_way >= 1.0 - TOLERANCE).all():
        raise common.FigureError("the copies of the fourth scene are not moved in one horizontal direction")
    for name in ("length", "bending", "Moebius"):
        values = np.array([m[name] for m in measured])
        if not float(np.abs(values - values[0]).max()) <= TOLERANCE:
            raise common.FigureError(f"a copy of the fourth scene is said to be the solid loop moved, and its {name} "
                                     f"differs from the solid loop's by {np.abs(values - values[0]).max():.2e}")
    return [float(value) for value in far]


def sliding() -> dict:
    """The fourth scene: the loop turned a quarter of a turn, solid, and copies of it moved farther and farther back.

    The loop is made smaller, so that the scene is as wide as the others, and the copies are spaced so that it is
    as deep as they are. Stops unless the copies are the solid loop moved, as ``require_moved`` asks, and
    neighbouring loops stay clear of each other.
    """
    upright = loop()
    width, depth = np.ptp(upright[:, 0]), np.ptp(upright[:, 1])
    scale = width / depth
    turned = scale * np.stack([upright[:, 1], -upright[:, 0], upright[:, 2]], axis=1)
    back = 0.5 * (depth - scale * width)            # the nearest and the farthest loop are this far from the middle
    solid = turned + np.array([0.0, -back, 0.0])
    copies = [solid + np.array([0.0, (place + 1) * 2 * back / MOVED, 0.0]) for place in range(MOVED)]
    made = scene(SCENES[3][0], [solid] + copies)
    moves = require_moved(solid, copies, made["measured"])
    for near, far in zip([solid] + copies[:-1], copies):
        require_apart(near, far, TUBE + COPY, "two neighbouring loops of the fourth scene")
    made["more"]["distances by which the copies are moved"] = [round(move, 6) for move in moves]
    return made


def require_layout(scenes: list[dict], centres: list[np.ndarray]) -> list[list[float]]:
    """Stop unless the scenes cover equal rectangles of the floor and stay clear of each other and of the floor.

    The rectangle of a scene is the least one, with sides along x and y, that holds the centre lines of its loops.
    Returns the width and the depth of each rectangle.
    """
    boxes = []
    for made, centre in zip(scenes, centres):
        points = np.concatenate([made["solid"]] + made["copies"]) + centre
        boxes.append((points[:, 0].min(), points[:, 0].max(), points[:, 1].min(), points[:, 1].max()))
        lowest = [points[:, 2].min() - TUBE] + ([] if made["dot"] is None else [(made["dot"] + centre)[2] - DOT])
        if not min(lowest) > 0.0:
            raise common.FigureError(f"a tube or the dot of the scene {made['title']!r} reaches the floor")
    boxes = np.array(boxes)
    sizes = np.stack([boxes[:, 1] - boxes[:, 0], boxes[:, 3] - boxes[:, 2]], axis=1)
    if not float(np.abs(sizes - sizes[0]).max()) <= TOLERANCE:
        raise common.FigureError(f"the four scenes are said to cover equal rectangles of the floor, and theirs are "
                                 f"{sizes.round(6).tolist()}")
    if not (boxes[1:, 0] - boxes[:-1, 1] > 2 * CLEAR * TUBE).all():
        raise common.FigureError("two neighbouring scenes are not clear of each other")
    return sizes.round(6).tolist()


def record(scenes: list[dict], sizes: list[list[float]]) -> dict:
    """What the figure's record says of the loops drawn: their measures, scene by scene, the solid loop first."""
    out = {}
    for made, size in zip(scenes, sizes):
        entry = {"radius of the tightest bend of the solid loop": round(made["bend"], 6),
                 "least distance between points far apart along the solid loop": round(made["least"], 6)}
        for name, words in (("length", "lengths"), ("bending", "bending integrals"), ("Moebius", "Moebius energies"),
                            ("halved", "changes of the Moebius energies when the points are halved")):
            entry[f"{words}, the solid loop first"] = [None if m[name] is None else round(m[name], 6)
                                                       for m in made["measured"]]
        entry.update(made["more"])
        entry["width and depth of the rectangle of the floor covered"] = size
        out[made["title"]] = entry
    return out


def main() -> None:
    """Build the four scenes, check what the figure says of them, photograph them and letter them."""
    stage = studio.Stage(__file__, extent=1.5 * PITCH + 1.2, aspect=2.2)
    scenes = [growing(), shrinking(), touching(), sliding()]
    centres = [np.array([(place - (len(scenes) - 1) / 2) * PITCH, 0.0, HEIGHT]) for place in range(len(scenes))]
    stage.computed.update(record(scenes, require_layout(scenes, centres)))

    blue, frosted = stage.enamel(common.BLUE), stage.ghost(**FROSTED)
    seen = []
    for made, centre in zip(scenes, centres):
        stage.tube(made["solid"] + centre, TUBE, blue, name=f"Loop, {made['title']}")
        for place, copy in enumerate(made["copies"], start=1):
            stage.tube(copy + centre, COPY, frosted, name=f"Copy {place}, {made['title']}")
        if made["dot"] is not None:
            stage.sphere(made["dot"] + centre, DOT, frosted, name=f"Dot, {made['title']}")
        seen += [made["solid"] + centre] + [copy + centre for copy in made["copies"]]
    seen = np.concatenate(seen)

    stage.camera(azimuth=0, elevation=ELEVATION, fit=seen, lens=LENS, margin=1.04, room=ROOM)
    for (title, relation), centre in zip(SCENES, centres):
        across = stage.project(centre)[0]
        stage.label(title, (across, TITLE_Y), va="baseline")
        stage.label(relation, (across, RELATION_Y), va="baseline")
    stage.label(HYPOTHESIS, (stage.project(seen[np.argmin(seen[:, 0])])[0], HEAD_Y), ha="left", va="baseline")
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
