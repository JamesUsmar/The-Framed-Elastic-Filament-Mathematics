"""Figure 20: one energy, two laws of motion (Section 6.1).

What it is for: a rendered model of the first two paragraphs of Section 6.1, Dynamics. F_C scores shapes that stand
still and does not itself select a law by which they move in time: a dissipative law needs a metric on the space of
filaments and a conservative law a kinetic energy, and either is added structure that is not unique. For the one
such choice the section examines, at alpha_ex = 0, F_C does not increase along a smooth solution of the gradient
flow, energy is constant along a smooth solution of the Lagrangian law, and the linearisation of each law at the
circles of Theorem 4.4 has no exponentially growing mode: apart from the six symmetry modes, every mode decays under
the first law and oscillates under the second (computer-assisted, as Section 6.1 says).

Two plaster bowls, turned from one profile, stand side by side. Each stands for F_C near one of the round loops, the
circles of Theorem 4.4, and its lowest point for that loop; a steel ball in it stands for a shape near the loop. In
the left-hand bowl, under the dissipative law examined, the ball's track, a thin orange tube lying on the surface,
runs straight down the slope from its starting point, well up the side, to the lowest point; frosted balls, shown
for reference, mark earlier places of the ball, closer together towards the bottom, and the steel ball is near the
bottom. In the right-hand bowl, under the conservative law examined, the track runs from a starting point at the
same height down through the lowest point and up to the same height on the far side; frosted balls mark earlier
places and the steel ball is part-way up the far side. A grey dashed ring lies on each hollow at the height of the
starting points, for reference: it passes through the start of both tracks and through the far end of the right-hand
one. Both tracks lie in the vertical plane through the two bowls' axes and start on the left-hand side of their bowl
as the camera sees it, so that the balls' places read from left to right, and the camera faces that plane from
straight in front, looking down on it, so that points of the tracks at one height are at one height in the picture.

Everything is chosen for illustration and nothing is to scale: the bowls and balls are a picture of the statement,
not a computation; no law is derived from F_C, no motion is computed, and no height is a value of F_C. The hollow of
each bowl is the paraboloid z = BOTTOM + DEPTH (rho / RIM)^2, chosen for its smooth lowest point. The places of the
balls are chosen too: on the left they come closer together towards the bottom, as a motion that slows as it
settles; on the right they lie START cos(k pi / 4) from the axis, k = 0, 1, 2, 3, counted towards the starting side,
the places of a simple swing at equal steps of time. A space of shapes of infinitely many dimensions is drawn as a
bowl of two, and each bowl shows one small wobble: the picture says nothing of large motions, of the six symmetry
modes, which move the loop rigidly or turn its field by one angle, of alpha_ex > 0, or of laws other than the two
examined. No cited work is drawn on.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig19_two_laws_of_motion.jpg``, ``.blend`` and ``.json``; the record holds the height of
the start of both tracks and of the far end of the right-hand track, the places of the balls, the distances between
neighbouring balls of each bowl, the largest errors of the hollow drawn and of a ball's distance from it, and the
largest difference between the heights in the picture of the three ends of the tracks that are said to be level.

Guards (each stops the script with a ``FigureError`` before anything is rendered or written): those of
``figures/studio.py``, and

* ``require_same_bowls``: the two bowls are turned from the same profile, the same array point for point;
* ``require_hollow``: the hollow of that profile lies on the paraboloid on which the tracks, balls and rings are
  placed, to 1e-12, and falls strictly from the rim to its lowest point on the axis;
* ``require_same_start``: the two tracks start at the same height, to 1e-9;
* ``require_settling``: along the left-hand track the height falls strictly from the start to the lowest point of
  the bowl, at which it ends, both on the surface and along the tube's centre line;
* ``require_swinging``: the two ends of the right-hand track are at the same height, to 1e-9, on the surface and
  along the tube's centre line, and the track falls strictly to the lowest point of the bowl, passes through it, and
  rises strictly from it;
* ``require_resting``: every ball rests on the surface: its centre is one ball radius from the nearest point of the
  hollow, along the surface's normal there, to 1e-6;
* ``require_along``: every ball touches the surface on its bowl's track, to 1e-6 more than the chords of the track's
  points fall short of the surface;
* ``require_spacing``: no two balls of a bowl overlap; on the left, the places come strictly nearer to the axis and
  the distances between neighbouring balls fall strictly towards the bottom; on the right, the steel ball is part-way
  up the far side, between the lowest point and the far end of the track;
* ``require_ring``: every dash of each grey ring lies on the hollow, to 1e-12, at the height at which the tracks
  start, to 1e-9;
* ``require_level_in_picture``: once the camera is placed, the starts of both tracks and the far end of the
  right-hand track are at one height in the picture, to 1e-6 of its height (the camera's projection is computed in
  single precision), so that the picture shows them level as the model has them.

How it is run: ``python figures/fig19_two_laws_of_motion.py`` from the repository's root; with
``FILAMENT_RENDER=draft`` it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import numpy as np

import common
import studio

RIM = 1.0                    # the radius of each bowl's hollow at its rim: the unit of length of the model
DEPTH = 0.48                 # the depth of the hollow, from its rim down to its lowest point
BOTTOM = 0.11                # the height of the hollow's lowest point above the floor
WALL = 0.06                  # the thickness of each bowl's wall, along the hollow's normal
SHOULDER = 0.36              # the outer wall lies under the hollow from this distance from the axis out to the rim
FOOT, CHAMFER = 0.42, 0.012  # the radius of the foot ring on the floor, and the chamfer at its edge
OUTSIDE = 48                 # points of the profile of the outer wall
SAMPLES = 96                 # points of the profile of the hollow, from its rim to its axis
SIDES = 192                  # the sides of each turned bowl
PITCH = 2.46                 # the distance between the axes of the two bowls
BALL = 0.085                 # the radius of every ball
BALL_SIDES = 128             # the sides of each ball's mesh, enough that the steel balls' reflections stay round
TRACK = 0.017                # the radius of the orange tube of each track
STEPS = 400                  # points of a track from its start to the lowest point
START = 0.86                 # both tracks start this far from the axis
SIDE = -1                    # the side of each bowl on which they start: -1 is the left as the camera sees it, so
                             # that the balls' places read from left to right
SETTLING = (0.86, 0.52, 0.26, 0.07)         # left: the balls' distances from the axis on the starting side, the
                                            # frosted balls first and the steel ball last
SWINGING = (1.0, np.sqrt(0.5), 0.0, -np.sqrt(0.5))     # right: cos(k pi / 4), k = 0 to 3, the shares of START at which
                                                       # the balls stand on the starting side (on the far side where
                                                       # negative), the frosted balls first and the steel ball last
DASHES, DASH = 44, 0.5       # the grey ring at the starting height: its dashes, and the share of its slot each fills
RING = 0.0065                # the radius of the grey ring's tube
FROSTED = dict(alpha=0.45, roughness=0.35, coat_weight=1.0, coat_roughness=0.08, shadow=0.7)    # the reference
                             # balls: the studio's frosted plastic, under a clear coat, with a lighter shadow
PLASTER = "#cdc7bd"          # the bowls: a plaster a shade darker than the backdrop, so that they stand off it
ELEVATION, LENS = 32.0, 100.0          # the camera: degrees above the floor, and the lens, square on to the tracks
ROOM = (0.0, 0.0, 0.11, 0.17)          # the parts of the picture kept free at its left, right, bottom and top
TITLE_Y, SHARED_Y = 0.900, 0.052       # the heights of the lettering's middles, as fractions of the picture's height
TITLES = ("the dissipative law examined:\na small wobble dies away",
          "the conservative law examined:\na small wobble keeps swinging")   # over the left-hand and right-hand bowls
SHARED = r"the same energy $F_C$ in both: it does not say which law holds"
TOLERANCE = 1e-12            # for points said to lie on the surface, or at its lowest point
LEVEL = 1e-9                 # for heights said to be equal
REST = 1e-6                  # for a ball said to rest on the surface
PICTURE = 1e-6               # for heights in the picture said to be equal, as fractions of its height
PASSES = 12                  # the passes of Newton's method that find the point of the hollow nearest to a ball


def hollow(s):
    """The height of the hollow's surface at the signed distance s from its axis, along a line through the axis."""
    return BOTTOM + DEPTH * (np.asarray(s, dtype=float) / RIM) ** 2


def slope(s):
    """The slope of the hollow's surface, dz/ds, at the signed distance s from its axis."""
    return 2 * DEPTH * np.asarray(s, dtype=float) / RIM ** 2


def normal(s) -> np.ndarray:
    """The unit normal of the hollow at the signed distance s from its axis, pointing up into it, as (along s, up)."""
    rise = slope(s)
    size = np.sqrt(1 + rise ** 2)
    return np.stack([-rise / size, 1 / size], axis=-1)


def profile() -> np.ndarray:
    """The profile of a bowl, as (radius, height) points: from the middle of its foot out to the foot ring, up the outer
    wall, which lies WALL under the hollow, over a round lip and down the hollow to its lowest point; the last
    SAMPLES + 1 points are the hollow, from its rim to its axis."""
    radii = RIM * (1 - np.arange(SAMPLES + 1) / SAMPLES)
    inner = np.stack([radii, hollow(radii)], axis=1)
    under = np.linspace(SHOULDER, RIM, OUTSIDE)
    wall = np.stack([under, hollow(under)], axis=1) - WALL * normal(under)
    across = normal(RIM)                                          # from the outer edge of the rim to its inner edge
    along = np.array([across[1], -across[0]])                     # up the wall, outwards
    turn = np.linspace(0, np.pi, 15)[1:-1]
    lip = (wall[-1] + inner[0]) / 2 + WALL / 2 * (np.cos(turn)[:, None] * -across + np.sin(turn)[:, None] * along)
    foot = np.array([(0.0, 0.0), (FOOT - CHAMFER, 0.0), (FOOT, CHAMFER)])
    return np.concatenate([foot, wall, lip, inner])


def on_surface(axis: np.ndarray, s, lift: float) -> np.ndarray:
    """Points of the vertical plane through the bowl's axis and along x: the hollow at the signed distances s from the
    axis, lifted by the given height along the surface's normal."""
    s = np.atleast_1d(np.asarray(s, dtype=float))
    n = normal(s)
    return axis + np.stack([s + lift * n[:, 0], np.zeros_like(s), hollow(s) + lift * n[:, 1]], axis=1)


def track(axis: np.ndarray, s: np.ndarray) -> dict:
    """A track at the signed distances s from the axis: the points of the hollow, and the centre line of its tube."""
    return {"axis": axis, "s": s, "surface": on_surface(axis, s, 0.0), "line": on_surface(axis, s, TRACK)}


def settling(axis: np.ndarray) -> tuple[dict, np.ndarray]:
    """The left-hand bowl: a track from the start straight down to the lowest point, and the places of its balls."""
    s = SIDE * START * (1 - np.arange(STEPS + 1) / STEPS)
    return track(axis, s), SIDE * np.array(SETTLING)


def swinging(axis: np.ndarray) -> tuple[dict, np.ndarray]:
    """The right-hand bowl: a track from the start down through the lowest point and up to the same height on the far
    side, and the places of its balls."""
    down = SIDE * START * (1 - np.arange(STEPS + 1) / STEPS)
    s = np.concatenate([down, -down[-2::-1]])
    return track(axis, s), SIDE * START * np.array(SWINGING)


def ring(axis: np.ndarray) -> list[dict]:
    """The dashes of the grey ring at the starting height: pieces of the circle of the hollow at the distance START
    from the axis, one centred on each track's start and on the far end of the right-hand track, each with its points
    on the surface and the centre line of its tube."""
    slot = 2 * np.pi / DASHES
    across = normal(START)
    dashes = []
    for k in range(DASHES):
        phi = slot * (k + DASH * np.linspace(-0.5, 0.5, 9))
        flat = np.stack([np.cos(phi), np.sin(phi)], axis=1)
        surface = axis + np.concatenate([START * flat, np.full((len(phi), 1), float(hollow(START)))], axis=1)
        lift = np.concatenate([across[0] * flat, np.full((len(phi), 1), across[1])], axis=1)
        dashes.append({"surface": surface, "line": surface + RING * lift})
    return dashes


def nearest(rho: float, z: float) -> tuple[float, float]:
    """The point of the hollow nearest to the point (rho, z) of a vertical plane through its axis, rho being the
    distance from the axis: its signed distance from the axis in that plane, and the distance between the two points."""
    grid = np.linspace(-RIM, RIM, 4001)
    sigma = float(grid[np.argmin((grid - rho) ** 2 + (hollow(grid) - z) ** 2)])
    bend = 2 * DEPTH / RIM ** 2
    for _ in range(PASSES):
        gap = float(hollow(sigma)) - z
        rise = float(slope(sigma))
        sigma -= ((sigma - rho) + gap * rise) / (1 + rise ** 2 + gap * bend)
        sigma = float(np.clip(sigma, -RIM, RIM))
    return sigma, float(np.hypot(sigma - rho, float(hollow(sigma)) - z))


def require_same_bowls(profiles: list[np.ndarray]) -> None:
    """Stop unless the bowls are turned from the same profile, the same array point for point."""
    for other in profiles[1:]:
        if other.shape != profiles[0].shape or not np.array_equal(other, profiles[0]):
            raise common.FigureError("the two bowls are said to be the same, and their profiles differ")


def require_hollow(shape: np.ndarray) -> float:
    """Stop unless the profile's hollow lies on the paraboloid on which the tracks and balls are placed, and falls
    strictly from the rim to its lowest point on the axis; returns the largest departure from the paraboloid."""
    inner = shape[-(SAMPLES + 1):]
    away = float(np.abs(inner[:, 1] - hollow(inner[:, 0])).max())
    if away > TOLERANCE:
        raise common.FigureError(f"the hollow drawn leaves the surface the balls rest on, by {away:.2e}")
    if not ((np.diff(inner[:, 1]) < 0).all() and inner[-1, 0] == 0.0 and abs(inner[-1, 1] - BOTTOM) <= TOLERANCE):
        raise common.FigureError("the hollow does not fall strictly to a lowest point on its axis")
    return away


def require_same_start(left: dict, right: dict) -> float:
    """Stop unless the two tracks start at the same height; returns that height."""
    for what in ("surface", "line"):
        if abs(left[what][0, 2] - right[what][0, 2]) > LEVEL:
            raise common.FigureError(f"the two tracks are said to start at one height, and they start at "
                                     f"{left[what][0, 2]:.9f} and {right[what][0, 2]:.9f}")
    return float(left["surface"][0, 2])


def lowest(path: dict, at: int) -> bool:
    """Whether the point of a track with the given index is the lowest point of its bowl's hollow."""
    point = path["surface"][at]
    return bool(np.hypot(*(point[:2] - path["axis"][:2])) <= TOLERANCE and abs(point[2] - BOTTOM) <= TOLERANCE)


def require_settling(path: dict) -> None:
    """Stop unless the height falls strictly along the left-hand track, from its start to the lowest point of the
    bowl, at which it ends."""
    for what in ("surface", "line"):
        if not (np.diff(path[what][:, 2]) < 0).all():
            raise common.FigureError(f"the height does not fall strictly along the left-hand track ({what})")
    if not lowest(path, -1):
        raise common.FigureError("the left-hand track does not end at the lowest point of its bowl")


def require_swinging(path: dict) -> float:
    """Stop unless the ends of the right-hand track are at one height and the track falls strictly to the lowest point
    of the bowl, passes through it and rises strictly from it; returns the height of the far end."""
    for what in ("surface", "line"):
        z = path[what][:, 2]
        if abs(z[0] - z[-1]) > LEVEL:
            raise common.FigureError(f"the right-hand track is said to rise to the height it started at, and it ends "
                                     f"{z[-1] - z[0]:+.2e} from it ({what})")
        bottom = int(np.argmin(z))
        if not (0 < bottom < len(z) - 1 and (np.diff(z[:bottom + 1]) < 0).all() and (np.diff(z[bottom:]) > 0).all()):
            raise common.FigureError(f"the right-hand track does not fall to one lowest point and rise again ({what})")
    if not lowest(path, int(np.argmin(path["surface"][:, 2]))):
        raise common.FigureError("the right-hand track does not pass through the lowest point of its bowl")
    return float(path["surface"][-1, 2])


def require_resting(centres: np.ndarray, axis: np.ndarray) -> float:
    """Stop unless every ball rests on the hollow: its centre is one ball radius from the nearest point of the surface,
    along the surface's normal there; returns the largest error."""
    worst = 0.0
    for centre in centres:
        local = centre - axis
        rho = float(np.hypot(local[0], local[1]))
        sigma, distance = nearest(rho, float(local[2]))
        direction = np.array([rho - sigma, local[2] - float(hollow(sigma))]) / distance
        error = max(abs(distance - BALL), float(np.abs(direction - normal(sigma)).max()))
        if error > REST:
            raise common.FigureError(f"a ball is said to rest on the surface, and its centre is {distance:.6f} from "
                                     f"it, not {BALL}")
        worst = max(worst, error)
    return worst


def require_along(centres: np.ndarray, path: dict) -> None:
    """Stop unless every ball touches the surface on the track: the foot of its centre on the hollow lies on the
    track's line of points on the surface, to REST more than the most by which a chord of that line falls short of the
    surface between its two points."""
    line = path["surface"]
    middles = on_surface(path["axis"], (path["s"][:-1] + path["s"][1:]) / 2, 0.0)
    sag = float(np.linalg.norm(middles - (line[:-1] + line[1:]) / 2, axis=1).max())
    for centre in centres:
        local = centre - path["axis"]
        rho = float(np.hypot(local[0], local[1]))
        sigma, _ = nearest(rho, float(local[2]))
        across = local[:2] / rho if rho > 0 else np.array([1.0, 0.0])      # a ball on the axis: any direction will do
        foot = path["axis"] + np.array([sigma * across[0], sigma * across[1], float(hollow(sigma))])
        start, step = line[:-1], np.diff(line, axis=0)
        t = np.clip(((foot - start) * step).sum(1) / (step * step).sum(1), 0, 1)
        gap = float(np.linalg.norm(start + t[:, None] * step - foot, axis=1).min())
        if gap > REST + sag:
            raise common.FigureError(f"a ball is said to stand on its track, and it touches the surface {gap:.2e} "
                                     "from it")


def require_spacing(left: np.ndarray, right: np.ndarray, places: tuple[np.ndarray, np.ndarray]) -> list[float]:
    """Stop unless no two balls of a bowl overlap, the left-hand balls come nearer to the axis with gaps that fall
    strictly towards the bottom, and the right-hand steel ball is part-way up the far side; returns the left gaps."""
    for centres in (left, right):
        apart = np.linalg.norm(centres[:, None] - centres[None, :], axis=2) + 4 * BALL * np.eye(len(centres))
        if apart.min() <= 2 * BALL:
            raise common.FigureError("two balls of one bowl overlap")
    settle, swing = SIDE * places[0], SIDE * places[1]           # distances from the axis on the starting side
    gaps = np.linalg.norm(np.diff(left, axis=0), axis=1)
    if not ((np.diff(settle) < 0).all() and settle[-1] > 0 and (np.diff(gaps) < 0).all()):
        raise common.FigureError("the left-hand balls are said to come closer together towards the bottom, and do not")
    if not -START < swing[-1] < 0:
        raise common.FigureError("the right-hand steel ball is said to be part-way up the far side, and is not")
    return [round(float(g), 6) for g in gaps]


def require_ring(dashes: list[dict], axis: np.ndarray, height: float) -> None:
    """Stop unless every dash of a grey ring lies on the hollow at the height at which the tracks start."""
    for dash in dashes:
        local = dash["surface"] - axis
        if np.abs(local[:, 2] - hollow(np.hypot(local[:, 0], local[:, 1]))).max() > TOLERANCE:
            raise common.FigureError("a dash of the grey ring is not on the hollow")
        if np.abs(dash["surface"][:, 2] - height).max() > LEVEL:
            raise common.FigureError("the grey ring is said to be at the height at which the tracks start, and is not")


def require_level_in_picture(stage: studio.Stage, left: dict, right: dict) -> float:
    """Stop unless the picture shows level what the model has level: the starts of both tracks and the far end of the
    right-hand track at one height in the picture; returns the largest difference, as a fraction of its height."""
    heights = [stage.project(point)[1] for point in (left["surface"][0], right["surface"][0], right["surface"][-1])]
    spread = float(max(heights) - min(heights))
    if spread > PICTURE:
        raise common.FigureError(f"the starts of the tracks and the far end of the right-hand one are said to be "
                                 f"level, and in the picture their heights differ by {spread:.2e} of its height")
    return spread


def main() -> None:
    """Build the two bowls, their tracks, balls and rings, check what the figure says of them, photograph them and
    letter them."""
    axes = [np.array([-PITCH / 2, 0.0, 0.0]), np.array([PITCH / 2, 0.0, 0.0])]
    profiles = [profile() for _ in axes]
    stage = studio.Stage(__file__, extent=PITCH / 2 + float(profiles[0][:, 0].max()), aspect=2.2)
    require_same_bowls(profiles)
    away = require_hollow(profiles[0])

    left, settle = settling(axes[0])
    right, swing = swinging(axes[1])
    start = require_same_start(left, right)
    require_settling(left)
    end = require_swinging(right)
    balls = [on_surface(axes[0], settle, BALL), on_surface(axes[1], swing, BALL)]
    worst = max(require_resting(balls[0], axes[0]), require_resting(balls[1], axes[1]))
    require_along(balls[0], left)
    require_along(balls[1], right)
    gaps = require_spacing(balls[0], balls[1], (settle, swing))
    rings = [ring(axis) for axis in axes]
    for dashes, axis in zip(rings, axes):
        require_ring(dashes, axis, start)
    stage.computed.update({
        "height of the start of both tracks above the floor": round(start, 9),
        "height of the far end of the right-hand track above the floor": round(end, 9),
        "signed distances of the left-hand balls from the axis along x, the steel ball last":
            [round(float(p), 6) + 0.0 for p in settle],                  # + 0.0 writes the place on the axis as 0.0
        "signed distances of the right-hand balls from the axis along x, the steel ball last":
            [round(float(p), 6) + 0.0 for p in swing],
        "distances between the centres of neighbouring left-hand balls": gaps,
        "distances between the centres of neighbouring right-hand balls":
            [round(float(g), 6) for g in np.linalg.norm(np.diff(balls[1], axis=0), axis=1)],
        "largest error of a ball's distance from the surface": float(f"{worst:.3e}"),
        "largest departure of the hollow drawn from the paraboloid": float(f"{away:.3e}"),
    })

    plaster, orange = stage.material("satin", PLASTER), stage.enamel(common.ORANGE)
    steel, frosted, grey = stage.metal(roughness=0.14), stage.ghost(**FROSTED), stage.material("satin", common.GREY)
    seen = []
    for name, axis, shape, path, centres, dashes in (("left", axes[0], profiles[0], left, balls[0], rings[0]),
                                                    ("right", axes[1], profiles[1], right, balls[1], rings[1])):
        stage.turned([tuple(p) for p in shape], axis, (0, 0, 1), plaster, name=f"Bowl, {name}", sides=SIDES)
        stage.tube(path["line"], TRACK, orange, closed=False, name=f"Track, {name}")
        for place, centre in enumerate(centres):
            last = place == len(centres) - 1
            stage.sphere(centre, BALL, steel if last else frosted, sides=BALL_SIDES,
                         name=f"{'Steel' if last else 'Frosted'} ball {place + 1}, {name}")
        for k, dash in enumerate(dashes):
            stage.tube(dash["line"], RING, grey, closed=False,
                       name=f"Ring at the starting height, dash {k + 1}, {name}")
        turn = 2 * np.pi * np.arange(64) / 64
        seen += [axis + np.stack([r * np.cos(turn), r * np.sin(turn), np.full(64, z)], axis=1) for r, z in shape]
    stage.camera(azimuth=0, elevation=ELEVATION, fit=np.concatenate(seen), lens=LENS, margin=1.05, room=ROOM)
    stage.computed["largest difference of the heights in the picture of the ends said to be level"] = float(
        f"{require_level_in_picture(stage, left, right):.3e}")
    for title, axis in zip(TITLES, axes):
        stage.label(title, (stage.project(axis)[0], TITLE_Y))
    stage.label(SHARED, (0.5, SHARED_Y))
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
