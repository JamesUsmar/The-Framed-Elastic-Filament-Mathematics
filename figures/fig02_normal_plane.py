"""Figure 2: the normal plane at a point of the filament, and the arrow in it (Section 2).

What it is for: a rendered model of what Definition 2.1 and the sentence before equation (3) say at one point P of
the curve gamma. A short stretch of the filament, a blue tube, passes through a round plate of clear glass that
stands for the normal plane at P: the plate is centred at P and perpendicular to the unit tangent T, a steel arrow
that leaves the curve at P. In the plate lie the two vectors e1 and e2 of an oriented orthonormal normal frame, two
thin grey arrows, and the vector v, a thicker orange arrow (v . T = 0). A thin arc shows the angle theta from e1 to
v, and the length of the orange arrow is r = |v|, so that v = r (cos(theta) e1 + sin(theta) e2). Thinner orange
arrows at six other points of the stretch show that v is a field along the whole curve. Everything is computed on
a closed curve, R((1 + u) cos phi, (1 + u) sin phi, w), of which one stretch is drawn. Its shape, the field and the
frame (the one of ``figures/geometry.py``; any oriented orthonormal normal frame would serve) are chosen for
illustration: nothing here is computed from F_C and no number is lettered. Every arrow is drawn to one scale, a
vector of modulus one being LENGTH long.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig02_normal_plane.jpg``, ``.blend`` and ``.json``; the record holds theta at P in
degrees and |v| at P, as computed from the field that is drawn.

Guards: those of ``figures/studio.py``, and nothing is written unless
* the field is normal to the closed curve at every point (``geometry.require_normal``);
* at P the vectors e1, e2 and T are orthonormal and right-handed (e1 x e2 = T) and v . T = 0, each to 1e-9;
* the tube drawn is one unbroken stretch of the closed curve through P, and the other arrows stand on it;
* the plate, measured on its mesh against P and the tangent of the curve there, is centred at P and perpendicular
  to T, and the arrows e1, e2 and v end inside it;
* the points the arc is built from lie in the plate at one distance from P, start on e1 and turn steadily towards
  e2, and the tip of its head touches the shaft of v, so that the angle from its first point to the tip, with the
  angle the shaft's radius subtends there, is atan2(v . e2, v . e1) to 1e-9;
* the arrow built for v at P reaches LENGTH |v| from P along v, those for e1, e2 and T reach LENGTH along them,
  and each arrow of the field at another point reaches LENGTH |v| from its foot (measured on the meshes, to 1e-6);
* no arrow at another point of the stretch touches the plate, and no mesh of the model goes below the floor;
* the camera stands on the side of the plate to which T points and sees the turn from e1 to v anticlockwise.

How it is run: ``python figures/fig02_normal_plane.py`` from the repository's root; with ``FILAMENT_RENDER=draft``
it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import math

import numpy as np

import common
import geometry
import studio

POINTS = 960                 # points of the closed curve
RADIUS = 4.0                 # its radius: large beside the arrows, so that a short stretch of it fills the picture
FLAT = -0.2                  # u = FLAT cos(2 (phi - pi)): seen from above, the curve runs straight through P
WAVES, RISE, POWER = 5, 0.60, 3      # w: WAVES smooth humps of height RISE, each cos^(2 POWER), one of them at P,
SLOPE = 0.05                 # and a slow wave SLOPE sin(WAVES (phi - pi)), on which the curve climbs through P
THETA = 55.0                 # the angle of v at P in the frame, in degrees
TURN = 1.5                   # the angle of the field is radians(THETA) - TURN sin(phi - pi): it falls along the stretch
MODULUS = (1.12, 0.24, 3)    # |v| = a + b cos(m (phi - pi)): longer than a frame vector at P, shorter away from it
BEHIND, AHEAD = 3.0, 1.45    # the stretch drawn: this far along the curve behind P and ahead of it
SPOTS = (-2.65, -2.15, -1.65, -1.15, 0.7, 1.15)      # the other arrows of the field: distances along the curve from P
TUBE = 0.036                 # the radius of the tube
LENGTH = 0.44                # the drawn length of a vector of modulus one (v has no unit of length of its own)
SHAFTS = {"T": 0.019, "e1": 0.011, "e2": 0.011, "v": 0.024, "field": 0.016}      # the radii of the arrows' shafts
PLATE, GLASS, BEVEL = 0.74, 0.016, 0.0045    # the plate's radius, its thickness and the width of its bevelled edge
TINT = "#ecf3fc"             # the plate's glass: paler than the studio's, so that the grey arrows in it keep their contrast
CLEAR = 0.07                 # the height of the model's lowest point above the floor
ARC, ARC_TUBE, ARC_HEAD = 0.24, 0.0065, (0.022, 0.068)   # the arc of theta: its radius, its thickness, its head (radius, length)
VIEW, ELEVATION = 46.0, 26.0         # the camera: degrees to the side of the tangent at P, and degrees above the floor
TOLERANCE, MESH = 1e-9, 1e-6         # for what is computed, and for what is measured on a mesh (held in single precision)


def filament() -> tuple[np.ndarray, np.ndarray]:
    """The closed curve and its normal field: a flat-sided loop with smooth humps, and a field that turns and changes length."""
    along = geometry.angles(POINTS) - np.pi
    height = RISE * np.cos(WAVES * along / 2) ** (2 * POWER) + SLOPE * np.sin(WAVES * along)
    curve = geometry.chart(RADIUS, FLAT * np.cos(2 * along), height / RADIUS, n=POINTS)
    a, b, m = MODULUS
    field = geometry.normal_field(curve, a + b * np.cos(m * along), math.radians(THETA) - TURN * np.sin(along))
    geometry.require_normal(curve, field)
    return curve, field


def distances(curve: np.ndarray, at: int) -> np.ndarray:
    """The distance of each point of the closed curve from the point ``at`` along the curve, negative behind it."""
    _, speed = geometry.tangent(curve)
    step = speed * 2 * np.pi / len(curve)
    arc = np.concatenate([[0.0], np.cumsum((step[:-1] + step[1:]) / 2)])
    total = float(step.sum())
    return (arc - arc[at] + total / 2) % total - total / 2


def frame_at(curve: np.ndarray, field: np.ndarray, at: int) -> dict:
    """The tangent, the frame and the vector v at one point of the curve, with theta and |v| there.

    Stops unless e1, e2 and T are orthonormal and right-handed (e1 x e2 = T) and v lies in their normal plane.
    """
    unit, first, second = geometry.paper_frame(curve)
    t, e1, e2, v = unit[at], first[at], second[at], field[at]
    gram = np.array([[a @ b for b in (e1, e2, t)] for a in (e1, e2, t)])
    if np.abs(gram - np.eye(3)).max() > TOLERANCE:
        raise common.FigureError("at P the vectors e1, e2 and T are not orthonormal")
    if np.abs(np.cross(e1, e2) - t).max() > TOLERANCE:
        raise common.FigureError("at P the frame is not right-handed: e1 x e2 is not T")
    if abs(v @ t) > TOLERANCE:
        raise common.FigureError(f"at P the vector v does not lie in the normal plane: v . T = {v @ t:.2e}")
    return dict(T=t, e1=e1, e2=e2, v=v, theta=math.atan2(v @ e2, v @ e1), modulus=float(np.linalg.norm(v)))


def points_of(made) -> np.ndarray:
    """The points of a mesh that the stage has built, as an (N, 3) array."""
    return np.array([vertex.co[:] for vertex in made.data.vertices], dtype=float)


def plate(stage: studio.Stage, centre: np.ndarray, normal: np.ndarray):
    """The glass plate that stands for the normal plane: a round disc with a bevelled edge, centred and facing as given."""
    half = GLASS / 2
    profile = [(0.0, -half), (PLATE - BEVEL, -half), (PLATE, -half + BEVEL), (PLATE, half - BEVEL), (PLATE - BEVEL, half),
               (0.0, half)]
    return stage.turned(profile, centre, normal, stage.glass(TINT), name="Normal plane at P", sides=192)


def require_plate(made, point: np.ndarray, tangent: np.ndarray) -> None:
    """Stop unless the plate built is centred at the point of the curve and perpendicular to its tangent there.

    It is measured on the mesh, against the point and the tangent of the curve and not against what the plate was
    built from: the mesh must lie between the two planes half the plate's thickness from the point along the
    tangent, reach both of them, and reach the plate's radius from the point.
    """
    half = GLASS / 2
    relative = points_of(made) - point
    axial = relative @ tangent
    radial = np.linalg.norm(relative - axial[:, None] * tangent, axis=1)
    if abs(axial.max() - half) > MESH or abs(axial.min() + half) > MESH or abs(radial.max() - PLATE) > MESH:
        raise common.FigureError("the plate is not centred at P and perpendicular to T")


def shaft_angle() -> float:
    """The angle that the radius of the shaft of v subtends at P from the distance ARC.

    The arc of theta stops short of v's axis by this angle, so that the tip of its head touches the shaft of v
    instead of being hidden inside it.
    """
    return math.asin(SHAFTS["v"] / ARC)


def angle_arc(stage: studio.Stage, centre: np.ndarray, first: np.ndarray, second: np.ndarray, angle: float,
              material) -> np.ndarray:
    """A thin arc with an arrowhead, in the plane of two unit vectors, from the first towards the second through an angle.

    The arc is centred at the given point and has the radius ARC. It starts on the first vector, and its head is a
    small cone whose tip stands at the given angle less ``shaft_angle()``, on the surface of the shaft of the arrow
    drawn along that angle. Returns the points the arc was built from, the last of which is the tip of the head.
    """
    radius, tall = ARC_HEAD
    end = angle - shaft_angle()
    sweep = np.linspace(0.0, end - tall / ARC, 48)
    line = centre + ARC * (np.cos(sweep)[:, None] * first + np.sin(sweep)[:, None] * second)
    tip = centre + ARC * (math.cos(end) * first + math.sin(end) * second)
    stage.tube(line, ARC_TUBE, material, closed=False, sides=12, name="Arc of theta")
    stage.cone(line[-1], tip - line[-1], radius, material, name="Head of the arc of theta")
    return np.concatenate([line, tip[None, :]])


def require_arc(built: np.ndarray, centre: np.ndarray, at: dict) -> None:
    """Stop unless the arc built lies in the plate at one distance from P and marks the angle theta from e1 to v.

    It must start on e1, turn steadily towards e2, and end with the tip of its head on the surface of the shaft of v:
    at the distance of the shaft's radius from v's axis, on the side of e1, so that the angle from its first point
    to the tip, with ``shaft_angle()``, is atan2(v . e2, v . e1).
    """
    relative = built - centre
    if np.abs(relative @ at["T"]).max() > TOLERANCE or np.abs(np.linalg.norm(relative, axis=1) - ARC).max() > TOLERANCE:
        raise common.FigureError("the arc of theta does not lie in the plate at one distance from P")
    turned = np.unwrap(np.arctan2(relative @ at["e2"], relative @ at["e1"]))
    axis = at["v"] / np.linalg.norm(at["v"])
    off_axis = float(np.linalg.norm(relative[-1] - (relative[-1] @ axis) * axis))
    if (abs(turned[0]) > TOLERANCE or abs(turned[-1] + shaft_angle() - at["theta"]) > TOLERANCE
            or (np.diff(turned) <= 0).any() or abs(off_axis - SHAFTS["v"]) > TOLERANCE):
        raise common.FigureError(f"the arc drawn runs from {math.degrees(turned[0]):.4f} to {math.degrees(turned[-1]):.4f} "
                                 f"degrees and ends {off_axis:.6f} from the axis of v, and theta at P is "
                                 f"{math.degrees(at['theta']):.4f} degrees")


def require_reach(made, foot: np.ndarray, vector: np.ndarray, name: str) -> None:
    """Stop unless the arrow built for a vector reaches LENGTH times the vector's modulus from its foot, along the vector."""
    size = float(np.linalg.norm(vector))
    drawn, wanted = float(((points_of(made) - foot) @ (vector / size)).max()), LENGTH * size
    if abs(drawn - wanted) > MESH:
        raise common.FigureError(f"the arrow drawn for {name} is {drawn:.6f} long, not {wanted:.6f}")


def require_view(stage: studio.Stage, centre: np.ndarray, at: dict) -> None:
    """Stop unless the camera stands on the side of the plate to which T points and sees e1 turn anticlockwise to v."""
    eye = np.array(stage.scene.camera.location[:], dtype=float)
    (ox, oy), (ax, ay), (bx, by) = (stage.project(point) for point in (centre, centre + at["e1"], centre + at["v"]))
    if (eye - centre) @ at["T"] <= 0 or (ax - ox) * (by - oy) - (ay - oy) * (bx - ox) <= 0:
        raise common.FigureError("the camera does not see the turn from e1 to v anticlockwise, with T towards it")


def main() -> None:
    """Build the model, check what it asserts, photograph it and letter it."""
    stage = studio.Stage(__file__, extent=2.6, aspect=2.0)
    curve, field = filament()
    here = POINTS // 2                                          # the index of P, where phi = pi
    at = frame_at(curve, field, here)
    along = distances(curve, here)
    drawn = np.flatnonzero((along >= -BEHIND) & (along <= AHEAD))
    others = np.array([int(np.argmin(np.abs(along - spot))) for spot in SPOTS])
    if here not in drawn or (np.diff(drawn) != 1).any() or not np.isin(others, drawn).all() or here in others:
        raise common.FigureError("the stretch drawn is not one piece of the curve through P that carries the other arrows")
    lowest = min(curve[here, 2] - PLATE * math.hypot(at["e1"][2], at["e2"][2]), curve[drawn, 2].min() - TUBE)
    curve = curve + np.array([-curve[here, 0], -curve[here, 1], CLEAR - lowest])     # P stands over the middle of the floor
    centre = curve[here]

    orange, grey = stage.enamel(common.ORANGE), stage.material("satin", common.GREY)
    stage.tube(curve[drawn], TUBE, stage.enamel(common.BLUE), closed=False, name="Filament gamma")
    require_plate(plate(stage, centre, at["T"]), curve[here], geometry.tangent(curve)[0][here])
    if LENGTH * max(1.0, at["modulus"]) >= PLATE - BEVEL:
        raise common.FigureError("an arrow drawn in the plate would end outside it")
    for name, material in (("T", stage.metal()), ("e1", grey), ("e2", grey), ("v", orange)):
        made = stage.arrow(centre, LENGTH * at[name], material, SHAFTS[name], name=f"{name} at P")
        require_reach(made, centre, at[name], f"{name} at P")
    require_arc(angle_arc(stage, centre, at["e1"], at["e2"], at["theta"], grey), centre, at)

    tips = curve[others] + LENGTH * field[others]
    for spot, foot, vector in zip(SPOTS, curve[others], field[others]):
        made = stage.arrows(foot[None, :], LENGTH * vector[None, :], orange, shaft=SHAFTS["field"], full=LENGTH,
                            name=f"Normal field v, {spot:+.2f} along the curve from P")
        require_reach(made, foot, vector, f"v at {spot:+.2f} from P")
    side = np.stack([(curve[others] - centre) @ at["T"], (tips - centre) @ at["T"]])
    if (np.sign(side[0]) != np.sign(side[1])).any() or np.abs(side).min() < GLASS / 2 + 3 * TUBE:
        raise common.FigureError("an arrow of the field at another point touches the plate")
    models = [made for made in stage.scene.objects if made.type == "MESH" and made.name != "Backdrop"]   # all but the floor
    if min(points_of(made)[:, 2].min() for made in models) <= 0:
        raise common.FigureError("the model goes below the floor")

    rim = centre + PLATE * np.array([math.cos(a) * at["e1"] + math.sin(a) * at["e2"]
                                     for a in np.linspace(0, 2 * np.pi, 72, endpoint=False)])
    marks = {name: centre + LENGTH * at[name] for name in ("T", "e1", "e2", "v")}
    level = at["T"] * math.cos(math.radians(VIEW)) - at["e1"] * math.sin(math.radians(VIEW))
    stage.camera(azimuth=math.degrees(math.atan2(level[0], -level[1])), elevation=ELEVATION, target=centre,
                 fit=np.concatenate([curve[drawn], tips, rim, list(marks.values())]), lens=80, margin=1.10)
    require_view(stage, centre, at)
    stage.computed["theta_at_P_degrees"] = round(math.degrees(at["theta"]), 6)
    stage.computed["modulus_at_P"] = round(at["modulus"], 6)

    glass = ("Normal plane at P",)                  # the clear plate, on which the names of the vectors in it are read
    stage.label(r"$T$", marks["T"], offset=(15, -8), ha="left", va="center")   # T stands out of the plate: its name is
                                                                                # read on the bare backdrop past the rim
    stage.label(r"$e_1$", marks["e1"], offset=(7, 2), ha="left", va="center", over=glass)
    stage.label(r"$e_2$", marks["e2"], offset=(-3, 7), ha="center", va="bottom", over=glass)
    stage.label(r"$v$", marks["v"], offset=(8, -3), ha="left", va="center", over=glass)
    middle = 0.45 * at["theta"]
    stage.label(r"$\theta$", centre + 1.42 * ARC * (math.cos(middle) * at["e1"] + math.sin(middle) * at["e2"]), over=glass)
    stage.label(r"$r = |v|$", centre + 0.62 * LENGTH * at["v"], offset=(62, 14), ha="left", va="center", leader=True)
    low = math.radians(222.0)
    stage.label("the normal plane", centre + 0.62 * PLATE * (math.cos(low) * at["e1"] + math.sin(low) * at["e2"]),
                offset=(-34, -30), ha="right", va="center", leader=True)
    stage.label(r"$\gamma$", curve[int(np.argmin(np.abs(along + 1.9)))], offset=(-4, -22), ha="center", va="top",
                leader=True)
    stage.finish([], "schematic")


if __name__ == "__main__":
    main()
