"""Figure 15: the barrier of Theorem 4.4 as a landscape with three basins (Section 4.3).

What it is for: a rendered model that sets the energies of Theorem 4.4 beside one another as heights. A block of
plaster is hollowed into three basins in a row, one for each circular equilibrium: the ring with Lk = -1 on the left,
the ring with Lk = 0 in the middle, which is the deepest, and the ring with Lk = +1 on the right. A steel ball rests
on the floor of each. Two ridges part the basins, each lowest at its pass, and the ground rises behind them and at
both ends of the block to a rim that is higher than the passes. The block is cut just in front of the line through
the basins' centres, so that its front face shows the heights along that line. A slab of clear glass fills the
basins up to the level the theorem proves: no continuous path from a side basin to the middle one stays below it.
The glass lies under the passes and over the floors of the side basins, so it is seen as three separate pools, from
above and in the cut. A steel staff in the right-hand basin carries a collar at that level and a second collar at
the sharper level, which rests on a numerical minimisation over the length L, and ends level with the passes, at the
energy of the saddle on the computed circular phase-slip path from the ring with Lk = +1 to the ring with Lk = 0,
which bounds the barrier from above.

Only heights are to scale: the floors of the three basins, the top of the glass, the two collars, the top of the
staff and the two passes stand at FOOT + SCALE times their energy above E_0, the energy of the ring with Lk = 0, and
the cut shows the heights along the line of basins to within a share SECTION of the passes' height.
Everything else is chosen for illustration: a landscape for a space of infinitely many dimensions is a cartoon, and
the widths and shapes of the basins and ridges, the places of the passes, the rim, the cut, the paint and the place
of the staff say nothing about F_C. The pass drawn is that of one computed path, so the picture does not say that it
is the lowest pass: the least pass is no higher than it and no lower than the glass. The theorem treats paths
between a side basin and the middle one; that the basins stand in a row says nothing of paths between the rings
with Lk = +1 and Lk = -1. Nothing in the picture stands for motion in time. No cited work is drawn on.

What it reads: ``results/barrier.json`` (of ``lower_bound``: ``gap``, ``at_cutoff``, ``optimum``, ``case1`` to
``case3``, ``barrier_cutoff`` and ``barrier_optimum``; of ``saddle``: ``excess``, ``barrier`` and ``lk1_minimum``)
and ``params/model.json``, both through ``common``; ``filament.barrier.lower_bound`` computes the lower bound again.
What it writes: ``figures/fig14_barrier_landscape.jpg``, ``.blend`` and ``.json``.

Guards: those of ``figures/studio.py`` and of ``common.result``, and those below. Each stops the script before
anything is rendered or written.

* ``require_order``: the five heights read are finite and satisfy 0 < gap < at_cutoff < optimum < saddle excess.
* ``require_arithmetic``: the gap and the two levels of the lower bound agree with ``filament.barrier.lower_bound``
  computed from the parameters; the proved level is the least of the proof's three cases; the three barriers the
  theorem prints are the heights drawn above the floors of the side basins; and the saddle is measured from the
  same E_0 as the levels.
* ``require_basins``: at the three basins' centres the landscape has the heights 0 and the gap, each centre is a
  point of the sampled surface lower than its eight neighbours, and the sampled surface has no other pit.
* ``require_passes``: at each pass the landscape has the height of the saddle; along its ridge, which runs the
  whole depth of the block from the cut to the back, the sampled surface rises all the way from the pass, so that
  the pass is the lowest point of the ridge and every way within the block from one basin to the next rises at least
  to it; and along the line of basins the surface rises all the way from each basin's centre to the pass.
* ``require_rim``: the rim, the back edge and the two ends of the block, is everywhere higher than the passes.
* ``require_three_pools``: below the top of the glass, and again below the passes, the sampled surface is three
  separate hollows, one about each basin's centre, that reach neither the back edge nor the ends, and the cut is
  below that level in three separate stretches, one in front of each basin's centre.
* ``require_section``: the ground along the cut differs from the ground along the line of basins by at most a share
  SECTION of the passes' height, so that the cut shows the heights of that line.
* ``landscape``, ``pools``, ``balls`` and ``staff`` read the meshes back from the scene (``require_as_built``): the
  three floors and the two passes are at FOOT + SCALE times their energies; the flat top of the glass is at the
  proved level, its front stands just behind the cut and the glass shows nowhere at the back, at the ends or under
  the block; each ball rests on the lowest point of its basin, touches the surface nowhere else, is under the glass
  and behind the cut (``require_ball_rests``); the middle of the lower collar is at the top of the glass, the
  middle of the upper collar at the sharper level and the flat top of the staff at the height of the passes; the
  staff stands in the right-hand pool, behind the cut and clear of the ball.
* ``require_seen`` and ``require_seen_through_glass``: the camera sees the pass, the collars, the top of the staff
  and the place at which the glass is pointed at over the landscape, and sees each ball through the front of the
  glass along a line of sight bent where it enters the glass; the landscape is counted as standing in the way, and
  the glass, the balls and the staff are not.
* ``require_level``: the top of the staff and the right-hand pass are at one height in the picture.
* ``name`` and ``note``: the names of the basins stand under the block and the three sentences above it, clear of
  the model by CLEAR points.

How it is run: ``python figures/fig14_barrier_landscape.py`` from the repository's root; with
``FILAMENT_RENDER=draft`` it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

from typing import NamedTuple

import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath
from scipy import ndimage

import common
import studio

from filament import barrier, circle

RESULT = "barrier.json"      # the result file read

LENGTH = 3.3                 # half the length of the block, along the row of basins
SIDE = 2.25                  # the distance of each side basin's centre from the middle basin's
PASS = 1.25                  # the distance of each pass from the middle basin's centre
CUT, BACK = 0.13, 1.3        # how far the block reaches in front of the line through the basins' centres, where it
                             # is cut, and behind it
FRONT = 2.6                  # how far in front of that line the ground would rise to the rim, were the block whole
SCALE = 0.40                 # the height drawn for one unit of energy
FOOT = 0.06                  # the thickness of the block under the floor of the middle basin
RIM = 0.14                   # the least height of the rim above a pass, as a share of the pass's height above E_0
SHOULDER = 0.15              # how much higher the rim stands behind a ridge, as the same share
STEP = 0.02                  # the greatest distance between neighbouring points of the sampled surface
EDGE = 0.002                 # the width of the band along the edges of the top in which the paint gives way to plaster
SECTION = 0.005              # how nearly the cut shows the heights of the line of basins, as a share of the height
                             # of the passes
LOW, HIGH = "#faf6ee", "#8c6234"   # the paint: pale at the lowest floor, a mid tone at the highest point of the block
DEEPEN = 1.5                 # the power of the share of the way up by which the paint darkens
PLASTER = "#d9d6d0"          # the cut, the ends and the back, which are not painted: the plaster of the other figures
TINT, DEEP, DENSITY = "#70bff2", "#40d0f8", 0.5   # the glass: its tint at the surface, and the colour and strength
                                                  # of its body
GAP = 0.002                  # how far behind the cut the front of the glass stands, which the cut hides where it is
                             # higher
POLISH = 0.0                 # the radius to which the edges of the glass are rounded: none, for a rounded top edge
                             # catches the rim softbox in the right-hand pool and not in its mirror image
INSET = 0.01                 # how far the other sides of the glass stand inside the sides of the block
BALL = 0.095                 # the radius of a ball
ROD, COLLAR, THICK = 0.030, 0.100, 0.030   # the staff: the radius of its rod, and the radius and thickness of a collar
RING = studio.YELLOW         # the enamel of the two collars
STAFF = 0.30                 # how far to the right of the right-hand basin's centre the staff stands
SINK = 0.02                  # how far the staff's lower end is let into the block
POOL = (-0.12, 0.30)         # where the glass is pointed at: a place on the left-hand pool, from that basin's centre
AZIMUTH, ELEVATION, LENS = 0.0, 24.0, 135.0  # the camera: square to the cut, a little above it, and a long lens
MARGIN = 1.03                # the camera's margin about the model
ROOM = (0.0, 0.0, 0.10, 0.17)   # the shares of the picture kept free under the block and above it, for the lettering
NAMES = 0.055                # the height in the picture of the names of the basins
NOTES = 0.895                # the height in the picture of the middle of the three sentences
ACROSS = (0.17, 0.62, 0.875)  # where the three sentences are centred across the picture
CLEAR = 4.0                  # the least space between words and the model or each other, in printer's points
AGREE = 1e-9                 # how nearly the numbers read must agree with the arithmetic of the proof
SAME_ZERO = 1e-7             # how nearly the saddle's own record of the ring with Lk = 1 must agree with the gap
EXACT = 1e-12                # for what the sampled surface is said to equal
AS_BUILT = 1e-5              # for the meshes read back from the studio, which holds them in single precision
LEVEL = 0.002                # how nearly two points said to be level must be so in the picture, in its heights


class Heights(NamedTuple):
    """The five heights of the landscape, each an energy above E_0, the energy of the ring with Lk = 0."""

    middle: float            # the floor of the middle basin: the ring with Lk = 0
    side: float              # the floors of the two side basins: the rings with Lk = +1 and Lk = -1
    proved: float            # the level below which no path joins a side basin to the middle one, as proved
    sharper: float           # the sharper level, which rests on a numerical minimisation over the length L
    saddle: float            # the pass crossed by the computed circular phase-slip path


def require_order(found: Heights) -> None:
    """Stop unless the five heights are finite and stand in the order the picture shows them in."""
    values = np.array(found, dtype=float)
    if not (np.isfinite(values).all() and found.middle == 0.0 and (np.diff(values) > 0).all()):
        raise common.FigureError("the heights are to satisfy 0 < gap < at_cutoff < optimum < saddle excess, and "
                                 f"results/{RESULT} gives {', '.join(f'{value:.6f}' for value in found[1:])}")


def require_arithmetic(found: Heights, bound: dict, saddle: dict) -> None:
    """Stop unless the heights read are those of the proof's arithmetic, all measured from one zero.

    The floors of the side basins and the two levels of the lower bound must agree, to AGREE, with
    ``filament.barrier.lower_bound`` computed here from ``params/model.json``; the level proved at the cutoff must be
    the least of the proof's three cases; the three barriers that Theorem 4.4 prints must be the heights of the two
    levels and of the pass above the floors of the side basins; and the saddle's own record of the ring with Lk = 1
    must agree with the gap to SAME_ZERO, so that the pass is measured from the same E_0 as the levels.
    """
    model = common.model()
    c = circle.Coefficients(model["alpha_T"], model["alpha_K"], model["alpha_theta"])
    fresh = barrier.lower_bound(c, model["lambda"], model["L_cutoff"])
    for name, value in (("gap", found.side), ("at_cutoff", found.proved), ("optimum", found.sharper)):
        if not abs(value - fresh[name]) <= AGREE:
            raise common.FigureError(f"results/{RESULT} gives {name} = {value!r}, and the arithmetic of the proof "
                                     f"gives {fresh[name]!r}")
    if not abs(found.proved - min(bound["case1"], bound["case2"], bound["case3"])) <= AGREE:
        raise common.FigureError("the level proved at the cutoff is not the least of the three cases of "
                                 f"results/{RESULT}")
    for name, printed, value in (("lower_bound.barrier_cutoff", bound["barrier_cutoff"], found.proved - found.side),
                                 ("lower_bound.barrier_optimum", bound["barrier_optimum"], found.sharper - found.side),
                                 ("saddle.barrier", saddle["barrier"], found.saddle - found.side)):
        if not abs(float(printed) - value) <= AGREE:
            raise common.FigureError(f"results/{RESULT} gives {name} = {printed!r}, and the height drawn above the "
                                     f"floors of the side basins is {value!r}")
    if not abs(float(saddle["lk1_minimum"]) - found.side) <= SAME_ZERO:
        raise common.FigureError("the saddle and the lower bound are not measured from the same energy E_0")


def heights() -> Heights:
    """The five heights, read from the results once the guards on the numbers have passed."""
    result = common.result(RESULT)
    bound, saddle = result["lower_bound"], result["saddle"]
    found = Heights(0.0, float(bound["gap"]), float(bound["at_cutoff"]), float(bound["optimum"]),
                    float(saddle["excess"]))
    require_order(found)
    require_arithmetic(found, bound, saddle)
    return found


def least_rim(h: Heights) -> float:
    """The least height of the rim: that of the pass and a share RIM of it more."""
    return (1 + RIM) * h.saddle


def crest(x) -> np.ndarray:
    """How near a pass the point at the distance x along the line of basins is: 1 at a pass and 0 at a basin's centre.

    Between a basin's centre and a pass it is half a cosine wave, so that it is level at both; beyond the centres of
    the side basins it is 0.
    """
    d = np.abs(np.asarray(x, dtype=float))
    inner = (1 - np.cos(np.pi * d / PASS)) / 2
    flank = (1 + np.cos(np.pi * (d - PASS) / (SIDE - PASS))) / 2
    return np.where(d <= PASS, inner, np.where(d <= SIDE, flank, 0.0))


def profile(x, h: Heights) -> np.ndarray:
    """The height of the landscape along the line through the three basins' centres, at the distance x along it.

    From the floor of a basin it rises as half a cosine wave to the pass at PASS, on the one side from the middle
    floor and on the other from the side floor at SIDE; beyond a side basin's centre it rises as a parabola to the
    least height of the rim at the end of the block.
    """
    d = np.abs(np.asarray(x, dtype=float))
    floor = np.where(d <= PASS, h.middle, h.side)
    outer = h.side + (least_rim(h) - h.side) * ((d - SIDE) / (LENGTH - SIDE)) ** 2
    return np.where(d <= SIDE, floor + (h.saddle - floor) * crest(d), outer)


def rise(y) -> np.ndarray:
    """The share of the way from the line of basins up to the rim at the distance y behind it (y > 0) or in front."""
    y = np.asarray(y, dtype=float)
    return np.where(y < 0, y / FRONT, y / BACK) ** 2


def rim(x, h: Heights) -> np.ndarray:
    """The height of the rim that the ground rises to: least at the basins and beyond them, higher behind each ridge."""
    return least_rim(h) + SHOULDER * h.saddle * crest(x) ** 2


def surface(x, y, h: Heights) -> np.ndarray:
    """The landscape: the height at the point (x, y), an energy above E_0 at the named points and a cartoon elsewhere.

    On the line y = 0 it is ``profile``, and to either side it rises by the share ``rise`` of the way to ``rim``.
    """
    along = profile(x, h)
    return along + (rim(x, h) - along) * rise(y)


def drawn(height) -> np.ndarray:
    """The height above the studio's floor at which an energy above E_0 is drawn."""
    return FOOT + SCALE * np.asarray(height, dtype=float)


def nodes(marks: list[float]) -> np.ndarray:
    """Points from the first mark to the last, no further apart than STEP, with every mark among them."""
    parts = [np.linspace(a, b, int(np.ceil((b - a) / STEP)) + 1)[:-1] for a, b in zip(marks[:-1], marks[1:])]
    return np.concatenate(parts + [[marks[-1]]])


def node(points: np.ndarray, mark: float) -> int:
    """The index of the point of a row of nodes that is the given mark. Stops if the mark is not a node."""
    index = int(np.argmin(np.abs(points - mark)))
    if points[index] != mark:
        raise common.FigureError(f"the sampled surface has no point at {mark}")
    return index


def sampled(h: Heights) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The points of the block along its length and its depth, and the heights of the landscape drawn over them.

    The rows at EDGE inside the block's edges carry the paint, and the outermost rows the plaster, so that the paint
    ends sharply at the cut, the back and the ends.
    """
    x = nodes([-LENGTH, -LENGTH + EDGE, -SIDE, -PASS, 0.0, PASS, SIDE, LENGTH - EDGE, LENGTH])
    y = nodes([-CUT, -CUT + EDGE, 0.0, BACK - EDGE, BACK])
    return x, y, drawn(surface(x[:, None], y[None, :], h))


def require_basins(x: np.ndarray, y: np.ndarray, z: np.ndarray, h: Heights) -> None:
    """Stop unless the three basins have the floors the results give, and are the only pits of the sampled surface.

    At each basin's centre the landscape must have the height read, 0 for the middle basin and the gap for the two
    side basins; the centre must be a point of the sampled surface that is lower than its eight neighbours; and no
    other point of the sampled surface may be as low as all its neighbours.
    """
    middle = node(y, 0.0)
    padded = np.pad(z, 1, constant_values=np.inf)
    around = np.stack([padded[1 + di:1 + di + z.shape[0], 1 + dj:1 + dj + z.shape[1]]
                       for di in (-1, 0, 1) for dj in (-1, 0, 1) if (di, dj) != (0, 0)])
    pits = {tuple(int(k) for k in pit) for pit in np.argwhere(z <= around.min(0))}
    centres = set()
    for at, floor in ((-SIDE, h.side), (0.0, h.middle), (SIDE, h.side)):
        i = node(x, at)
        if not (abs(float(surface(at, 0.0, h)) - floor) <= EXACT and abs(z[i, middle] - drawn(floor)) <= EXACT):
            raise common.FigureError(f"the floor of the basin at x = {at} is not at the height {floor:.6f}")
        if not z[i, middle] < around[:, i, middle].min():
            raise common.FigureError(f"the centre of the basin at x = {at} is not a lowest point of the sampled "
                                     "surface")
        centres.add((i, middle))
    if pits != centres:
        raise common.FigureError(f"the sampled surface has {len(pits)} pits, and the three basins are to be its only "
                                 "ones")


def require_passes(x: np.ndarray, y: np.ndarray, z: np.ndarray, h: Heights) -> None:
    """Stop unless each ridge has one pass, at the height of the saddle, and the pass is the lowest point of its ridge.

    A ridge is the line across the block at the distance PASS from the middle basin's centre, from the cut to the
    back edge, so that every way within the block from one basin to the next crosses it. Where it crosses the line of
    basins the landscape must have the height of the saddle; along the ridge the sampled surface must rise all the
    way from there to the cut and to the back edge; and along the line of basins it must rise all the way from each
    of the two basins' centres to the pass between them.
    """
    middle = node(y, 0.0)
    for sign in (-1.0, 1.0):
        i, inner, outer = node(x, sign * PASS), node(x, 0.0), node(x, sign * SIDE)
        if not (abs(float(surface(sign * PASS, 0.0, h)) - h.saddle) <= EXACT
                and abs(z[i, middle] - drawn(h.saddle)) <= EXACT):
            raise common.FigureError(f"the pass at x = {sign * PASS} is not at the height of the saddle")
        ridge = z[i]
        if not ((np.diff(ridge[middle:]) > 0).all() and (np.diff(ridge[:middle + 1]) < 0).all()):
            raise common.FigureError(f"the pass at x = {sign * PASS} is not the lowest point of its ridge")
        valley = z[:, middle]
        up = [valley[min(inner, i):max(inner, i) + 1], valley[min(outer, i):max(outer, i) + 1]]
        climbs = [np.diff(part if part[-1] > part[0] else part[::-1]) for part in up]
        if not all((climb > 0).all() for climb in climbs):
            raise common.FigureError(f"the line of basins does not rise all the way to the pass at x = {sign * PASS}")


def require_rim(z: np.ndarray, h: Heights) -> float:
    """Stop unless the rim, the back edge and the two ends of the block, is everywhere higher than the passes.

    Returns the least height of the rim.
    """
    least = float(np.concatenate([z[0], z[-1], z[:, -1]]).min())
    if not least > drawn(h.saddle):
        raise common.FigureError(f"the rim falls to the height {least:.4f}, not above the passes at "
                                 f"{drawn(h.saddle):.4f}")
    return least


def require_three_pools(x: np.ndarray, y: np.ndarray, z: np.ndarray, level: float, what: str) -> list[int]:
    """Stop unless the sampled surface below a level is three separate hollows, one about each basin's centre.

    Points count as joined when they are neighbours along the grid or across a diagonal of it, which joins more
    than the surface itself does. The hollows may reach the cut, and must reach neither the back edge nor the ends;
    along the cut the ground must be below the level in three separate stretches, one in front of each basin's
    centre. Returns the numbers of points in the three hollows, from left to right.
    """
    hollows, count = ndimage.label(z < level, structure=np.ones((3, 3)))
    middle = node(y, 0.0)
    about = [int(hollows[node(x, at), middle]) for at in (-SIDE, 0.0, SIDE)]
    rim_edge = np.concatenate([hollows[0], hollows[-1], hollows[:, -1]])
    stretches, runs = ndimage.label(z[:, 0] < level)
    before = [int(stretches[node(x, at)]) for at in (-SIDE, 0.0, SIDE)]
    if count != 3 or sorted(about) != [1, 2, 3] or rim_edge.any() or runs != 3 or sorted(before) != [1, 2, 3]:
        raise common.FigureError(f"below {what} the landscape is to be three separate hollows, one about each "
                                 f"basin, clear of the rim and seen in the cut, and it is {count} hollows, seen in "
                                 f"{runs} stretches of the cut")
    return [int((hollows == number).sum()) for number in about]


def require_section(y: np.ndarray, z: np.ndarray, h: Heights) -> float:
    """Stop unless the cut shows the heights of the line of basins to within a share SECTION of the passes' height.

    The heights compared are those of the cut and of the line through the basins' centres, point by point along the
    block. Returns the greatest difference, as a share of the passes' height.
    """
    worst = float(np.abs(z[:, 0] - z[:, node(y, 0.0)]).max()) / (SCALE * h.saddle)
    if not (y[0] == -CUT and worst <= SECTION):
        raise common.FigureError(f"the cut departs from the heights of the line of basins by {worst:.4f} of the "
                                 f"passes' height, more than {SECTION}")
    return worst


def paint(z: np.ndarray, h: Heights) -> np.ndarray:
    """The colours of the block at the points of the sampled surface: the top painted by height, the sides plaster.

    The paint is pale at the floor of the middle basin and reaches its mid tone at the highest point of the block;
    it darkens with the power DEEPEN of the share of the way up, so that the floors of the basins stay pale and a
    pass is seen paler than the ridge that rises from it. The outermost points take the colour of plaster, which the
    studio carries down the cut, the ends and the back of the block.
    """
    share = (z - drawn(h.middle)) / (z.max() - drawn(h.middle))
    shades = studio.ramp(share ** DEEPEN, LOW, HIGH, least=0.0, most=1.0)
    shades[0] = shades[-1] = shades[:, 0] = shades[:, -1] = studio.linear(PLASTER)
    return shades


def water(stage: studio.Stage):
    """The studio's glass, with a body whose tint deepens with the thickness of glass that light passes through.

    The studio's glass is tinted at its surface alone, which suits a thin plate. Here the glass is a thick slab, and
    an absorbing body is added to it, so that a deep pool is seen darker than a shallow one. Its shadow is clear,
    so that the floors of the basins are lit through it.
    """
    made = stage.glass(TINT, shadow=1.0)
    tree = made.node_tree
    body = tree.nodes.new("ShaderNodeVolumeAbsorption")
    body.inputs["Color"].default_value = studio.linear(DEEP)
    body.inputs["Density"].default_value = DENSITY
    out = next(n for n in tree.nodes if n.bl_idname == "ShaderNodeOutputMaterial")
    tree.links.new(body.outputs["Volume"], out.inputs["Volume"])
    return made


def bending(glass) -> float:
    """The index of refraction of a glass of the studio, read from the material itself."""
    shader = next(n for n in glass.node_tree.nodes if n.bl_idname == "ShaderNodeBsdfPrincipled")
    return float(shader.inputs["IOR"].default_value)


def built(made) -> np.ndarray:
    """The points of a mesh the studio has built, where they stand in the scene."""
    flat = np.empty(3 * len(made.data.vertices), dtype=np.float32)
    made.data.vertices.foreach_get("co", flat)
    return flat.reshape(-1, 3).astype(float) + np.array(made.location, dtype=float)


def require_as_built(what: str, value: float, wanted: float) -> None:
    """Stop unless a height read back from a mesh of the scene is the height it is said to have."""
    if not abs(value - wanted) <= AS_BUILT:
        raise common.FigureError(f"{what} is at the height {value:.6f} in the scene, not at {wanted:.6f}")


def landscape(stage: studio.Stage, x: np.ndarray, y: np.ndarray, z: np.ndarray, h: Heights) -> None:
    """Build the block, and stop unless its mesh has the five named points at their heights."""
    matte = stage.material("painted", roughness=0.85, coat_weight=0.0, specular_ior_level=0.25)
    points = built(stage.relief(x, y, z, matte, base=0.0, colours=paint(z, h), name="Landscape"))
    for at, height, what in ((-SIDE, h.side, "the floor of the left-hand basin"),
                             (0.0, h.middle, "the floor of the middle basin"),
                             (SIDE, h.side, "the floor of the right-hand basin"),
                             (-PASS, h.saddle, "the left-hand pass"), (PASS, h.saddle, "the right-hand pass")):
        nearest = int(np.argmin((points[:, 0] - at) ** 2 + points[:, 1] ** 2))
        if not np.hypot(points[nearest, 0] - at, points[nearest, 1]) <= AS_BUILT:
            raise common.FigureError(f"the mesh of the landscape has no point at {what}")
        require_as_built(what, points[nearest, 2], float(drawn(height)))


def pools(stage: studio.Stage, x: np.ndarray, y: np.ndarray, z: np.ndarray, h: Heights) -> tuple[float, float]:
    """Build the glass that fills the basins up to the proved level; returns the height of its flat top and its index.

    The glass is one slab under the whole block, its front a distance GAP behind the cut and its other sides a
    distance INSET inside the block's, so that it shows only where the landscape is lower than its top: in the
    basins, seen from above and through the cut. Stops unless its top is at the proved level, its front stands
    behind the cut by less than a step of the sampled surface, and the landscape stands above its top all along the
    back and the ends, where the glass would otherwise show through the block.
    """
    top, low = float(drawn(h.proved)), 0.5 * FOOT
    clear = water(stage)
    near, far = -CUT + GAP, BACK - INSET
    glass = stage.box((0.0, 0.5 * (near + far), 0.5 * (top + low)), (2 * (LENGTH - INSET), far - near, top - low),
                      clear, bevel=POLISH, name="Glass up to the proved level")
    points = built(glass)
    require_as_built("the top of the glass", points[:, 2].max(), top)
    if not (0 < GAP < STEP and abs(points[:, 1].min() - near) <= AS_BUILT):
        raise common.FigureError("the front of the glass does not stand just behind the cut")
    gx, gy = np.meshgrid(x, y, indexing="ij")
    band = (np.abs(gx) >= LENGTH - INSET - STEP) | (gy >= BACK - INSET - STEP)
    if not (z[band].min() > top and points[:, 2].min() > 0 and low < z.min()):
        raise common.FigureError("the glass would show at the back or the ends of the block or under it")
    return top, bending(clear)


def require_ball_rests(x: np.ndarray, y: np.ndarray, z: np.ndarray, at: float, floor: float, top: float) -> None:
    """Stop unless a ball stands on the lowest point of its basin alone, under the glass and behind the cut."""
    gx, gy = np.meshgrid(x, y, indexing="ij")
    near = (np.abs(gx - at) <= 2 * BALL) & (np.abs(gy) <= 2 * BALL)
    gaps = np.sqrt((gx - at) ** 2 + gy ** 2 + (z - floor - BALL) ** 2)[near] - BALL
    if not (gaps.min() >= -EXACT and int((gaps <= 1e-9).sum()) == 1):
        raise common.FigureError(f"the ball at x = {at} does not rest on the lowest point of its basin alone")
    if not (floor + 2 * BALL < top and BALL < CUT - GAP):
        raise common.FigureError(f"the ball at x = {at} reaches the top of the glass or the cut")


def balls(stage: studio.Stage, x: np.ndarray, y: np.ndarray, z: np.ndarray, h: Heights, top: float) -> list[tuple]:
    """Build the three steel balls, each resting on the floor of its basin: the ring that is the minimum there.

    Returns the centres of the balls, from left to right.
    """
    centres = []
    for at, height, name in ((-SIDE, h.side, "Lk = -1"), (0.0, h.middle, "Lk = 0"), (SIDE, h.side, "Lk = +1")):
        floor = float(drawn(height))
        require_ball_rests(x, y, z, at, floor, top)
        ball = built(stage.sphere((at, 0.0, floor + BALL), BALL, stage.metal(), name=f"Ball: the ring with {name}"))
        require_as_built(f"the lowest point of the ball with {name}", ball[:, 2].min(), floor)
        centres.append((at, 0.0, floor + BALL))
    return centres


def staff(stage: studio.Stage, h: Heights, top: float) -> dict:
    """Build the measuring staff in the right-hand basin, with its two collars; returns its heights and its place.

    The rod stands beside the ball, on the line through the basins' centres, with its lower end let into the block
    and its flat top at the height of the passes. One collar is centred on the top of the glass and one on the
    sharper level. Stops unless the scene has them there, the rod and its collars stand in the right-hand pool,
    behind the cut and clear of the ball, and the collars and the top are clear of one another.
    """
    at = SIDE + STAFF
    ground = float(drawn(surface(at, 0.0, h)))
    tip, sharper = float(drawn(h.saddle)), float(drawn(h.sharper))
    turn = np.linspace(0, 2 * np.pi, 64)
    about = at + COLLAR * np.cos(turn), COLLAR * np.sin(turn)
    if not (PASS < at - COLLAR and at + COLLAR < LENGTH and STAFF - COLLAR > BALL and COLLAR < CUT - GAP
            and float(drawn(surface(*about, h)).max()) < top - 0.5 * THICK):
        raise common.FigureError("the staff does not stand in the right-hand pool, behind the cut and clear of the "
                                 "ball")
    edge = at + ROD * np.cos(turn), ROD * np.sin(turn)
    if not 0 < ground - SINK < float(drawn(surface(*edge, h)).min()):
        raise common.FigureError("the lower end of the staff is not let into the block all round")
    steel, ring = stage.metal(), stage.enamel(RING)
    rod = built(stage.cylinder((at, 0.0, ground - SINK), (at, 0.0, tip), ROD, steel, name="Staff"))
    lower = built(stage.disc((at, 0.0, top), (0, 0, 1), COLLAR, ring, thickness=THICK,
                             name="Collar at the proved level"))
    upper = built(stage.disc((at, 0.0, sharper), (0, 0, 1), COLLAR, ring, thickness=THICK,
                             name="Collar at the sharper level"))
    require_as_built("the top of the staff", rod[:, 2].max(), tip)
    require_as_built("the middle of the lower collar", 0.5 * (lower[:, 2].min() + lower[:, 2].max()), top)
    require_as_built("the middle of the upper collar", 0.5 * (upper[:, 2].min() + upper[:, 2].max()), sharper)
    if not (upper[:, 2].min() > lower[:, 2].max() and rod[:, 2].max() > upper[:, 2].max()):
        raise common.FigureError("the two collars and the top of the staff are not clear of one another")
    return {"at": at, "ground": ground, "tip": tip, "sharper": sharper}


def clear_of_landscape(start, end, h: Heights) -> bool:
    """Whether the straight line from one point of the scene to another is above the landscape wherever it is over it.

    The line is followed in small steps and stops just short of its end, which may lie on the landscape itself.
    """
    start, end = np.asarray(start, dtype=float), np.asarray(end, dtype=float)
    ray = start + np.linspace(0.0, 0.9995, 4000)[:, None] * (end - start)
    over = (np.abs(ray[:, 0]) <= LENGTH) & (ray[:, 1] >= -CUT) & (ray[:, 1] <= BACK)
    return bool((ray[over, 2] > drawn(surface(ray[over, 0], ray[over, 1], h))).all())


def require_seen(stage: studio.Stage, point, h: Heights, what: str) -> None:
    """Stop unless the camera sees a point of the scene over the landscape.

    The straight line from the camera to the point must be above the landscape wherever it is over the block. The
    glass, the balls and the staff are not counted as standing in the way.
    """
    if not clear_of_landscape(stage.scene.camera.location, point, h):
        raise common.FigureError(f"the camera does not see {what}: the landscape stands in the way")


def require_seen_through_glass(stage: studio.Stage, point, top: float, index: float, h: Heights, what: str) -> None:
    """Stop unless the camera sees a point in the glass through its front, along a line of sight bent where it enters.

    The line lies in the plane through the camera and the point square to the front of the glass. The place where it
    enters is found by bisection, so that the sines of its angles to the square, outside and inside, are in the ratio
    of the glass's index of refraction. That place must be above the ground of the cut and under the top of the glass,
    and the line must be above the landscape from there to the point. The balls and the staff are not counted as
    standing in the way.
    """
    eye, point = np.array(stage.scene.camera.location, dtype=float), np.asarray(point, dtype=float)
    face = -CUT + GAP
    across = point[[0, 2]] - eye[[0, 2]]
    reach, before, behind = float(np.hypot(*across)), float(face - eye[1]), float(point[1] - face)
    if not (reach > 0 and before > 0 and behind > 0):
        raise common.FigureError(f"{what} is not behind the front of the glass, or the camera is not in front of it")
    near, far = 0.0, reach
    for _ in range(80):
        s = 0.5 * (near + far)
        if s / np.hypot(s, before) < index * (reach - s) / np.hypot(reach - s, behind):
            near = s
        else:
            far = s
    flat = eye[[0, 2]] + 0.5 * (near + far) / reach * across
    entry = np.array([flat[0], face, flat[1]])
    if not (float(drawn(surface(entry[0], -CUT, h))) < entry[2] < top and clear_of_landscape(entry, point, h)):
        raise common.FigureError(f"the camera does not see {what} through the front of the glass")


def require_level(stage: studio.Stage, first, second, what: str) -> float:
    """Stop unless two points of one height are seen at one height in the picture; returns the difference seen."""
    off = abs(stage.project(first)[1] - stage.project(second)[1])
    if not off <= LEVEL:
        raise common.FigureError(f"{what} are not level in the picture: they differ by {off:.4f} of its height")
    return float(off)


def words(text: str, size: float) -> tuple[float, float]:
    """The width and height of a piece of lettering of one or more lines, in printer's points, as the studio sets it."""
    common.style()
    face = FontProperties(family=common.LETTERING)
    lines = text.split("\n")
    width = max(float(TextPath((0, 0), line, size=size, prop=face).get_extents().width) for line in lines)
    return width, 1.2 * size * len(lines)


def page(stage: studio.Stage) -> tuple[float, float]:
    """The width and the height of the printed picture, in printer's points."""
    wide = common.TEXT_WIDTH_IN * 72
    return wide, wide * stage.scene.render.resolution_y / stage.scene.render.resolution_x


def name(stage: studio.Stage, text: str, across: float, foot: float) -> float:
    """Set the name of a basin under the block, under the basin's ball, at the height NAMES of the picture.

    ``across`` is the place of the ball across the picture and ``foot`` the height in the picture of the lower edge
    of the cut. Stops unless the name stands clear under the block. Returns the space between them, in printer's points.
    """
    _, tall = page(stage)
    _, height = words(text, common.BASE_PT)
    space = (foot - NAMES) * tall - 0.5 * height
    if not space >= CLEAR:
        raise common.FigureError(f"the name {text!r} would stand {space:.1f} points under the block, less than {CLEAR}")
    stage.label(text, (across, NAMES))
    return float(space)


def note(stage: studio.Stage, text: str, point, across: float, skyline: np.ndarray) -> tuple[float, float, float]:
    """Set a sentence above the block, with a leader to a point of the scene.

    The words are centred at the share ``across`` of the picture's width and the share NOTES of its height;
    ``skyline`` holds the places in the picture of the points of the block's back edge. Stops unless the words stand
    clear above the block. Returns that space and the places of the left and right ends of the words, all in
    printer's points.
    """
    wide, tall = page(stage)
    width, height = words(text, common.BASE_PT)
    under = skyline[np.abs(skyline[:, 0] - across) * wide <= 0.5 * width + CLEAR]
    space = (NOTES - under[:, 1].max()) * tall - 0.5 * height
    if not space >= CLEAR:
        raise common.FigureError(f"the words {text!r} would stand {space:.1f} points above the block, less than "
                                 f"{CLEAR}")
    seen = stage.project(point)
    stage.label(text, point, offset=((across - seen[0]) * wide, (NOTES - seen[1]) * tall), leader=True)
    return float(space), across * wide - 0.5 * width, across * wide + 0.5 * width


def main() -> None:
    """Build the landscape, the glass, the balls and the staff, photograph them and letter the picture."""
    h = heights()
    x, y, z = sampled(h)
    require_basins(x, y, z, h)
    require_passes(x, y, z, h)
    lowest_rim = require_rim(z, h)
    under_glass = require_three_pools(x, y, z, float(drawn(h.proved)), "the level of the glass")
    require_three_pools(x, y, z, float(drawn(h.saddle)) - EXACT, "the passes")
    departure = require_section(y, z, h)

    stage = studio.Stage(__file__, extent=1.1 * LENGTH, aspect=2.0)
    landscape(stage, x, y, z, h)
    top, index = pools(stage, x, y, z, h)
    centres = balls(stage, x, y, z, h, top)
    rod = staff(stage, h, top)

    back = np.stack([x, np.full(len(x), BACK), z[:, -1]], axis=1)
    cut = np.stack([x, np.full(len(x), -CUT), z[:, 0]], axis=1)
    feet = np.array([[sx * LENGTH, sy, 0.0] for sx in (-1, 1) for sy in (-CUT, BACK)])
    stage.camera(azimuth=AZIMUTH, elevation=ELEVATION, fit=np.concatenate([back, cut, feet]), lens=LENS, margin=MARGIN,
                 room=ROOM)
    skyline = np.array([stage.project(point) for point in back])

    crossing = (PASS, 0.0, float(drawn(h.saddle)))
    tip = (rod["at"], 0.0, rod["tip"])
    marked = (rod["at"], -COLLAR, rod["sharper"])
    lake = (-SIDE + POOL[0], POOL[1], top)
    if not float(drawn(surface(lake[0], lake[1], h))) < top:
        raise common.FigureError("the place at which the glass is pointed at is not in a pool")
    for point, what in ((crossing, "the right-hand pass"), (tip, "the top of the staff"), (marked, "the upper collar"),
                        ((rod["at"], -COLLAR, top), "the lower collar"), (lake, "the glass pointed at")):
        require_seen(stage, point, h, what)
    for centre, what in zip(centres, ("the left-hand ball", "the middle ball", "the right-hand ball")):
        require_seen_through_glass(stage, centre, top, index, h, what)
    off = require_level(stage, tip, crossing, "the top of the staff and the right-hand pass")

    foot = stage.project((0.0, -CUT, 0.0))[1]
    spaces = [name(stage, text, stage.project(centre)[0], foot)
              for centre, text in zip(centres, ("$Lk = -1$", "$Lk = 0$", "$Lk = +1$"))]
    set_up = [note(stage, "proved: no path to the middle\nstays below this level", lake, ACROSS[0], skyline),
              note(stage, "one path found by\ncomputer crosses here", crossing, ACROSS[1], skyline),
              note(stage, "sharper bound from\na numerical search", marked, ACROSS[2], skyline)]
    spaces += [space for space, _, _ in set_up]
    spaces += [left - right for (_, _, right), (_, left, _) in zip(set_up[:-1], set_up[1:])]
    if not min(spaces) >= CLEAR:
        raise common.FigureError("two of the sentences above the block stand too close to one another")

    stage.computed.update({
        "heights above E_0, as read": {"floor of the middle basin": h.middle, "floors of the side basins": h.side,
                                       "proved level and top of the glass": h.proved, "sharper level": h.sharper,
                                       "passes and top of the staff": h.saddle},
        "heights above the floors of the side basins": {"proved level": h.proved - h.side,
                                                        "sharper level": h.sharper - h.side,
                                                        "passes": h.saddle - h.side},
        "height drawn for one unit of energy": SCALE,
        "height drawn for E_0 above the studio's floor": FOOT,
        "heights in the scene": {key: round(float(drawn(value)), 6) for key, value in h._asdict().items()},
        "least height of the rim, as an energy above E_0": round((lowest_rim - FOOT) / SCALE, 6),
        "greatest height of the block, as an energy above E_0": round((float(z.max()) - FOOT) / SCALE, 6),
        "greatest departure of the cut from the line of basins, as a share of the passes' height": round(departure, 6),
        "ground at the foot of the staff above the floor of its basin, as an energy": round(
            float(surface(rod["at"], 0.0, h)) - h.side, 6),
        "points of the sampled surface under the glass, in the three basins": under_glass,
        "index of refraction of the glass": index,
        "difference in the picture between the top of the staff and the pass": round(off, 6),
        "least room about a piece of lettering, in points": round(min(spaces), 2)})
    stage.finish([RESULT], "schematic")


if __name__ == "__main__":
    main()
