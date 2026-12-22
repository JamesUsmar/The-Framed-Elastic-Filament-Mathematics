"""Figure 11: the two ways in which the ring with Lk = 2 would give way, below and above its window (Section 4.1, Remark 4.2).

What it is for: a rendered model of three circular equilibria X_*^(2) of Theorem 4.1, the ring whose arrow winds
twice, side by side at three values of lambda and at alpha_ex = 0: one below the window of Remark 4.2 in which that
ring has positive second variation, one inside it and one above it. The plot of Figure 10 shows the margins of the two criteria
against lambda; this figure shows what the ring itself does. The ring in the middle is the undisturbed circle. The
ring on the left is displaced along the direction in which its energy first falls below the window, where the
Eckhaus criterion (18) fails: the arrow's size would give way on one side of the ring, and the ring keeps its place. The
ring on the right is displaced along the direction in which its energy first falls above the window, where the
Michell criterion (19) fails: the ring would buckle out of round and out of its plane. A thin frosted circle marks each of
the two displaced rings as it was; on the left, where the curve has not moved, that circle lies inside the tube.

The directions: in the chart of equation (31), gamma = R_*((1 + u) cos phi, (1 + u) sin phi, w) and
v = (r_0 + rho)(cos(2 phi + theta0 + theta) e1 + sin(2 phi + theta0 + theta) e2), the second variation of F_C at
alpha_ex = 0 splits into Fourier modes, and the Hessian of mode n in the cosine and sine coefficients
(a1, a2, b1, b2, c1, c2, d1, d2) of (u, w, rho, theta) is ``filament.minimality.real_form`` of the closed-form block
``filament.minimality.block``. Below the window the least eigenvalue of the Hessian of mode n = 1 is negative, above
it that of mode n = 2, and of the modes n = 0 to 12 no other has a negative eigenvalue. Each of the two is double, a
pattern and the same pattern turned round the ring, and one unit eigenvector x is fixed by a rule: for n = 1 the one
whose coefficient c1 is greatest, so that the arrow is largest at phi = 0, and for n = 2 the one whose coefficient
b1 is greatest, so that the ring is highest at phi = 0. The ring is drawn displaced along x, by an amplitude, modulo
rigid motions, which is the sense in which Theorem 4.1 states the second variation. The Hessian of mode n = 1 has
four zero eigenvalues, the two slides and the two tilts of the ring, which cost nothing (proof of Theorem 4.1;
Figure 9 shows a slide and a tilt). An eigenvector is at right angles to them only in the inner product of the
coefficients, which has no meaning for the ring, and so x holds a slide and a tilt of its own: its coefficients of
u and w. That part is taken out. What is drawn for n = 1 is x less the one combination of the four zero modes that
has the same u and w; it lies on the slice of equation (32), the second variation along it is that along x, and it
leaves the ring where it was and changes its arrow alone. The Hessian of mode n = 2 has no zero eigenvalue, and x is
drawn whole.

The angle theta0 = pi turns every arrow through half a turn about the tangent. That is a rotation of v by a fixed
angle in the normal plane, under which every term of F_C is invariant (Section 2). With it the arrows at phi = 0 and
at phi = pi, the right-hand and the left-hand end of a ring in the photograph, lie level and point outward on the
two rings that keep their place, so that the longest and the shortest arrow of the ring on the left lie across the
camera's line of sight, one at each end, and are seen at their whole length. The displacement on the left also turns
the arrows, most at the farthest and the nearest point of the ring, where the modulus is r_0; with theta0 = pi those
two arrows too lie nearly across the line of sight. A guard holds that the camera sees more than nine tenths of the
length of each of the four, so that at those points an arrow looks as long as it is.

What is to scale and what is not: this is a schematic. The radii R_* of the three rings and the moduli r_0 of their
arrows are those of the closed form (16) at the three values of lambda, in one scale of length and with one drawn
length for a vector of modulus one (v has no unit of length of its own), and the photograph, taken with a long lens,
shows the three at scales that differ by less than one part in a hundred. The two directions are computed
eigenvectors and their size on the page is arbitrary: each amplitude is exaggerated for illustration, chosen so
that the change is plain to see while the ring as drawn still has less energy than its circle, which a guard
holds. The thickness of the tubes, the number of arrows, the height at which the rings are held and the distances
between them are chosen for illustration, and an arrow of modulus less than one is the arrow of modulus one made
smaller, thinner as well as shorter, which is the studio's rule. Only the direction in which the energy first falls
is shown: nothing in the picture says what becomes of a ring afterwards, and no eigenvalue is lettered. The
analysis is at alpha_ex = 0.

Sources: the equilibria, the two criteria, the window and the blocks of the second variation are the paper's own
(Theorem 4.1, Remark 4.2 and Proposition 4.5), which cite no work for them. The linking number that a guard measures
is that of a curve with the same curve pushed along its normal field, for which Section 2 cites Calugareanu
(doi:10.21136/CMJ.1961.100486), White (doi:10.2307/2373348) and Fuller (doi:10.1073/pnas.68.4.815), the entries
Calugareanu1961, White1969 and Fuller1971 of the paper.

What it reads: ``results/circle.json``, the entry ``windows`` (``exists_lk2``, the value of lambda above which the
circle with Lk = 2 exists, and ``stable_lk2_low`` and ``stable_lk2_high``, the edges of its window); and
``params/model.json`` (through ``common``) for the coefficients alpha_T, alpha_K and alpha_theta, for ``lambda``,
the value above the window, for ``lambda_quoted_r0``, the value inside it, and for ``grid_hessian``, the number of
points of the finite-difference check. The value below the window is half way between ``exists_lk2`` and
``stable_lk2_low``. No number is typed.
What it writes: ``figures/fig11_two_instabilities.jpg``, ``.blend`` and ``.json``; the record holds, for each ring,
its lambda as used and as lettered, how that lambda was chosen and the numbers it was chosen from (for the value
below the window, the two numbers read and how far it lies from each), its radius, its modulus and the margins of
the two criteria, the least eigenvalue of the Hessian of every mode scanned, the range of the arrow's modulus, the
linking number measured and how far the ring leaves its circle, and, for the two rings displaced, the eigenvalue
and the eigenvector, the slide and the tilt taken out of it and the vector drawn, the amplitude, how nearly the
closed-form Hessian agrees with the finite differences, the second difference of the energy along the vector drawn
and the energy of the ring as drawn less that of its circle; and, for the whole picture, the lengths chosen, the
spaces left and the parts of their lengths that the camera sees of four arrows of the ring below the window.

Guards (each stops the script and nothing is written): those of ``figures/studio.py`` and of ``figures/common.py``
on the result read, and
* the three values of lambda lie where the lettering says: the first between the value above which the circle
  exists and the lower edge of the window, the second between its edges, the third above its upper edge; and the
  edges read are those of the criteria, the Eckhaus margin vanishing at the lower and the Michell margin at the upper
  (``require_places``);
* the circle with Lk = 2 exists at each of the three values (``require_exists``, by ``filament.circle.exists``);
* below the window the Eckhaus margin is negative and the Michell margin positive, inside it both are positive, and
  above it the Eckhaus margin is positive and the Michell margin negative (``require_margins``);
* below the window the least eigenvalue of the Hessian of mode n = 1 is negative and mode n = 2 has none below
  -1e-8; above it the least eigenvalue of mode n = 2 is negative and mode n = 1 has none below -1e-8; inside it
  neither has one below -1e-8; and of the modes n = 0 to 12 none but the one drawn has an eigenvalue below -1e-8
  (``require_spectrum``);
* for the two modes drawn the closed-form Hessian agrees, entry by entry, with the finite-difference Hessian
  ``filament.hessian.mode_hessian`` on the grid of the parameter record, to a relative 1e-4
  (``require_finite_differences``), which checks independently that the coefficients and their signs are those of
  the chart drawn;
* the vector x fixed by the rule is an eigenvector, |H x - mu x| < 1e-8 |x|, of a least eigenvalue that is double
  (``require_eigenvector``);
* what is taken out of x is a combination of zero modes, |H k| < 1e-8 |x|, of which the Hessian of mode n = 1 has
  four and that of mode n = 2 none; what is left has no u and no w where a part was taken out, and the second
  variation along it is that along x (``require_zero_modes``);
* what is taken out is a rigid motion: the ring displaced along it by a small amplitude is the undisturbed ring slid
  and tilted with its arrows, curve and arrows agreeing to second order in the amplitude (``require_rigid``);
* the energy G, which is F_C at alpha_ex = 0, computed from the geometry alone and without the chart (``energy``),
  is that of Theorem 4.1 on each undisturbed ring; its second difference along the vector drawn, at a small
  amplitude, is the negative number x^T H x, so that the energy does first fall along what is drawn; and the ring
  as drawn has less energy than its circle (``require_falls``);
* each field drawn is normal to its curve (``geometry.require_normal``), is nowhere zero, its modulus staying above
  two fifths of r_0, and still winds twice (``geometry.require_linking``) (``require_field``);
* each ring is still a ring: its distance from its axis stays above half its radius, and no two parts of it more
  than a quarter of the way round from one another come within eight radii of the tube (``require_ring``);
* the picture shows what its lettering says: on the left the ring is the circle itself, the arrow's modulus is
  least, by more than a fifth of r_0, at the point opposite to the one where it is greatest, and the arrows at those
  two points lie level and point outward; in the middle the ring is the circle, every arrow has the modulus r_0 and
  the arrow at phi = 0 lies level and points outward; on the right the ring leaves its circle by more than a
  twentieth of its radius both in its plane and out of it (``require_shown``);
* the rings do not overlap in the ground plan (``require_apart``), and nothing drawn reaches the floor
  (``require_above_floor``);
* the frosted circle is thinner than the tube, so that it lies inside the tube of the ring that keeps its place
  (``require_reference_inside``);
* the camera sees the three rings at one scale, to within one part in a hundred (``require_one_scale``);
* the camera shows the arrow's size on the ring below the window as it is: of the arrows at phi = 0, pi/2, pi and
  3 pi/2, where the modulus is greatest, r_0, least and r_0, it sees more than nine tenths of the length
  (``require_sizes_seen``);
* the lettering under the rings stays clear of the models (``require_clear_lettering``).

How it is run: ``python figures/fig11_two_instabilities.py`` from the repository's root; with
``FILAMENT_RENDER=draft`` it writes a quick small picture to ``build/drafts/`` instead.
"""
from __future__ import annotations

import numpy as np

import common
import geometry
import studio

from filament import circle, hessian, minimality

RESULT = "circle.json"       # the result file read
LK = 2                       # the linking number of the three rings
TURN = np.pi                 # theta0, the fixed angle added to that of Theorem 4.1: the arrow at phi = 0 points outward
MODE = {"below": 1, "inside": None, "above": 2}      # the Fourier mode along which each ring is displaced
RULE = {1: 4, 2: 2}          # the coefficient made greatest to fix a mode's eigenvector: c1 for n = 1, b1 for n = 2
ZERO_MODES = {1: 4, 2: 0}    # the zero eigenvalues of a mode's Hessian: two slides and two tilts for n = 1, none for 2
AMPLITUDE = {"below": 0.50, "inside": 0.0, "above": 0.25}    # the size at which each unit eigenvector is drawn
WORDS = {"below": ("below the window:", "the arrow’s size would give way"),     # the two lines of words under each ring
         "inside": ("inside the window:", "positive second variation"),
         "above": ("above the window:", "the ring would buckle")}
# Lengths of the model, in the paper's units, in which the three radii lie between about 1.7 and 2.2.
TUBE = 0.070                 # the radius of the tube, the same for the three rings
REFERENCE = 0.040            # the radius of the frosted circle that marks a ring as it was
LENGTH = 0.80                # the drawn length of a vector of modulus one (v has no unit of length of its own)
SHAFT = 0.032                # the radius of the shaft of an arrow of modulus one
HEAD = 2.6                   # the radius of an arrow's head, in radii of its shaft
SPACING = 0.252              # the distance along a ring from one arrow to the next, as nearly as fours of arrows allow
PER_ARROW = 12               # points of a ring's curve from one arrow to the next
HEIGHT = 0.95                # the height of the undisturbed rings above the floor
GAP = 0.30                   # the clear distance between the reaches of neighbouring rings in the ground plan
# The photograph and its lettering.
AZIMUTH, ELEVATION, LENS = 0.0, 46.0, 300.0      # the camera: degrees round the model and above it, and its long lens
ASPECT = 2.6                 # the width of the picture over its height
ROOM = (0.0, 0.0, 0.27, 0.03)            # the parts of the picture kept free at its left, right, bottom and top
MARGIN = 1.04                # the camera's margin about the model
LINES = (0.200, 0.125, 0.050)            # the baselines of the three lines of lettering, as fractions of the height
CLEAR = 4.0                  # the least distance from a model to the top of the lettering under it, in printer's points
# How nearly what is said to hold must hold.
FLOOR = 1e-8                 # an eigenvalue below minus this is negative; a mode with none below it is not unstable
SCAN = 12                    # the modes n = 0 to SCAN are searched for a negative eigenvalue
AGREE = 1e-4                 # the closed-form Hessian against the finite differences, relative to its largest entry
EIGEN = 1e-8                 # |H x - mu x| over |x| for the eigenvector, and |H k| over |x| for the part taken out
ZERO = 1e-9                  # an eigenvalue within this of zero, relative to the largest, is a zero mode
SMALL = 1e-3                 # the small amplitude at which the fall of the energy and the rigid motion are measured
FALLS = 1e-3                 # the second difference of the energy against x^T H x, relative
RIGID = 5.0                  # a rigid motion agrees with its chart to this many times the small amplitude squared
REST = 1e-9                  # the energy of an undisturbed ring against that of Theorem 4.1
EXACT = 1e-9                 # for what is said to be equal or zero
MODULUS = 0.4                # the arrow's modulus stays above this part of r_0
GIVES_WAY = 0.2              # on the left the arrow's modulus falls below r_0 by more than this part of r_0
BUCKLES = 0.05               # on the right the ring leaves its circle by more than this part of its radius, each way
ROUND = 0.5                  # a ring stays further from its axis than this part of its radius
ONE_SCALE = 0.01             # how nearly the camera must see the three rings at one scale
SEEN = 0.9                   # the camera sees more than this part of the length of an arrow that shows the arrow's size


def coefficients(model: dict) -> circle.Coefficients:
    """The coefficients alpha_T, alpha_K and alpha_theta of the parameter record."""
    return circle.Coefficients(model["alpha_T"], model["alpha_K"], model["alpha_theta"])


def require_places(c: circle.Coefficients, windows: dict, values: dict[str, float]) -> None:
    """Stop unless the three values of lambda lie where the lettering says, about a window that is the criteria's own.

    The value below must lie between the lambda above which the circle exists and the lower edge of the window,
    the value inside between its edges and the value above beyond its upper edge. The lower edge read must be
    where the Eckhaus margin of equation (18) vanishes and the upper edge where the Michell margin of (19) does.
    """
    exists, low, high = windows["exists_lk2"], windows["stable_lk2_low"], windows["stable_lk2_high"]
    if not exists < values["below"] < low < values["inside"] < high < values["above"]:
        raise common.FigureError(f"the three values of lambda, {values}, do not lie below, inside and above the "
                                 f"window ({low}, {high}) of the circle that exists above {exists}")
    edges = abs(circle.eckhaus_margin(c, LK, low)), abs(circle.michell_margin(c, LK, high))
    if not max(edges) <= 1e-6:
        raise common.FigureError(f"the edges of the window in results/{RESULT} are not those of the criteria (18) "
                                 f"and (19): the margins there are {edges[0]:.2e} and {edges[1]:.2e}")


def require_exists(c: circle.Coefficients, name: str, lam: float) -> None:
    """Stop unless the upper-branch circle of equation (16) with Lk = 2 exists at this lambda."""
    if not circle.exists(c, LK, lam):
        raise common.FigureError(f"{name} the window: the circle with Lk = {LK} does not exist at lambda = {lam}")


def require_margins(c: circle.Coefficients, name: str, lam: float) -> tuple[float, float]:
    """Stop unless the two criteria say of a ring what its place about the window says; returns the two margins.

    Below the window the Eckhaus margin of (18) is negative and the Michell margin of (19) positive, inside it
    both are positive, and above it the Eckhaus margin is positive and the Michell margin negative.
    """
    eckhaus, michell = circle.eckhaus_margin(c, LK, lam), circle.michell_margin(c, LK, lam)
    wanted = {"below": eckhaus < 0 < michell, "inside": eckhaus > 0 and michell > 0,
              "above": michell < 0 < eckhaus}[name]
    if not wanted:
        raise common.FigureError(f"{name} the window, at lambda = {lam}, the Eckhaus margin is {eckhaus:.6g} and "
                                 f"the Michell margin {michell:.6g}, which is not what the lettering says")
    return eckhaus, michell


def mode_hessian(c: circle.Coefficients, lam: float, n: int) -> np.ndarray:
    """The Hessian of Fourier mode n >= 1 at the circle, in the coefficients (a1, a2, b1, b2, c1, c2, d1, d2).

    They are the cosine and sine coefficients of u, w, rho and theta in the chart of equation (31); the matrix is
    the real form of the closed-form block H_n of equation (34).
    """
    return minimality.real_form(minimality.block(c, LK, lam, n))


def least_eigenvalue(c: circle.Coefficients, lam: float, n: int) -> float:
    """The least eigenvalue of the second variation in Fourier mode n, in the coefficients of ``mode_hessian``.

    For n = 0, which has no sine part, it is that of the block H_0 with the factor 2 pi of equation (34).
    """
    if n == 0:
        return float(2 * np.pi * np.linalg.eigvalsh(minimality.block(c, LK, lam, 0)).min())
    return float(np.linalg.eigvalsh(mode_hessian(c, lam, n)).min())


def require_spectrum(c: circle.Coefficients, name: str, lam: float) -> list[float]:
    """Stop unless the mode drawn, and no other, has a negative eigenvalue; returns the least eigenvalue of each mode.

    Below the window the least eigenvalue of mode n = 1 must be negative and above it that of mode n = 2, and every
    other mode from n = 0 to SCAN, as every mode of the ring inside the window, must have none below -FLOOR. The
    eigenvalues that vanish are the rigid motions and the turn of the arrow.
    """
    least = [least_eigenvalue(c, lam, n) for n in range(SCAN + 1)]
    for n, value in enumerate(least):
        if n == MODE[name] and not value < -FLOOR:
            raise common.FigureError(f"{name} the window, at lambda = {lam}, the least eigenvalue of mode n = {n} "
                                     f"is {value:.3e}, which is not negative")
        if n != MODE[name] and not value >= -FLOOR:
            raise common.FigureError(f"{name} the window, at lambda = {lam}, mode n = {n} has the eigenvalue "
                                     f"{value:.3e}, and the figure shows no instability of that mode")
    return least


def require_finite_differences(c: circle.Coefficients, lam: float, n: int, points: int) -> float:
    """Stop unless the closed-form Hessian of a mode agrees with the finite-difference one; returns the difference.

    The finite differences are those of ``filament.hessian.mode_hessian``, which evaluates the discretised F_C on
    the curve and the field of the chart itself, so that agreement entry by entry, signs included, says that the
    coefficients are the ones the figure draws. The difference returned is relative to the largest entry.
    """
    closed = mode_hessian(c, lam, n)
    found = hessian.mode_hessian(hessian.Grid(points), c, n, LK, lam)
    off = float(np.abs(closed - found).max() / np.abs(closed).max())
    if not off <= AGREE:
        raise common.FigureError(f"the closed-form Hessian of mode n = {n} at lambda = {lam} differs from the "
                                 f"finite differences by a relative {off:.2e}, more than {AGREE:.0e}")
    return off


def require_eigenvector(matrix: np.ndarray, n: int) -> tuple[float, np.ndarray]:
    """The least eigenvalue of a mode's Hessian and the unit eigenvector fixed by the rule; stops unless it is one.

    The least eigenvalue is double: a pattern and the same pattern turned round the ring. Of the unit vectors of
    its eigenspace the one returned has the coefficient named in ``RULE`` as large as it can be, and positive. Stops
    unless the eigenvalue is double, to ZERO of the largest, and the next is not, the coefficient is there to fix
    the vector, and the vector returned satisfies |H x - mu x| < EIGEN |x|.
    """
    values, vectors = np.linalg.eigh(matrix)
    scale = float(np.abs(values).max())
    if not abs(values[1] - values[0]) <= ZERO * scale < values[2] - values[0]:
        raise common.FigureError(f"the least eigenvalue of mode n = {n} is not double: the three least are "
                                 f"{values[0]:.6g}, {values[1]:.6g} and {values[2]:.6g}")
    index = RULE[n]
    weight = float(np.hypot(vectors[index, 0], vectors[index, 1]))
    if not weight > 1e-3:
        raise common.FigureError(f"the coefficient that fixes the eigenvector of mode n = {n} is not in it")
    chosen = (vectors[index, 0] * vectors[:, 0] + vectors[index, 1] * vectors[:, 1]) / weight
    mu = float(values[0])
    residual = float(np.linalg.norm(matrix @ chosen - mu * chosen) / np.linalg.norm(chosen))
    if not residual < EIGEN:
        raise common.FigureError(f"the vector fixed for mode n = {n} is not an eigenvector: |H x - mu x| is "
                                 f"{residual:.2e} |x|")
    return mu, chosen


def require_zero_modes(matrix: np.ndarray, vector: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    """An eigenvector less the zero modes it holds, and what was taken out; stops unless that is all that was done.

    The zero modes of the Hessian of mode n = 1 are the two slides and the two tilts of the ring (proof of Theorem
    4.1), and the Hessian of mode n = 2 has none. What is taken out is the one combination of the zero modes with
    the eigenvector's own u and w, its first four coefficients, so that what is left lies on the slice of equation
    (32). Stops unless the number of zero modes is that of ``ZERO_MODES``, the part taken out satisfies
    |H k| < EIGEN |x|, what is left of a vector from which a part was taken has no u and no w, and the second
    variation along what is left is that along the eigenvector.
    """
    values, vectors = np.linalg.eigh(matrix)
    kernel = vectors[:, np.abs(values) <= ZERO * np.abs(values).max()]
    if kernel.shape[1] != ZERO_MODES[n]:
        raise common.FigureError(f"the Hessian of mode n = {n} has {kernel.shape[1]} zero eigenvalues, not the "
                                 f"{ZERO_MODES[n]} of the rigid motions")
    part = kernel @ np.linalg.solve(kernel[:4], vector[:4]) if ZERO_MODES[n] else np.zeros_like(vector)
    left = vector - part
    along = float(vector @ matrix @ vector)
    off = [float(np.linalg.norm(matrix @ part) / np.linalg.norm(vector)),
           float(np.abs(left[:4]).max()) if ZERO_MODES[n] else 0.0,
           abs(float(left @ matrix @ left) - along) / abs(along)]
    if not (off[0] < EIGEN and off[1] <= EXACT and off[2] <= EIGEN):
        raise common.FigureError(f"mode n = {n}: what is taken out of the eigenvector is not its zero modes and "
                                 f"nothing more: |H k| / |x| = {off[0]:.2e}, u and w left {off[1]:.2e}, second "
                                 f"variation changed by a relative {off[2]:.2e}")
    return left, part


def displaced(ring: dict, vector: np.ndarray, amplitude: float) -> tuple[np.ndarray, np.ndarray]:
    """The curve and the field of equation (31) for a ring moved along a vector of coefficients by an amplitude.

    gamma = R_*((1 + u) cos phi, (1 + u) sin phi, w) and v = (r_0 + rho)(cos(2 phi + TURN + theta) e1
    + sin(2 phi + TURN + theta) e2) in the frame of Theorem 4.1, where u, w, rho and theta are the amplitude times
    the cosine and sine of n phi with the coefficients (a1, a2, b1, b2, c1, c2, d1, d2) of the vector, n being the
    ring's mode; with the amplitude zero it is the circle of equation (16) with its arrows.
    """
    points = ring["points"]
    phi = geometry.angles(points)
    n = ring["mode"] or 0
    parts = amplitude * (np.outer(vector[0::2], np.cos(n * phi)) + np.outer(vector[1::2], np.sin(n * phi)))
    curve = geometry.chart(ring["radius"], parts[0], parts[1], n=points)
    return curve, geometry.normal_field(curve, ring["modulus"] + parts[2], LK * phi + TURN + parts[3])


def rotation(axis: np.ndarray, angle: float) -> np.ndarray:
    """The matrix of the rotation through an angle, in radians, about an axis through the origin (Rodrigues)."""
    k = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    cross = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3) + np.sin(angle) * cross + (1 - np.cos(angle)) * cross @ cross


def require_rigid(ring: dict) -> float:
    """Stop unless what was taken out of an eigenvector moves the ring and its arrows rigidly; returns the misfit.

    The part taken out has the coefficients (a1, a2) of u and (b1, b2) of w. The ring displaced along it by the
    amplitude SMALL, in the chart of equation (31), is compared with the undisturbed ring carried rigidly with its
    arrows: slid by SMALL R_* (a1, a2, 0) and turned through the angle SMALL |(b1, b2)| about the level axis
    (b2, -b1, 0). The point of the chart at the polar angle phi is the carried point that began at the angle
    phi + SMALL (a1 sin phi - a2 cos phi). The two curves, in radii, and the two fields must agree to RIGID times
    SMALL squared, which is what a comparison to first order leaves. The misfit returned is their largest
    difference over SMALL squared, and is zero where nothing was taken out.
    """
    part = ring["taken out"]
    if not np.abs(part).max() > 0:
        return 0.0
    radius, modulus = ring["radius"], ring["modulus"]
    curve, field = displaced(ring, part, SMALL)
    began = geometry.angles(ring["points"])
    began = began + SMALL * (part[0] * np.sin(began) - part[1] * np.cos(began))
    outward = np.stack([np.cos(began), np.sin(began), np.zeros_like(began)], axis=1)
    upright = np.array([0.0, 0.0, 1.0])
    angle = LK * began + TURN
    rest = modulus * (np.sin(angle)[:, None] * upright - np.cos(angle)[:, None] * outward)
    tilt = np.array([part[3], -part[2], 0.0])
    turn = rotation(tilt, SMALL * np.linalg.norm(tilt)) if np.linalg.norm(tilt) > 0 else np.eye(3)
    carried = radius * outward @ turn.T + SMALL * radius * np.array([part[0], part[1], 0.0])
    misfit = max(float(np.abs(curve - carried).max()) / radius, float(np.abs(field - rest @ turn.T).max())) / SMALL ** 2
    if not misfit <= RIGID:
        raise common.FigureError(f"{ring['name']} the window: what is taken out of the eigenvector is not a slide "
                                 f"and a tilt of the ring with its arrows: it misses one by {misfit:.3g} times "
                                 "the small amplitude squared")
    return misfit


def energy(curve: np.ndarray, field: np.ndarray, c: circle.Coefficients, lam: float) -> float:
    """G, the functional F_C of equation (4) at alpha_ex = 0, of a curve and its normal field, from their geometry.

    G = alpha_T L + alpha_K int |K|^2 ds + alpha_theta int |nabla_s^perp v|^2 ds + (lambda / 4) int (|v|^2 - 1)^2 ds.
    The length, the curvature vector and the covariant derivative are those of ``figures/geometry.py``, which take
    the points of the curve and the vectors of the field and know nothing of the chart of equation (31) or of the
    Hessians; the integrals over arc length are sums over the points, which for the smooth closed curves drawn
    here, of a few Fourier modes on some hundreds of points, are accurate to rounding.
    """
    _, speed = geometry.tangent(curve)
    step = speed * 2 * np.pi / len(curve)
    bending = float((geometry.curvature(curve) ** 2).sum(1) @ step)
    turning = float((geometry.covariant_derivative(curve, field) ** 2).sum(1) @ step)
    size = float((((np.asarray(field, dtype=float) ** 2).sum(1) - 1.0) ** 2) @ step)
    return c.alpha_T * geometry.length(curve) + c.alpha_K * bending + c.alpha_theta * turning + 0.25 * lam * size


def require_falls(ring: dict, c: circle.Coefficients) -> dict[str, float]:
    """Stop unless the energy first falls along the vector drawn, as measured on the geometry; returns what was found.

    The undisturbed ring must have the energy E_2 of Theorem 4.1 to REST. For a ring that is displaced, the second
    difference of G at the small amplitudes +SMALL and -SMALL along the vector drawn must be negative and equal to
    x^T H x, the second variation along the eigenvector, to a relative FALLS; and at the amplitude drawn the ring
    must still have less energy than its circle.
    """
    lam, vector = ring["lambda"], ring["drawn"]
    rest = energy(*displaced(ring, vector, 0.0), c, lam)
    found = {"energy of the undisturbed ring less E_2 of Theorem 4.1": rest - circle.energy(c, LK, lam)}
    if not abs(found["energy of the undisturbed ring less E_2 of Theorem 4.1"]) <= REST:
        raise common.FigureError(f"{ring['name']} the window: the undisturbed ring has not the energy of Theorem "
                                 f"4.1: it differs by {rest - circle.energy(c, LK, lam):.2e}")
    if ring["mode"] is None:
        return found
    second = (energy(*displaced(ring, vector, SMALL), c, lam) + energy(*displaced(ring, vector, -SMALL), c, lam)
              - 2 * rest) / SMALL ** 2
    expected = float(ring["eigenvector"] @ ring["hessian"] @ ring["eigenvector"])
    if not (second < 0 and abs(second - expected) <= FALLS * abs(expected)):
        raise common.FigureError(f"{ring['name']} the window: the energy does not fall along the vector drawn as "
                                 f"the eigenvalue says: its second difference is {second:.6g}, not {expected:.6g}")
    as_drawn = energy(ring["curve"], ring["field"], c, lam) - rest
    if not as_drawn < 0:
        raise common.FigureError(f"{ring['name']} the window: at the amplitude {ring['amplitude']} the ring as "
                                 f"drawn has more energy than its circle, by {as_drawn:.6g}")
    found.update({"second difference of the energy along the vector drawn": second,
                  "second variation x^T H x along the eigenvector": expected,
                  "energy of the ring as drawn less that of its circle": as_drawn})
    return found


def require_field(ring: dict) -> tuple[float, float, float]:
    """Stop unless a ring's field is normal, nowhere zero and winds twice; returns its extreme moduli and its Lk.

    The field is normal by ``geometry.require_normal``, its modulus stays above MODULUS of r_0, and the linking number
    of the curve with the curve pushed along the field is LK by ``geometry.require_linking``.
    """
    curve, field = ring["curve"], ring["field"]
    geometry.require_normal(curve, field)
    size = np.linalg.norm(field, axis=1)
    if not float(size.min()) > MODULUS * ring["modulus"]:
        raise common.FigureError(f"{ring['name']} the window: the arrow's modulus falls to {size.min():.3f}, below "
                                 f"{MODULUS} of r_0 = {ring['modulus']:.3f}")
    return float(size.min()), float(size.max()), geometry.require_linking(curve, field, LK)


def require_ring(ring: dict) -> float:
    """Stop unless a ring is still a ring; returns the least distance between two of its far parts.

    Its distance from its axis must stay above ROUND of its radius, so that it goes once round the axis, and no two
    of its points more than a quarter of the way round from one another may come within eight radii of the tube.
    """
    curve, radius = ring["curve"], ring["radius"]
    from_axis = np.hypot(curve[:, 0], curve[:, 1])
    if not float(from_axis.min()) > ROUND * radius:
        raise common.FigureError(f"{ring['name']} the window: the ring comes within {from_axis.min():.3f} of its "
                                 f"axis, less than {ROUND} of its radius")
    count = len(curve)
    apart = np.abs(np.arange(count)[:, None] - np.arange(count)[None, :])
    far = np.minimum(apart, count - apart) > count // 4
    least = float(np.linalg.norm(curve[:, None, :] - curve[None, :, :], axis=2)[far].min())
    if not least > 8 * TUBE:
        raise common.FigureError(f"{ring['name']} the window: two parts of the ring come within {least:.3f} of "
                                 "one another")
    return least


def leaves_circle(ring: dict) -> tuple[float, float]:
    """How far a ring as drawn leaves its undisturbed circle, in radii: in its plane, and out of it.

    The first is the greatest change of its distance from its axis and the second its greatest height above or
    below the plane of the circle.
    """
    curve, radius = ring["curve"], ring["radius"]
    return (float(np.abs(np.hypot(curve[:, 0], curve[:, 1]) / radius - 1.0).max()),
            float(np.abs(curve[:, 2]).max() / radius))


def off_outward(ring: dict, index: int) -> float:
    """How far the arrow at a point of a ring is from lying level and pointing straight out from the ring's axis.

    It is the greatest component of the difference between the arrow and the vector of its own modulus along the
    level line from the axis through the point.
    """
    point, arrow = ring["curve"][index], ring["field"][index]
    out = np.array([point[0], point[1], 0.0]) / np.hypot(point[0], point[1])
    return float(np.abs(arrow - np.linalg.norm(arrow) * out).max())


def require_shown(ring: dict) -> dict[str, float]:
    """Stop unless a ring shows what its lettering says; returns how far it leaves its circle and how its arrow changes.

    On the left the ring must be the circle itself, the arrow's modulus must be least, by more than GIVES_WAY of
    r_0, at the point opposite to the one where it is greatest, and the arrows at those two points must lie level
    and point outward. In the middle the ring must be the circle, every arrow must have the modulus r_0 and the
    arrow at phi = 0 must lie level and point outward. On the right the ring must leave its circle by more than
    BUCKLES of its radius both in its plane and out of it.
    """
    curve, field, modulus = ring["curve"], ring["field"], ring["modulus"]
    size = np.linalg.norm(field, axis=1)
    in_plane, out_of_plane = leaves_circle(ring)
    found = {"greatest change of the distance from the axis, in radii": in_plane,
             "greatest height above or below the plane, in radii": out_of_plane}
    name, count = ring["name"], len(curve)
    if name == "below":
        least, greatest = int(np.argmin(size)), int(np.argmax(size))
        fall = float((modulus - size.min()) / modulus)
        leaning = max(off_outward(ring, least), off_outward(ring, greatest))
        if not (max(in_plane, out_of_plane) <= EXACT and (least - greatest) % count == count // 2
                and fall > GIVES_WAY and leaning <= EXACT):
            raise common.FigureError(f"below the window the picture does not show the arrow's size giving way on "
                                     f"one side of a ring that keeps its place: the ring leaves its circle by "
                                     f"{max(in_plane, out_of_plane):.2e}, the modulus falls by {fall:.3f} of r_0, "
                                     f"and its least and greatest arrows miss the outward line by {leaning:.2e}")
        found.update({"fall of the arrow's modulus, as a part of r_0": fall,
                      "angle phi at which the modulus is least, in degrees": 360.0 * least / count,
                      "angle phi at which the modulus is greatest, in degrees": 360.0 * greatest / count})
    elif name == "inside":
        off = max(in_plane, out_of_plane, float(np.abs(size - modulus).max()), off_outward(ring, 0))
        if not off <= EXACT:
            raise common.FigureError(f"inside the window the ring drawn is not the undisturbed circle with its "
                                     f"arrows, pointing outward at phi = 0: it is off by {off:.2e}")
    elif not min(in_plane, out_of_plane) > BUCKLES:
        raise common.FigureError(f"above the window the picture does not show the ring out of round and out of its "
                                 f"plane: it leaves its circle by {in_plane:.3f} and {out_of_plane:.3f} of its radius")
    return found


def arrows(radius: float) -> int:
    """The number of arrows on a ring: the multiple of four that brings their spacing along it nearest to SPACING."""
    return 4 * int(round(2 * np.pi * radius / SPACING / 4))


def rings() -> list[dict]:
    """The three rings, from left to right, each with what is drawn of it, once every guard on the numbers has passed.

    For each ring the guards run in this order: the place of its lambda about the window, the existence of the
    circle, the two margins, the spectrum, and, for a ring that is displaced, the finite differences, the
    eigenvector and its zero modes; then the rigid motion taken out, the fall of the energy, the field, the ring
    and what the picture is to show.
    """
    model = common.model()
    c = coefficients(model)
    windows = common.result(RESULT)["windows"]
    values = {"below": 0.5 * (windows["exists_lk2"] + windows["stable_lk2_low"]),
              "inside": float(model["lambda_quoted_r0"]), "above": float(model["lambda"])}
    require_places(c, windows, values)
    chosen = {"below": {"rule": "half way between exists_lk2, the value of lambda above which the circle exists, "
                                "and stable_lk2_low, the lower edge of the window, both read from results/circle.json",
                        "exists_lk2 read": windows["exists_lk2"], "stable_lk2_low read": windows["stable_lk2_low"],
                        "below the edge by": windows["stable_lk2_low"] - values["below"],
                        "above exists_lk2 by": values["below"] - windows["exists_lk2"]},
              "inside": {"rule": "lambda_quoted_r0 of params/model.json, the value at which Table 2 quotes r_0",
                         "edges of the window read": [windows["stable_lk2_low"], windows["stable_lk2_high"]]},
              "above": {"rule": "lambda of params/model.json, the paper's value",
                        "stable_lk2_high read": windows["stable_lk2_high"]}}
    made = []
    for name in ("below", "inside", "above"):
        lam, n = values[name], MODE[name]
        require_exists(c, name, lam)
        margins = require_margins(c, name, lam)
        radius, modulus = circle.equilibrium(c, LK, lam)
        ring = {"name": name, "lambda": lam, "chosen": chosen[name], "mode": n, "radius": radius,
                "modulus": modulus, "margins": margins,
                "least": require_spectrum(c, name, lam), "amplitude": AMPLITUDE[name],
                "points": arrows(radius) * PER_ARROW, "drawn": np.zeros(8), "taken out": np.zeros(8)}
        if n is not None:
            ring["hessian"] = mode_hessian(c, lam, n)
            ring["agreement"] = require_finite_differences(c, lam, n, int(model["grid_hessian"]))
            ring["eigenvalue"], ring["eigenvector"] = require_eigenvector(ring["hessian"], n)
            ring["drawn"], ring["taken out"] = require_zero_modes(ring["hessian"], ring["eigenvector"], n)
        ring["rigid"] = require_rigid(ring)
        ring["curve"], ring["field"] = displaced(ring, ring["drawn"], ring["amplitude"])
        ring["energy"] = require_falls(ring, c)
        ring["least modulus"], ring["greatest modulus"], ring["linking"] = require_field(ring)
        ring["far parts"] = require_ring(ring)
        ring["shown"] = require_shown(ring)
        made.append(ring)
    return made


def level() -> tuple[np.ndarray, np.ndarray]:
    """The two level directions of the photograph: across it from left to right, and away from the camera."""
    turn = np.radians(AZIMUTH)
    return np.array([np.cos(turn), np.sin(turn), 0.0]), np.array([-np.sin(turn), np.cos(turn), 0.0])


def place(made: list[dict]) -> float:
    """Give each ring its reach and its centre, and return half the length of the row.

    The reach of a ring is the greatest distance of its centre line from its axis, the drawn length of its longest
    arrow and the radius of an arrow's head: no part of it is further from its axis than that. The rings stand side
    by side across the photograph, their reaches GAP apart, with the points of their circles nearest to the camera
    on one line; the row's middle is over the origin and every undisturbed ring is held at HEIGHT above the floor.
    """
    across, away = level()
    for ring in made:
        ring["reach"] = (float(np.hypot(ring["curve"][:, 0], ring["curve"][:, 1]).max())
                         + LENGTH * ring["greatest modulus"] + HEAD * SHAFT)
    row = sum(2 * ring["reach"] for ring in made) + GAP * (len(made) - 1)
    largest = max(ring["radius"] for ring in made)
    left = -0.5 * row
    for ring in made:
        ring["centre"] = ((left + ring["reach"]) * across + (ring["radius"] - largest) * away
                          + np.array([0.0, 0.0, HEIGHT]))
        left += 2 * ring["reach"] + GAP
    return 0.5 * row


def require_apart(made: list[dict]) -> float:
    """Stop unless no two rings overlap in the ground plan; returns the least clear distance between two of them."""
    least = np.inf
    for i, first in enumerate(made):
        for second in made[i + 1:]:
            clear = (float(np.linalg.norm((first["centre"] - second["centre"])[:2])) - first["reach"]
                     - second["reach"])
            if not clear > 0:
                raise common.FigureError(f"the rings {first['name']} and {second['name']} the window overlap in "
                                         f"the ground plan by {-clear:.3f}")
            least = min(least, clear)
    return float(least)


def drawn(ring: dict) -> dict[str, np.ndarray]:
    """What is handed to the studio for a ring: its tube, its arrows and the circle of the ring as it was."""
    chosen = np.arange(0, ring["points"], PER_ARROW)
    curve = ring["curve"] + ring["centre"]
    return {"curve": curve, "starts": curve[chosen], "vectors": LENGTH * ring["field"][chosen],
            "reference": geometry.circle(ring["radius"], ring["points"]) + ring["centre"]}


def require_reference_inside() -> None:
    """Stop unless the frosted circle is thinner than the tube, and so hidden in a ring that keeps its place."""
    if not REFERENCE < TUBE:
        raise common.FigureError(f"the frosted circle, of radius {REFERENCE}, is not thinner than the tube, of radius "
                                 f"{TUBE}, and would show on the ring that keeps its place")


def require_above_floor(shapes: list[dict]) -> float:
    """Stop unless every tube and every arrow is clear of the floor z = 0; returns the least height of an arrow tip."""
    lowest = min(float((shape["starts"] + shape["vectors"])[:, 2].min()) for shape in shapes)
    if not min(float(shape["curve"][:, 2].min()) for shape in shapes) > TUBE:
        raise common.FigureError("the tube of a ring reaches the floor")
    if not lowest > HEAD * SHAFT:
        raise common.FigureError(f"an arrow reaches the floor: the lowest tip is at the height {lowest:.3f}")
    return lowest


def require_one_scale(stage: studio.Stage, made: list[dict]) -> list[float]:
    """Stop unless the camera sees the three rings at one scale, to within ONE_SCALE; returns the three scales.

    The scale of a ring is the part of the picture's width that the diameter of its undisturbed circle across the
    photograph takes, divided by that diameter.
    """
    across, _ = level()
    scales = []
    for ring in made:
        ends = [stage.project(ring["centre"] + side * ring["radius"] * across)[0] for side in (-1.0, 1.0)]
        scales.append((ends[1] - ends[0]) / (2 * ring["radius"]))
    spread = (max(scales) - min(scales)) / min(scales)
    if not (min(scales) > 0 and spread <= ONE_SCALE):
        raise common.FigureError(f"the camera sees the rings at scales that differ by {spread:.1%}, more than "
                                 f"{ONE_SCALE:.0%}")
    return [float(scale) for scale in scales]


def require_sizes_seen(stage: studio.Stage, shape: dict, scale: float) -> list[float]:
    """Stop unless the camera shows the sizes of the arrows of the ring below the window as they are; returns them.

    At the four quarter points of that ring, phi = 0 where the modulus is greatest, phi = pi where it is least, and
    the farthest and the nearest point between them, where it is r_0, the length of the arrow in the picture, over
    the ring's scale, must be more than SEEN of its drawn length: an arrow there lies across the line of sight and
    does not look short because it points at the camera or away from it. What is returned is the part seen of
    each of the four arrows, in the order phi = 0, pi/2, pi and 3 pi/2.
    """
    count = len(shape["starts"])
    seen = []
    for k in range(0, count, count // 4):
        foot, tip = (np.array(stage.project(point)) for point in (shape["starts"][k],
                                                                  shape["starts"][k] + shape["vectors"][k]))
        length = float(np.hypot(tip[0] - foot[0], (tip[1] - foot[1]) / ASPECT)) / scale
        seen.append(length / float(np.linalg.norm(shape["vectors"][k])))
    if not min(seen) > SEEN:
        raise common.FigureError("below the window the camera does not show the arrow's size as it is: of the arrows "
                                 f"at the four quarter points it sees the parts {[round(part, 3) for part in seen]}, "
                                 f"and one is less than {SEEN}")
    return seen


def require_clear_lettering(stage: studio.Stage, shapes: list[dict]) -> float:
    """Stop unless the models stay clear of the lettering under them; returns the least distance, in printer's points.

    The lettering stands on the baselines ``LINES``, and its first line reaches no more than one size of type above
    its baseline. The distance returned is from the lowest point at which the camera sees a tube or the tip of an
    arrow to that height.
    """
    page_height = common.TEXT_WIDTH_IN * 72 / ASPECT
    top = LINES[0] * page_height + common.BASE_PT
    points = np.concatenate([np.concatenate([shape["curve"][::4], shape["starts"] + shape["vectors"]])
                             for shape in shapes])
    lowest = min(stage.project(point)[1] for point in points) * page_height
    if not lowest - top >= CLEAR:
        raise common.FigureError(f"a model comes within {lowest - top:.1f} points of the lettering under it, less "
                                 f"than {CLEAR:.0f}")
    return float(lowest - top)


def lettered(lam: float) -> str:
    """The value of lambda as it is lettered, to three significant figures, from the number the script used."""
    return rf"$\lambda = {lam:.3g}$"


def rounded(values) -> list[float]:
    """Numbers for the record, to nine decimals, with no negative zero."""
    return [round(float(value), 9) + 0.0 for value in values]


def record(ring: dict, scale: float) -> dict:
    """What the figure's record keeps of a ring."""
    kept = {"lambda": ring["lambda"], "lambda as lettered": lettered(ring["lambda"]),
            "how lambda was chosen": ring["chosen"], "radius R_*": ring["radius"], "modulus r_0": ring["modulus"],
            "margin of the Eckhaus criterion (18)": ring["margins"][0],
            "margin of the Michell criterion (19)": ring["margins"][1],
            f"least eigenvalue of the Hessian of each mode, n = 0 to {SCAN}": rounded(ring["least"]),
            "least and greatest modulus of the arrow drawn": [ring["least modulus"], ring["greatest modulus"]],
            "linking number measured on the drawn field": round(ring["linking"], 6),
            "arrows": ring["points"] // PER_ARROW, "scale in the picture": round(scale, 6),
            "centre": rounded(ring["centre"])}
    kept.update(ring["energy"])
    kept.update(ring["shown"])
    if ring["mode"] is not None:
        kept.update({"mode n drawn": ring["mode"], "amplitude drawn": ring["amplitude"],
                     "least eigenvalue of that mode's Hessian": ring["eigenvalue"],
                     "eigenvector x (a1, a2, b1, b2, c1, c2, d1, d2)": rounded(ring["eigenvector"]),
                     "slide and tilt taken out of it": rounded(ring["taken out"]),
                     "vector drawn": rounded(ring["drawn"]),
                     "misfit of what is taken out from a rigid motion, over the small amplitude squared":
                         round(ring["rigid"], 6),
                     "closed-form Hessian against finite differences, relative": ring["agreement"],
                     "least distance between two far parts of the ring": round(ring["far parts"], 6)})
    return kept


def main() -> None:
    """Check the three rings, build them, photograph them and letter them."""
    made = rings()
    half_row = place(made)
    clear = require_apart(made)
    shapes = [drawn(ring) for ring in made]
    lowest = require_above_floor(shapes)
    require_reference_inside()

    stage = studio.Stage(__file__, extent=half_row, aspect=ASPECT)
    blue, orange, frosted = stage.enamel(common.BLUE), stage.enamel(common.ORANGE), stage.ghost()
    seen = []
    for ring, shape in zip(made, shapes):
        if ring["mode"] is not None:                     # a displaced ring: the circle it was is shown frosted
            stage.tube(shape["reference"], REFERENCE, frosted, name=f"The ring as it was, {ring['name']} the window")
            seen.append(shape["reference"])
        stage.tube(shape["curve"], TUBE, blue, name=f"Ring gamma, {ring['name']} the window")
        stage.arrows(shape["starts"], shape["vectors"], orange, shaft=SHAFT, head=HEAD, full=LENGTH,
                     name=f"Normal field v, {ring['name']} the window")
        seen += [shape["curve"], shape["starts"] + shape["vectors"]]

    stage.camera(azimuth=AZIMUTH, elevation=ELEVATION, fit=np.concatenate(seen), lens=LENS, margin=MARGIN, room=ROOM)
    scales = require_one_scale(stage, made)
    below = [ring["name"] for ring in made].index("below")
    sizes = require_sizes_seen(stage, shapes[below], scales[below])
    space = require_clear_lettering(stage, shapes)
    for ring in made:
        x = stage.project(ring["centre"])[0]
        lines = [(lettered(ring["lambda"]), common.BASE_PT), (WORDS[ring["name"]][0], common.SMALL_PT),
                 (WORDS[ring["name"]][1], common.SMALL_PT)]
        for (text, size), y in zip(lines, LINES):
            stage.label(text, (x, y), va="baseline", size=size)

    stage.computed.update({
        "rings": {f"{ring['name']} the window": record(ring, scale) for ring, scale in zip(made, scales)},
        "drawn length of a vector of modulus one": LENGTH, "radius of the tube": TUBE,
        "angle theta0 added to that of Theorem 4.1, in degrees": float(np.degrees(TURN)),
        "least clear distance between two rings in the ground plan": round(clear, 6),
        "least height of an arrow's tip above the floor": round(lowest, 6),
        "part of its length that the camera sees of the arrow at phi = 0, 90, 180 and 270 degrees, below the window":
            [round(part, 4) for part in sizes],
        "least distance from a model to the lettering under it, in points": round(space, 2)})
    stage.finish([RESULT], "schematic")


if __name__ == "__main__":
    main()
