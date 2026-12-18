"""Figure 15: the chart and the slice of Proposition 4.5, and what a minimum modulo symmetries looks like (Section 4.4).

What it is for: a schematic in three panels. (a) The coordinates of the proof: a curve near the circle is written by its
polar angle phi, with u the relative change of radius and w the height, and the normal field v is written as
(r0 + rho)(cos(Lk phi + theta) e1 + sin(Lk phi + theta) e2) in the frame e2 (the vertical projected onto the normal
plane) and e1 = e2 x T, which points to the centre of the circle. (b) A made-up energy landscape drawn in shaded levels of a trough: along its floor the configurations are the circle
moved rigidly or with v turned by a constant angle, and the energy is the same; the slice Sigma crosses the floor at
the circle. (c) Along the slice the energy rises at least as c times the square of the distance, which is the
inequality of Proposition 4.5. Panels (b) and (c) picture the meaning of the proposition; they are not plots of F_C,
and the figure claims no more than the proposition.

Colours: v is orange, as in every figure of the paper, and nothing else is; the nearby curve and the circle X_* as a
point are blue; the frame and the circle drawn dashed are grey; the displacements R_* u and R_* w, the mark of the
angle, the orbit, the slice and the energy along it are black; and the bound c times the squared distance is grey and
dashed.

What it reads: ``params/model.json`` (through ``common``, for the record of inputs only); no result is drawn.
What it writes: ``figures/fig15_minimality_schematic.png``, ``.svg`` and ``.json``.

Guards: those of ``figures/common.py``.

How it is run: ``python figures/fig15_minimality_schematic.py`` from the repository's root.
"""
from __future__ import annotations

import numpy as np
from matplotlib import pyplot as plt

import common


def _curve(phi):
    """The nearby curve of panel (a), in the oblique view: polar radius, then the drawn x and y."""
    radius = 1 + 0.13 * np.cos(2 * phi) + 0.04 * np.sin(3 * phi)
    height = 0.2 * np.sin(2 * phi + 0.6)
    return radius, radius * np.cos(phi), TILT * radius * np.sin(phi) + height, height


TILT = 0.38                                         # the vertical squash of the oblique view of panel (a)


def chart(ax) -> None:
    """Panel (a): the circle seen obliquely, a nearby curve, the coordinates u and w, and the frame of the normal field."""
    phi = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(phi), TILT * np.sin(phi), color=common.GREY, lw=1.0, ls="--")
    _, x, y, _ = _curve(phi)
    ax.plot(x, y, color=common.BLUE, lw=1.6)
    p = 0.0                                          # where u is shown: the outward direction is along x
    radius, x1, _, _ = _curve(p)
    ax.annotate("", xy=(x1, 0.0), xytext=(1.0, 0.0), arrowprops=dict(arrowstyle="->", color=common.INK, lw=1.2,
                                                                      shrinkA=0, shrinkB=0))
    ax.plot([1.0, 1.0], [-0.04, 0.04], color=common.INK, lw=1.0)
    ax.text(1.17, -0.12, r"$R_* u$", color=common.INK, fontsize=common.SMALL_PT, va="center")
    p = -2.6                                         # where w is shown, at the front left of the loop
    radius, x2, y2, h2 = _curve(p)
    ax.annotate("", xy=(x2, y2), xytext=(x2, y2 - h2), arrowprops=dict(arrowstyle="->", color=common.INK,
                                                                      lw=1.2, shrinkA=0, shrinkB=0))
    ax.text(x2 - 0.12, y2 - h2 - 0.26, r"$R_* w$", color=common.INK, fontsize=common.SMALL_PT)
    q = 2.3                                          # where the frame and the normal field are shown, at the back left
    _, xq, yq, _ = _curve(q)
    e1 = -np.array([np.cos(q), TILT * np.sin(q)]) / np.hypot(np.cos(q), TILT * np.sin(q)) * 0.38   # to the centre
    e2 = np.array([0.0, 0.38])
    for vec, name, off in ((e1, r"$e_1$", (0.03, -0.09)), (e2, r"$e_2$", (-0.22, -0.02))):
        ax.annotate("", xy=(xq + vec[0], yq + vec[1]), xytext=(xq, yq),
                    arrowprops=dict(arrowstyle="->", color=common.GREY, lw=1.0, shrinkA=0, shrinkB=0))
        ax.text(xq + vec[0] + off[0], yq + vec[1] + off[1], name, color=common.GREY, fontsize=common.SMALL_PT)
    angle = 1.0
    v = (np.cos(angle) * e1 + np.sin(angle) * e2) * 1.5
    ax.annotate("", xy=(xq + v[0], yq + v[1]), xytext=(xq, yq),
                arrowprops=dict(arrowstyle="-|>", color=common.ORANGE, lw=1.4, shrinkA=0, shrinkB=0))
    ax.text(xq + v[0] + 0.06, yq + v[1] + 0.02, r"$v$", color=common.ORANGE)
    arc = np.linspace(0, angle, 30)
    ax.plot(xq + 0.5 * (np.cos(arc) * e1[0] + np.sin(arc) * e2[0]),
            yq + 0.5 * (np.cos(arc) * e1[1] + np.sin(arc) * e2[1]), color=common.INK, lw=0.8)
    aim = 0.15 * angle                               # the thin leader from the words meets the arc low down, under
                                                     # the nearby curve, which crosses the arc higher up
    ax.annotate(r"$Lk\,\varphi+\theta$", xy=(xq + 0.5 * (np.cos(aim) * e1[0] + np.sin(aim) * e2[0]),
                                         yq + 0.5 * (np.cos(aim) * e1[1] + np.sin(aim) * e2[1])),
                xytext=(xq + 0.55, yq - 0.09), fontsize=common.SMALL_PT, va="center",
                arrowprops=dict(arrowstyle="-", color=common.INK, lw=0.6, shrinkA=2, shrinkB=0))
    ax.text(0.0, -0.72, "the circle (dashed) and a nearby curve", ha="center", fontsize=common.SMALL_PT,
            color=common.GREY)
    ax.set_xlim(-1.35, 1.45)
    ax.set_ylim(-0.75, 0.95)
    ax.set_aspect("equal")
    ax.set_anchor("N")                               # at the top of its place, so that its title lines up with the others
    ax.axis("off")
    ax.set_title("(a) coordinates about the circle", loc="left")


def _energy(s, d):
    """The made-up landscape of panels (b) and (c): flat along s, rising across d."""
    return d ** 2 * (1 + 0.3 * np.sin(2.2 * s)) + 0.25 * d ** 4


def landscape(ax) -> None:
    """Panel (b): shaded levels of a trough whose floor, the orbit of the symmetries, is flat, with the slice across it."""
    s, d = np.meshgrid(np.linspace(-1, 1, 200), np.linspace(-1, 1, 200))
    ax.contourf(s, d, _energy(s, d), levels=12, cmap="Blues", alpha=0.55)
    ax.plot([-1, 1], [0, 0], color=common.INK, lw=2.0)
    ax.text(0.98, 0.06, "orbit:\nsame energy", ha="right", va="bottom", fontsize=common.SMALL_PT, color=common.INK)
    ax.plot([0, 0], [-1, 1], color=common.INK, lw=1.2)
    ax.text(0.06, 0.45, r"slice $\Sigma$", fontsize=common.SMALL_PT, color=common.INK)
    ax.plot([0], [0], "o", color=common.BLUE, ms=5)
    ax.text(-0.06, -0.08, r"$X_*$", color=common.BLUE, ha="right", va="top")
    ax.text(-0.95, -0.45, "darker:\nmore energy", ha="left", va="center", fontsize=common.SMALL_PT, color=common.INK)
    ax.set_xlabel("moving the circle, turning $v$")
    ax.set_ylabel("away from the orbit")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title("(b) the energy near the orbit", loc="left")


def section(ax) -> None:
    """Panel (c): the energy along the slice, above the parabola c times the squared distance."""
    d = np.linspace(-1, 1, 200)
    ax.plot(d, _energy(0.0, d), color=common.INK, lw=1.8, label="energy along $\\Sigma$")
    ax.plot(d, 0.7 * d ** 2, color=common.GREY, lw=1.2, ls="--", label=r"$c\,\|\hat x\|^2$")
    ax.plot([0], [0], "o", color=common.BLUE, ms=5)
    ax.set_xlabel(r"position along $\Sigma$")
    ax.set_ylabel(r"$F_C - F_C[X_*]$")
    ax.set_xticks([0])
    ax.set_xticklabels(["$X_*$"])
    ax.set_yticks([0])
    ax.legend(loc="upper center")
    ax.set_title("(c) across the orbit", loc="left")


def main() -> None:
    """Draw the figure."""
    common.style()
    common.model()
    fig, axes = plt.subplots(1, 3, figsize=(common.TEXT_WIDTH_IN, 2.5), constrained_layout=True,
                             gridspec_kw={"width_ratios": [1.45, 1.0, 1.0]})
    chart(axes[0])
    landscape(axes[1])
    section(axes[2])
    common.save(fig, __file__, [], "schematic")


if __name__ == "__main__":
    main()
