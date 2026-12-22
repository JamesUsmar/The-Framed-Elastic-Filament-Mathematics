"""Figure 14: energy along the path of steepest descent of Figure 13, and the bounds of Theorem 4.4 (Section 4.3).

What it is for: it shows, as a plot of computed numbers, the energy above E_0 of the planar circular states on the
path that Figure 13 draws: the two curves of steepest descent that leave the circular saddle of Theorem 4.4 along its
one unstable direction, one down to the circle with Lk = 1 and one down to the circle with Lk = 0 (Part 3 of
``filament/barrier.py``). The path runs from left to right in the order of Figure 13, from the circle with Lk = 1 over
the saddle to the circle with Lk = 0, against the distance travelled along it in the measure of ``descent``,
dR^2 + int |d psi|^2 dphi. The part on which psi winds once is drawn in one colour and the part on which it does not
wind in another, and a dot marks the state at which the normal field vanishes at one point. Level lines give E_{+-1} - E_0,
the level that Theorem 4.4 guarantees at a field zero, the saddle, and the two weaker comparison bounds. It claims no more than Theorem 4.4: the
path is one path within the family of planar circular states, and the least barrier is not known. The lower bounds
are printed rounded down and the saddle to the nearest digit, so that each printed inequality holds.

What it reads: ``results/barrier.json`` (``descent``, ``saddle`` and ``lower_bound``), ``results/static_barrier.json`` (``barrier.length_floors``), checked against
``results/MANIFEST.json``, and ``params/model.json``. What it writes: ``figures/fig13_phase_slip_barrier.png``,
``.svg`` and ``.json``.

Guards: those of ``figures/common.py``; and the script stops if the two curves do not meet at the saddle's energy, if
either does not end at the energy of its circle, if the energy rises along either away from the saddle, if the
winding does not change exactly once and on the way to Lk = 0, if the saddle lies below the optimised lower bound, or if it lies below the level guaranteed at a field zero;
each would contradict the results it draws.

How it is run: ``python figures/fig13_phase_slip_barrier.py`` from the repository's root.
"""
from __future__ import annotations

import math

from matplotlib import pyplot as plt

import common

TOL = 1e-6      # agreement asked of energies that the results give twice, in the units of F_C


def down(value: float) -> float:
    """``value`` rounded down to three decimals, so that a lower bound printed with three decimals still holds."""
    return math.floor(value * 1000) / 1000


def check(descent: dict, saddle: dict, bound: dict, floor: float) -> None:
    """Stop the figure if the path it reads is not the path that Theorem 4.4 and Figure 13 describe."""
    up, down_ = descent["to_lk1"], descent["to_lk0"]
    for name, branch, end in (("to_lk1", up, bound["gap"]), ("to_lk0", down_, 0.0)):
        excess = branch["excess"]
        if abs(excess[0] - saddle["excess"]) > 1e-3:
            raise common.FigureError(f"the curve {name} does not start at the saddle's energy")
        if abs(excess[-1] - end) > TOL:
            raise common.FigureError(f"the curve {name} does not end at the energy of its circle")
        if any(b > a + TOL for a, b in zip(excess, excess[1:])):
            raise common.FigureError(f"the energy rises along the curve {name}")
    if set(up["winding"]) != {1}:
        raise common.FigureError("psi does not wind once all the way down to the circle with Lk = 1")
    turns = [i for i, (a, b) in enumerate(zip(down_["winding"], down_["winding"][1:])) if a != b]
    if len(turns) != 1 or down_["winding"][0] != 1 or down_["winding"][-1] != 0:
        raise common.FigureError("the winding does not change exactly once, from 1 to 0, on the way to Lk = 0")
    if saddle["excess"] < bound["optimum"]:
        raise common.FigureError("the saddle lies below the optimised lower bound")
    if saddle["excess"] < floor:
        raise common.FigureError("the saddle, whose path has a field zero, lies below the level that Theorem 4.4 guarantees there")


def main() -> None:
    """Draw the figure."""
    common.style()
    cutoff = common.model()["L_cutoff"]
    data = common.result("barrier.json")
    floor = common.result("static_barrier.json")["barrier"]["length_floors"][2]    # Theorem 4.4: the level every path reaches at a field zero
    bound, saddle, descent = data["lower_bound"], data["saddle"], data["descent"]
    check(descent, saddle, bound, floor)
    up, down_ = descent["to_lk1"], descent["to_lk0"]
    # Distance from the circle with Lk = 1: the curve to Lk = 1 is read backwards, then the curve to Lk = 0 forwards.
    first = up["arc"][-1]
    x_up = [first - s for s in reversed(up["arc"])]
    e_up = list(reversed(up["excess"]))
    x_down = [first + s for s in down_["arc"]]
    e_down = down_["excess"]
    turn = next(i for i, w in enumerate(down_["winding"]) if w == 0)
    x_once = x_up + [first] + x_down[:turn]
    e_once = e_up + [saddle["excess"]] + e_down[:turn]
    x_none, e_none = x_down[turn - 1:], e_down[turn - 1:]
    vanish = descent["vanishing"]

    fig, ax = plt.subplots(figsize=(common.TEXT_WIDTH_IN, 3.6), constrained_layout=True)
    ax.plot(x_once, e_once, color=common.BLUE, lw=1.6, zorder=3,
            label=r"$\psi$ winds once ($Lk = 1$)")    # over the levels, so that no level hides the path
    ax.plot(x_none, e_none, color=common.ORANGE, lw=1.6, zorder=3,
            label=r"$\psi$ does not wind ($Lk = 0$)")
    ax.plot([first + vanish["arc"]], [vanish["excess"]], "o", color=common.INK, ms=4, zorder=4,
            label=r"$v$ vanishes at one point")
    levels = ((floor, common.INK, "solid", rf"guaranteed at a field zero, $F_C - E_0 \geq {down(floor):.3f}$"),
              (bound["gap"], common.GREY, "solid", r"$E_{\pm1} - E_0$, the circles with $Lk = \pm 1$"),
              (bound["at_cutoff"], common.GREY, "dashed", f"lower bound at $L_c = {cutoff:g}$, "
               rf"$\Delta F \geq {down(bound['barrier_cutoff']):.3f}$"),
              (bound["optimum"], common.INK, "dashdot",
               rf"lower bound minimised over $L$, $\Delta F \geq {down(bound['barrier_optimum']):.3f}$"),
              (saddle["excess"], common.INK, "dotted", rf"circular saddle, $\Delta F = {saddle['barrier']:.3f}$"))
    for level, colour, style, label in levels:
        ax.axhline(level, color=colour, ls=style, lw=0.9, label=label)
    ax.set_xlim(0, x_down[-1])
    ax.set_ylim(-0.25, saddle["excess"] + 0.45)
    ax.set_xlabel(r"distance along the path from the circle with $Lk = 1$, in the measure $dR^2 + \int |d\psi|^2\,d\phi$")
    ax.set_ylabel(r"$F_C - E_0$")
    fig.legend(loc="outside lower center", ncols=2, fontsize=common.SMALL_PT, frameon=False)
    common.save(fig, __file__, ["barrier.json"], "plot of computed numbers")


if __name__ == "__main__":
    main()
