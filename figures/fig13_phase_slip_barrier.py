"""Figure 13: energy along one circular path towards the phase-slip saddle, and the bounds of Theorem 4.4 (Section 4.3).

What it is for: it shows, as a plot of computed numbers, the energy above E_0 of the planar circular states found with
psi(0) held at m, each by lowering the energy from the state before, starting at the state with Lk = 1, as m falls to
the highest of them (Part 2 of ``filament/barrier.py``); the energy E_{+-1} of the states with Lk = +-1, the saddle,
and the two lower bounds that the theorem proves for every path. It claims no more than Theorem 4.4: the path is one
path within the family of planar circular states, and it is not the path of steepest descent that Figure 12 draws.
The lower bounds are printed rounded down and the saddle to the nearest digit, so that each printed inequality holds.

What it reads: ``results/barrier.json`` (the path, the saddle and the bounds), checked against
``results/MANIFEST.json``, and ``params/model.json``. What it writes: ``figures/fig13_phase_slip_barrier.png``,
``.svg`` and ``.json``.

Guards: those of ``figures/common.py``; and the script stops if the highest point of the path lies above the saddle
or below the optimised lower bound, either of which would contradict the results it draws.

How it is run: ``python figures/fig13_phase_slip_barrier.py`` from the repository's root.
"""
from __future__ import annotations

import math

from matplotlib import pyplot as plt

import common


def down(value: float) -> float:
    """``value`` rounded down to three decimals, so that a lower bound printed with three decimals still holds."""
    return math.floor(value * 1000) / 1000


def main() -> None:
    """Draw the figure."""
    common.style()
    cutoff = common.model()["L_cutoff"]
    data = common.result("barrier.json")
    bound, saddle = data["lower_bound"], data["saddle"]
    # The constrained minima are drawn up to the highest of them, the point from which Newton's method finds the
    # saddle; beyond it the minimiser leaves for the branch with Lk = 0, and those points are not one path with these.
    top = saddle["path_m"].index(saddle["path_top_m"]) + 1
    m, excess = saddle["path_m"][:top], saddle["path_excess"][:top]
    gap = bound["gap"]
    if max(excess) > saddle["excess"] + 1e-9 or max(excess) < bound["optimum"]:
        raise common.FigureError("the path's highest point is not between the optimised lower bound and the saddle")
    fig, ax = plt.subplots(figsize=(common.TEXT_WIDTH_IN, 3.6), constrained_layout=True)
    ax.plot(m, excess, color=common.BLUE, marker="o", ms=2.5, lw=1.2, label=r"circular states held at $\psi(0) = m$",
            zorder=3)                                    # over the levels, so that no level hides a state
    levels = ((gap, common.GREY, "solid", r"$E_{\pm1} - E_0$, the state with $Lk = \pm 1$"),
              (bound["at_cutoff"], common.ORANGE, "dashed", f"lower bound at $L_c = {cutoff:g}$, "
               rf"$\Delta F \geq {down(bound['barrier_cutoff']):.3f}$"),
              (bound["optimum"], common.ORANGE, "solid", rf"lower bound numerically minimised over $L$, "
               rf"$\Delta F \geq {down(bound['barrier_optimum']):.3f}$"),
              (saddle["excess"], common.INK, "dotted", rf"circular saddle, $\Delta F = {saddle['barrier']:.3f}$"))
    for level, colour, style, label in levels:
        ax.axhline(level, color=colour, ls=style, lw=1.0, label=label)
    ax.set_xlim(max(m) + 0.01, min(m) - 0.02)          # room at both ends, so that no state is cut by the frame
    ax.set_xlabel(r"$m = \psi(0)$, the normal field held at one point")
    ax.set_ylabel(r"$F_C - E_0$")
    fig.legend(loc="outside lower center", ncols=2, fontsize=common.SMALL_PT, frameon=False)
    common.save(fig, __file__, ["barrier.json"], "plot of computed numbers")


if __name__ == "__main__":
    main()
