"""Figure 16: the coercivity ratio of each Fourier mode on the slice, for the circles of Proposition 4.5 (Section 4.4).

What it is for: it shows, as a plot of computed numbers, the least eigenvalue of the Fourier block H_n of the second
variation, measured against the norm of X = H^2 x H^2 x H^1 x H^1 and restricted to the coordinates that the slice
Sigma leaves free, for n = 0 to 60, for the circle with Lk = 0 and the circles with Lk = +1 and -1 (which have the same
ratios), with the limit of each as n -> infinity. Every ratio is positive, which is the content of step (iii) of the
proof; the proof itself establishes positivity in ball arithmetic, and these floating-point numbers only illustrate it.

What it reads: ``results/minimality.json``, checked against ``results/MANIFEST.json``, and ``params/model.json``.
What it writes: ``figures/fig16_coercivity_by_mode.png``, ``.svg`` and ``.json``.

Guards: those of ``figures/common.py``; and the script stops if any ratio it draws is not positive, or if the least
ratio it finds is not the one the results record.

How it is run: ``python figures/fig16_coercivity_by_mode.py`` from the repository's root.
"""
from __future__ import annotations

from matplotlib import pyplot as plt

import common


def main() -> None:
    """Draw the figure."""
    common.style()
    common.model()
    data = common.result("minimality.json")
    fig, ax = plt.subplots(figsize=(common.TEXT_WIDTH_IN, 2.6), constrained_layout=True)
    for key, label, colour, marker in (("0", r"$Lk = 0$", common.BLUE, "o"),
                                       ("1", r"$Lk = \pm 1$", common.ORANGE, "s")):
        ratios = data[key]["ratios"]
        if min(ratios) <= 0:
            raise common.FigureError(f"a ratio for Lk = {key} is not positive")
        if abs(min(ratios) - data[key]["least_ratio"]) > 1e-12 * max(ratios):
            raise common.FigureError(f"the least ratio drawn for Lk = {key} is not the one recorded")
        ax.plot(range(len(ratios)), ratios, color=colour, marker=marker, ms=3, lw=1.0, label=label)
        ax.axhline(data[key]["limit_ratio"], color=colour, lw=0.8, ls="--")
    ax.axhline(0, color=common.GREY, lw=0.8)
    ax.set_xlabel(r"Fourier mode $n$")
    ax.set_ylabel("coercivity ratio")
    ax.set_xlim(-1, len(data["0"]["ratios"]))
    ax.set_ylim(bottom=-0.05)
    ax.legend(loc="lower right")
    ax.text(0.99, 0.97, "dashed: the limit as $n \\to \\infty$", transform=ax.transAxes, ha="right", va="top",
            fontsize=common.SMALL_PT, color=common.GREY)
    common.save(fig, __file__, ["minimality.json"], "plot of computed numbers")


if __name__ == "__main__":
    main()
