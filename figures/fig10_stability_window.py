"""Figure 10: the re-entrant stability window of the circle with Lk = 2 (Remark 4.2, Section 4.1).

What it is for: it shows, as a plot of computed numbers, the margins of the Eckhaus criterion, equation (18), and of
the Michell criterion, equation (19), against lambda for the circle with Lk = 2 at the declared coefficients and
alpha_ex = 0, with the window where both are positive shaded. It claims no more than Remark 4.2.

What it reads: ``params/model.json`` (the coefficients) and ``results/circle.json`` (the edges of the window and the
existence threshold, checked against ``results/MANIFEST.json``). The curves are evaluated from the closed form of
equation (16) by ``filament.circle``, the same code that wrote the results. What it writes:
``figures/fig10_stability_window.png``, ``.svg`` and ``.json``.

Guards: those of ``figures/common.py``; and the script stops if the margins it draws do not change sign at the edges
that ``results/circle.json`` records, or if the window it letters, rounded to three decimals, is not inside the window
computed.

Colours: the Eckhaus margin, the test of the arrow's size, is orange, the colour of the arrows of v in Figure 11; the
Michell margin, the test of bending, is blue, the colour of the ring there.

How it is run: ``python figures/fig10_stability_window.py`` from the repository's root.
"""
from __future__ import annotations

import numpy as np
from matplotlib import pyplot as plt

import common
from filament import circle

LK = 2


def main() -> None:
    """Draw the figure."""
    common.style()
    p = common.model()
    windows = common.result("circle.json")["windows"]
    c = circle.Coefficients(p["alpha_T"], p["alpha_K"], p["alpha_theta"])
    low, high, start = windows["stable_lk2_low"], windows["stable_lk2_high"], windows["exists_lk2"]
    lam = np.linspace(start + 1e-3, 10.0, 1200)
    eck = np.array([circle.eckhaus_margin(c, LK, x) for x in lam])
    mic = np.array([circle.michell_margin(c, LK, x) for x in lam])
    for f, edge in ((lambda x: circle.eckhaus_margin(c, LK, x), low), (lambda x: circle.michell_margin(c, LK, x), high)):
        if not f(edge - 1e-6) * f(edge + 1e-6) < 0:
            raise common.FigureError(f"a margin does not change sign at the recorded edge {edge}")
    shown = (float(f"{low:.3f}"), float(f"{high:.3f}"))
    if not low <= shown[0] < shown[1] <= high:
        raise common.FigureError(f"the window lettered, {shown[0]:.3f} to {shown[1]:.3f}, is not inside the window "
                                 f"computed, {low} to {high}")
    fig, axes = plt.subplots(1, 2, figsize=(common.TEXT_WIDTH_IN, 2.7), constrained_layout=True)
    for ax, margin, label, colour in ((axes[0], eck, r"Eckhaus margin $\lambda R_*^2 - \alpha_\theta(6Lk^2 - 1)$",
                                       common.ORANGE),
                                      (axes[1], mic, r"Michell margin $\sqrt{3}\,\alpha_K - \alpha_\theta r_0^2|Lk|$",
                                       common.BLUE)):
        ax.axvspan(low, high, color=common.PALE, lw=0)
        ax.axhline(0, color=common.GREY, lw=0.8)
        ax.plot(lam, margin, color=colour)
        ax.set_xlabel(r"$\lambda$")
        ax.set_title(label, loc="left")
        ax.set_xlim(lam[0], lam[-1])
    axes[0].text(0.5 * (low + high), 32.0, "positive second\nvariation for\n" + rf"${shown[0]:.3f} < \lambda < {shown[1]:.3f}$",
                 ha="center", va="top", fontsize=common.SMALL_PT, color=common.INK)   # centred in the window, in
                                                                                     # the clear space over the curve
    common.save(fig, __file__, ["circle.json"], "plot of computed numbers")


if __name__ == "__main__":
    main()
