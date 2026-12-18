"""Tests of ``figures/common.py``: a drawn figure's SVG is the same on every run, a missing result file stops, and
the words of a drawn figure must stand clear of its drawing and of one another."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "figures"))
import common  # noqa: E402

SCRIPT = ROOT / "figures" / "fig00_test_common.py"          # exists only while the test runs


def _draw():
    """A small figure with a fill clipped to a circle, the kind of clip path whose name matplotlib does not keep."""
    from matplotlib import patches, pyplot as plt
    fig, ax = plt.subplots(figsize=(2, 2))
    disc = patches.Circle((0.5, 0.5), 0.4, transform=ax.transAxes, facecolor="none")
    ax.add_patch(disc)
    ax.fill_between([0, 1], [0, 0], [1, 1], color=common.PALE).set_clip_path(disc)
    ax.plot([0, 1], [0, 1], color=common.BLUE)
    return fig


def test_a_drawn_figure_writes_the_same_svg_on_every_run():
    """Two runs of the same drawing give the same bytes, with the clip paths named in order."""
    SCRIPT.write_text('"""A figure drawn by the tests of common.py."""\n', encoding="utf-8")
    try:
        written = []
        for _ in range(2):
            fig = _draw()
            common.save(fig, str(SCRIPT), [], "schematic")
            written.append(SCRIPT.with_suffix(".svg").read_bytes())
        assert written[0] == written[1]
        assert b'<clipPath id="clip1"' in written[0] and b"url(#clip1)" in written[0]
    finally:
        for suffix in (".py", ".png", ".svg", ".json"):
            SCRIPT.with_suffix(suffix).unlink(missing_ok=True)


def test_a_missing_result_file_stops_the_figure():
    """Asking for a result file that does not exist stops with a FigureError, not a stray traceback."""
    with pytest.raises(common.FigureError, match="no result file"):
        common.result("no_such_result.json")


def _words_on(drawing):
    """A small figure whose axes run from 0 to 1 both ways, with ``drawing(ax)`` drawn on them."""
    from matplotlib import pyplot as plt
    fig, ax = plt.subplots(figsize=(3, 2))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    drawing(ax)
    return fig


def _guard(fig):
    """Run the guard on the words of a figure and close the figure, whatever the outcome."""
    from matplotlib import pyplot as plt
    try:
        common.require_clear_words(fig)
    finally:
        plt.close(fig)


def test_words_on_a_line_stop_the_figure():
    """Words set across a drawn line stop the figure, which names them."""
    def drawing(ax):
        ax.plot([0, 1], [0.5, 0.5], color=common.BLUE)
        ax.text(0.5, 0.5, "on the line", ha="center", va="center")
    with pytest.raises(common.FigureError, match="on the line"):
        _guard(_words_on(drawing))


def test_words_beside_a_line_and_on_a_pale_fill_pass():
    """Words clear of every line pass, also where a pale flat fill lies under them."""
    def drawing(ax):
        ax.axvspan(0.2, 0.8, color=common.PALE, lw=0)
        ax.plot([0, 1], [0.15, 0.15], color=common.BLUE)
        ax.text(0.5, 0.6, "on the band", ha="center", va="center")
    _guard(_words_on(drawing))


def test_a_leader_does_not_count_against_its_words_but_an_arrow_does():
    """The thin leader of a labelled arrow leaves its own words alone; an arrow drawn through words stops them."""
    def labelled(ax):
        ax.annotate("named", xy=(0.2, 0.2), xytext=(0.6, 0.7), arrowprops=dict(arrowstyle="-"))
    _guard(_words_on(labelled))

    def crossed(ax):
        ax.annotate("", xy=(0.9, 0.5), xytext=(0.1, 0.5), arrowprops=dict(arrowstyle="->"))
        ax.text(0.5, 0.5, "crossed", ha="center", va="center")
    with pytest.raises(common.FigureError, match="crossed"):
        _guard(_words_on(crossed))


def test_lines_of_contours_count_and_their_fills_do_not():
    """Words may stand on the shading between contours but not across the lines of contours."""
    import numpy as np
    x, y = np.meshgrid(np.linspace(0, 1, 50), np.linspace(0, 1, 50))

    def filled(ax):
        ax.contourf(x, y, x, levels=8, cmap="Blues", alpha=0.5)
        ax.text(0.5, 0.5, "on the shading", ha="center", va="center")
    _guard(_words_on(filled))

    def lined(ax):
        ax.contour(x, y, x, levels=8, colors=common.GREY, linewidths=0.4)
        ax.text(0.5, 0.5, "across the lines", ha="center", va="center")
    with pytest.raises(common.FigureError, match="across the lines"):
        _guard(_words_on(lined))


def test_words_in_a_legend_count():
    """The entries of a legend set over a line stop the figure like any other words."""
    def drawing(ax):
        ax.plot([0, 1], [0.5, 0.5], color=common.BLUE, label="a line")
        ax.plot([0, 1], [0.95, 0.95], color=common.ORANGE)
        ax.legend(loc="center", handlelength=1.0)
    with pytest.raises(common.FigureError, match="a line"):
        _guard(_words_on(drawing))


def test_two_overlapping_pieces_of_words_stop_the_figure():
    """Two pieces of words set over one another stop the figure."""
    def drawing(ax):
        ax.text(0.5, 0.5, "first words", ha="center", va="center")
        ax.text(0.55, 0.5, "second words", ha="center", va="center")
    with pytest.raises(common.FigureError, match="overlap"):
        _guard(_words_on(drawing))


def test_a_figure_whose_words_lie_on_its_drawing_writes_nothing():
    """``save`` stops before it writes the picture, the SVG or the record of a figure whose words lie on its drawing."""
    from matplotlib import pyplot as plt
    SCRIPT.write_text('"""A figure drawn by the tests of common.py."""\n', encoding="utf-8")
    try:
        fig = _words_on(lambda ax: (ax.plot([0, 1], [0.5, 0.5]), ax.text(0.5, 0.5, "over", ha="center")))
        with pytest.raises(common.FigureError, match="over"):
            common.save(fig, str(SCRIPT), [], "schematic")
        plt.close(fig)
        assert not any(SCRIPT.with_suffix(s).exists() for s in (".png", ".svg", ".json"))
    finally:
        for suffix in (".py", ".png", ".svg", ".json"):
            SCRIPT.with_suffix(suffix).unlink(missing_ok=True)
