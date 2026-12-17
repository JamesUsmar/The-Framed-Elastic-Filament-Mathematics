"""Tests of ``figures/common.py``: a drawn figure's SVG is the same on every run, and a missing result file stops."""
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
