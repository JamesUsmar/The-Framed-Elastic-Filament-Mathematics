"""Tests of Figure 12's data and guards: ``filament/buckled_shape.py`` and ``figures/fig12_buckled_shape.py``.

Each guard is made to fail once. The figure's script is imported with a stand-in for ``figures/studio.py``, which
needs Blender; its guards run before the studio is used.
"""
from __future__ import annotations

import json
import sys
import types
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "figures"))
import common                                                       # noqa: E402

# The stand-in is in place only while the figure's script is imported, so that where Blender is installed the tests
# of the real studio (tests/test_studio.py) still import the real module.
_real_studio = sys.modules.get("studio")
sys.modules["studio"] = types.ModuleType("studio")
try:
    import fig12_buckled_shape as figure                            # noqa: E402
finally:
    if _real_studio is None:
        del sys.modules["studio"]
    else:
        sys.modules["studio"] = _real_studio
from filament import buckled_shape                                  # noqa: E402
from filament.framed_polygon import field                           # noqa: E402
from filament.paths import GuardError                               # noqa: E402


def _copy(tmp_path, monkeypatch, change_shape=None, change_record=None):
    """Copies of the shape file and the record, changed as asked, put in place of the real ones."""
    shape = json.loads(buckled_shape.SHAPE.read_text(encoding="utf-8"))
    record = json.loads(buckled_shape.RECORD.read_text(encoding="utf-8"))
    if change_shape:
        change_shape(shape)
    if change_record:
        change_record(record[buckled_shape.CASE])
    (tmp_path / "shape.json").write_text(json.dumps(shape), encoding="utf-8")
    (tmp_path / "descents.json").write_text(json.dumps(record), encoding="utf-8")
    monkeypatch.setattr(buckled_shape, "SHAPE", tmp_path / "shape.json")
    monkeypatch.setattr(buckled_shape, "RECORD", tmp_path / "descents.json")
    monkeypatch.setattr(buckled_shape, "ROOT", tmp_path)


def test_the_result_is_what_the_caption_says():
    """Lk = 2 at the paper's lambda, a critical point with no downhill direction, Wr + Tw = 2, part of it writhe."""
    out = buckled_shape.compute()
    assert out["Lk"] == 2 and out["downhill_directions"] == 0
    assert abs(out["Wr"] + out["Tw"] - 2) < 1e-6 and 0 < out["Tw"] < 2
    assert out["energy"] < out["circle_energy"]


def test_a_collapsed_edge_is_refused(tmp_path, monkeypatch):
    """Two coincident vertices stop the reading."""
    def collapse(shape):
        shape["vertices"][5] = shape["vertices"][6]
    _copy(tmp_path, monkeypatch, change_shape=collapse)
    with pytest.raises(GuardError, match="mean edge"):
        buckled_shape.compute()


def test_a_wrong_record_is_refused(tmp_path, monkeypatch):
    """A recorded twist that is not the shape's own stops the reading."""
    _copy(tmp_path, monkeypatch, change_record=lambda r: r.update(Tw=r["Tw"] + 1e-3))
    with pytest.raises(GuardError, match="recomputed"):
        buckled_shape.compute()


def test_another_lambda_is_refused(tmp_path, monkeypatch):
    """A shape computed at another lambda than the paper's stops the reading."""
    _copy(tmp_path, monkeypatch, change_shape=lambda s: s.update({"lambda": 25.0}))
    with pytest.raises(GuardError, match="not the paper's"):
        buckled_shape.compute()


def test_an_unsettled_descent_is_refused(tmp_path, monkeypatch):
    """A descent that did not end at a critical point stops the reading."""
    _copy(tmp_path, monkeypatch, change_record=lambda r: r.update(ended="contact"))
    with pytest.raises(GuardError, match="not at a critical point"):
        buckled_shape.compute()


@pytest.fixture
def scene():
    """The loop as the figure places it."""
    loop = figure.loaded()
    x, v, middle, extent = figure.placed(loop["x"], field(loop["x"], loop["psi"]))
    return loop, x, v, middle, extent


def test_the_figure_guards_pass(scene):
    """The placed loop keeps its twist, stands above the floor, and its band clears the other stretches."""
    loop, x, v, middle, extent = scene
    assert abs(figure.require_same_loop(loop, x, v) - loop["record"]["Tw"]) < 1e-9
    assert figure.require_above_floor(x, middle, v, extent) > 0
    assert figure.require_band_clear(x, middle, v, extent) > 0
    assert figure.require_tubes_apart(x, extent) > 0


def test_a_field_turned_wrongly_is_refused(scene):
    """A field not turned with the loop has another twist, and stops the figure."""
    loop, x, v, middle, extent = scene
    with pytest.raises(common.FigureError, match="twist"):
        figure.require_same_loop(loop, x, field(loop["x"], loop["psi"]))


def test_a_loop_below_the_floor_is_refused(scene):
    """A loop let down through the floor stops the figure."""
    loop, x, v, middle, extent = scene
    down = np.array([0.0, 0.0, extent])
    with pytest.raises(common.FigureError, match="below the floor"):
        figure.require_above_floor(x - down, middle - down, v, extent)


def test_a_band_through_a_tube_is_refused(scene, monkeypatch):
    """A tube so thick that the band of the other strand runs into it where the strands cross stops the figure."""
    loop, x, v, middle, extent = scene
    monkeypatch.setattr(figure, "TUBE", 0.05)
    with pytest.raises(common.FigureError, match="inside the tube"):
        figure.require_band_clear(x, middle, v, extent)


def test_tubes_that_overlap_are_refused(scene, monkeypatch):
    """A tube thicker than half the least distance between two stretches stops the figure."""
    loop, x, v, middle, extent = scene
    assert figure.require_tubes_apart(x, extent) > 0
    monkeypatch.setattr(figure, "TUBE", 0.05)
    with pytest.raises(common.FigureError, match="overlap"):
        figure.require_tubes_apart(x, extent)
