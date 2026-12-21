"""Tests of ``explorations/model_buckled_loop.py``: the smooth model is the computed loop, and each guard can fail.

They need no Blender: the model and its guards are built before the studio is imported.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "explorations"))

import model_buckled_loop as model                                # noqa: E402


@pytest.fixture(scope="module")
def built():
    """The smooth model, after every guard."""
    return model.model()


def test_the_smooth_model_keeps_the_computed_loop(built):
    """The smooth curve keeps close to the polygon, and its writhe and twist are those recorded, adding up to Lk = 2."""
    checks = built["checks"]
    assert checks["points of the smooth curve"] == model.SUBDIVIDE * built["record"]["N"]
    assert checks["largest distance of the smooth curve from the polygon, in extents"] < model.DEVIATE * model.TUBE
    tw, wr = checks["twist of the smooth band"], checks["writhe of the smooth curve"]
    assert abs(tw - built["record"]["Tw"]) < model.AGREE and abs(wr - built["record"]["Wr"]) < model.AGREE
    assert abs(tw + wr - model.LK) < 1e-5


def test_the_smooth_curve_passes_through_every_vertex():
    """The spline is interpolating: every SUBDIVIDE-th point is a vertex of the polygon."""
    loop = model.loaded()
    points, u = model.smooth(loop["x"], loop["v"])
    assert np.allclose(points[::model.SUBDIVIDE], loop["x"], atol=1e-12)
    assert np.allclose(np.linalg.norm(u, axis=1), 1.0)


def test_the_band_is_normal_to_the_curve(built):
    """The field drawn is perpendicular to the smooth curve everywhere."""
    points = built["points"]
    tangent = np.roll(points, -1, axis=0) - np.roll(points, 1, axis=0)
    tangent /= np.linalg.norm(tangent, axis=1)[:, None]
    assert np.abs(np.einsum("ij,ij->i", tangent, built["u"])).max() < 0.02


def test_an_unknown_view_is_refused():
    """A view that is not in VIEWS stops the script."""
    with pytest.raises(model.FigureError, match="not one of the views"):
        model.views(["from-nowhere"])


def test_a_curve_that_strays_from_the_polygon_is_refused():
    """A smooth curve further from the polygon than DEVIATE of the tube's radius stops the script."""
    loop = model.loaded()
    points, _ = model.smooth(loop["x"], loop["v"])
    extent = float(np.linalg.norm(loop["x"] - loop["x"].mean(axis=0), axis=1).max())
    edge = loop["x"][1] - loop["x"][0]                             # the point 3 lies on the first edge
    across = np.cross(edge, [0.0, 0.0, 1.0])
    points[3] += model.TUBE * extent * across / np.linalg.norm(across)
    with pytest.raises(model.FigureError, match="strays"):
        model.require_close(loop["x"], points, extent)


def test_a_mismatched_twist_is_refused():
    """A smooth model whose twist is not the one recorded stops the script."""
    loop = model.loaded()
    points, u = model.smooth(loop["x"], loop["v"])
    record = dict(loop["record"], Tw=loop["record"]["Tw"] + 0.01)
    with pytest.raises(model.FigureError, match="smooth model has Tw"):
        model.require_same_topology(points, u, record)


def test_a_band_turned_once_more_is_refused():
    """A band given one extra turn round the curve changes the linking number, and the guard stops the script."""
    loop = model.loaded()
    points, u = model.smooth(loop["x"], loop["v"])
    tangent = np.roll(points, -1, axis=0) - np.roll(points, 1, axis=0)
    tangent /= np.linalg.norm(tangent, axis=1)[:, None]
    angle = 2 * np.pi * np.arange(len(points)) / len(points)
    turned = u * np.cos(angle)[:, None] + np.cross(tangent, u) * np.sin(angle)[:, None]
    with pytest.raises(model.FigureError, match="smooth model has Tw"):
        model.require_same_topology(points, turned, loop["record"])


def test_a_band_that_runs_through_the_tube_is_refused(built, monkeypatch):
    """A band wide enough to reach the other strand stops the script."""
    monkeypatch.setattr(model, "WIDTH", 0.3)
    with pytest.raises(model.FigureError, match="band passes"):
        model.require_clear(built["points"], built["u"], built["extent"])


def test_tubes_that_overlap_are_refused(built, monkeypatch):
    """A tube thick enough to run into another stretch of itself stops the script."""
    monkeypatch.setattr(model, "TUBE", 0.05)
    with pytest.raises(model.FigureError, match="tube overlap"):
        model.require_clear(built["points"], built["u"], built["extent"])


def test_a_model_below_the_floor_is_refused(built):
    """A model let down through the floor stops the script."""
    points = built["points"] - np.array([0.0, 0.0, built["extent"]])
    with pytest.raises(model.FigureError, match="below the floor"):
        model.require_clear(points, built["u"], built["extent"])
