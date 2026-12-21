"""Tests of the guards of ``explorations/render_buckled_shapes.py``, each made to fail, and of how it places a shape.

They need no Blender: the guards and the placing run before the studio is imported.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "explorations"))

import render_buckled_shapes as render                           # noqa: E402

COLLAPSED = "lk3_lambda20_aex0.02_moden2"                          # two of its vertices coincide


@pytest.mark.parametrize("case", list(render.CASES))
def test_every_case_passes_its_guards(case):
    """Each case photographed loads, and its twist computed in numpy is the one recorded."""
    shape = render.load(case)
    assert abs(shape["tw"] + shape["record"]["Wr"] - shape["lk"]) < render.LK_TOLERANCE


def test_an_unknown_case_is_refused():
    """A case that is not in CASES stops the script."""
    with pytest.raises(render.FigureError, match="not one of the cases"):
        render.load("lk9_nothing")


def test_a_collapsed_edge_is_refused(monkeypatch):
    """The run with a collapsed edge is stopped by the edge guard (and is not NaN-blind)."""
    monkeypatch.setitem(render.CASES, COLLAPSED, "test")
    with pytest.raises(render.FigureError, match="does not resolve"):
        render.load(COLLAPSED)


def test_a_mismatched_record_is_refused(monkeypatch, tmp_path):
    """A shape file whose recorded twist is not its own stops the script."""
    case = "lk2_lambda20_aex0.02_moden2"
    record = json.loads((render.RESULTS / "descents.json").read_text(encoding="utf-8"))
    record[case]["Tw"] += 0.01
    (tmp_path / "descents.json").write_text(json.dumps(record), encoding="utf-8")
    monkeypatch.setattr(render, "RESULTS", tmp_path)
    with pytest.raises(render.FigureError, match="twist computed here"):
        render.load(case)


def test_a_vanishing_field_is_refused(monkeypatch, tmp_path):
    """A field that falls below LEAST_FIELD anywhere stops the script."""
    case = "lk2_lambda20_aex0.02_moden2"
    data = json.loads((render.SHAPES / f"{case}.json").read_text(encoding="utf-8"))
    data["psi_real"][5], data["psi_imag"][5] = 0.0, 0.0
    (tmp_path / f"{case}.json").write_text(json.dumps(data), encoding="utf-8")
    monkeypatch.setattr(render, "SHAPES", tmp_path)
    with pytest.raises(render.FigureError, match="field falls"):
        render.load(case)


def test_placing_keeps_the_twist_and_stands_above_the_floor():
    """The turn that lays the shape flat is a rotation: the twist is unchanged, and nothing goes below the floor."""
    shape = render.load("lk2_lambda20_aex0.02_moden2")
    x, middle, field, extent = render.placed(shape)
    assert x[:, 2].min() > 0 and (middle + render.RIBBON * extent * field)[:, 2].min() > 0
    lengths = np.linalg.norm(np.roll(x, -1, axis=0) - x, axis=1)
    before = np.linalg.norm(np.roll(shape["x"], -1, axis=0) - shape["x"], axis=1)
    assert np.allclose(lengths, before)
    # the turned field, written back in the turned frame, gives the same twist
    _, u, w, _ = render.frames(x)
    psi = np.einsum("ij,ij->i", field, u) + 1j * np.einsum("ij,ij->i", field, w)
    assert abs(render.twist(x, psi) - shape["tw"]) < 1e-9


def test_the_record_is_clean_and_portable():
    """The record of the final pictures names a clean commit, uses forward slashes and ends lines with LF alone."""
    path = render.OUT / "record.json"
    if not path.is_file():
        pytest.skip("no final pictures have been rendered")
    raw = path.read_bytes()
    assert b"\r" not in raw
    record = json.loads(raw)
    assert "+dirty" not in record["_ran_on"] and record["_ran_on"] != "unknown"
    for picture in record["pictures"]:
        assert "\\" not in picture["picture"] and "\\" not in picture["shape_file"]
