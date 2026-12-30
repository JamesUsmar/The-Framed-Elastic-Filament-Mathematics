"""Tests of the film's shot: its pace, its shapes and its guards. They need no Blender and render nothing."""
import sys
from pathlib import Path

import hashlib
import json

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "film"))
import shot08_closing as shot  # noqa: E402


@pytest.fixture(scope="module")
def data():
    """The shot's stored shapes."""
    return shot.shapes()


def test_the_pace_never_goes_back_and_meets_its_events(data):
    """The place on the route rises from frame to frame, with the top and the closing on their frames."""
    at = shot.places(data["vanish"])
    s = at(np.arange(shot.LAST + 1))
    assert (np.diff(s) > 0).all() and s[shot.TOP] == pytest.approx(0) and s[shot.CLOSED] == pytest.approx(data["vanish"])
    with pytest.raises(shot.FilmError):
        shot.places(-0.1)


def test_the_band_closes_on_one_frame_only(data):
    """The arrow at angle zero is zero at the closing and at no other stored frame, and the turn goes there."""
    zero = [one["frame"] for one in data["states"] if one["least"] < 1e-9]
    assert zero == [shot.CLOSED]
    assert all(one["turns"] == (1 if one["frame"] < shot.CLOSED else 0) for one in data["states"] if one["frame"] != shot.CLOSED)


def test_the_finer_curve_passes_through_the_computed_values():
    """Drawing more points changes none of the computed ones."""
    values = np.random.default_rng(0).normal(size=128) + 1j * np.random.default_rng(1).normal(size=128)
    assert np.allclose(shot.fine(values)[::shot.FINER], values)


def test_a_wrong_closing_stops_the_shot(monkeypatch):
    """A route whose shortest arrow stands elsewhere is refused."""
    route = shot.website.route

    def turned(*given):
        """The route with its fields moved a few places round."""
        return [{**one, "re": one["re"][5:] + one["re"][:5], "im": one["im"][5:] + one["im"][:5]} for one in route(*given)]
    monkeypatch.setattr(shot.website, "route", turned)
    with pytest.raises(shot.FilmError, match="angle zero"):
        shot.shapes()


def test_an_upright_tube_and_missing_frames_are_refused(tmp_path):
    """The two other guards fail when they should."""
    w = np.linspace(0, 2 * np.pi, 40, endpoint=False)
    with pytest.raises(shot.FilmError, match="upright"):
        shot.tube(np.stack([np.cos(w), 0 * w, np.sin(w)], axis=1), 0.1)
    with pytest.raises(shot.FilmError, match="missing"):
        shot.clip(tmp_path, tmp_path / "x.mp4")


def test_voices_that_overlap_are_refused(tmp_path):
    """The parts of a voice are laid at their seconds, and one that would run into the next is refused."""
    soundfile = pytest.importorskip("soundfile")
    import finish
    for k in (1, 2):
        soundfile.write(tmp_path / f"plain-{k}.wav", 0.2 * np.ones(24000), 24000)
    laid = finish.lay(tmp_path, "plain")
    assert len(laid) == 48000 * shot.LAST // shot.RATE and np.abs(laid).max() == pytest.approx(0.7)
    soundfile.write(tmp_path / "plain-1.wav", 0.2 * np.ones(24000 * 4), 24000)
    with pytest.raises(shot.FilmError, match="starts before"):
        finish.lay(tmp_path, "plain")


def test_the_stored_scene_is_the_shot_as_it_stands(data):
    """The record beside the Blender file was made by this script, from states that the results still give."""
    record = json.loads((shot.ROOT / "film" / "shot08_closing.json").read_text())
    assert record["inputs"]["film/shot08_closing.py"] == hashlib.sha256((shot.ROOT / "film" / "shot08_closing.py").read_bytes()).hexdigest()
    assert len(record["states"]) == len(data["states"])
    for held, now in zip(record["states"], data["states"]):
        assert held["turns"] == now["turns"]
        assert np.allclose([held[k] for k in ("frame", "s", "excess", "least")], [now[k] for k in ("frame", "s", "excess", "least")], atol=1e-6)


def test_the_academic_strip_names_its_numbers_by_symbols(data):
    """The two voices' strips differ only where the numbers are named, not in the curve."""
    import finish
    faces = finish.maths_face(60), finish.maths_face(42)
    plain, symbols = (np.asarray(finish.strip(100, data["states"], voice, faces)).astype(int) for voice in ("plain", "academic"))
    assert np.array_equal(plain[:, :640], symbols[:, :640]) and np.abs(plain - symbols)[:, 660:].max() > 50


def test_the_band_stays_in_the_picture_above_the_lettering(data, monkeypatch):
    """Every stored state passes the guard of the frame, and a camera that comes too near is refused."""
    shot.require_in_frame(data["states"])
    near = shot.view
    monkeypatch.setattr(shot, "view", lambda frame: {**near(frame), "distance": 5.0})
    with pytest.raises(shot.FilmError, match="leaves the picture"):
        shot.require_in_frame(data["states"])


def test_the_vanishing_arrow_is_seen_from_its_side(data, monkeypatch):
    """The arrow that vanishes is never foreshortened away, and a camera low in front of it is refused."""
    shot.require_width_seen(data["states"])
    monkeypatch.setattr(shot, "view", lambda frame: dict(azimuth=90.0, elevation=5.0, distance=9.0, near=0.0))
    with pytest.raises(shot.FilmError, match="points at the camera"):
        shot.require_width_seen(data["states"])


def test_the_white_arrow_shrinks_to_nothing_with_its_foot():
    """The arrow and its collar lose their thickness in step with the arrow's length, and have none when it is zero."""
    sizes = np.linspace(0, 1, 50)
    thick = np.array([shot.thickness(a) for a in sizes])
    assert thick[0] == 0 and (np.diff(thick) >= 0).all() and thick[-1] == 1
    assert 1.45 * shot.STRING * shot.thickness(0.3) < shot.STRING          # the collar is inside the string well before
