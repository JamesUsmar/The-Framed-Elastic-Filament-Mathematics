"""Tests of the film's narration: its words, its numbers and its timing. They speak nothing and render nothing."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "film"))
import narration  # noqa: E402

shot = narration.shot


def changed(tmp_path, monkeypatch, **change):
    """The narration with one part of its first shot changed."""
    held = json.loads(narration.SOURCE.read_text(encoding="utf-8"))
    held["shots"][0].update(change)
    (tmp_path / "n.json").write_text(json.dumps(held), encoding="utf-8")
    monkeypatch.setattr(narration, "SOURCE", tmp_path / "n.json")


def test_the_stored_times_are_of_the_words_as_they_stand():
    """The times were taken from these words, and each shot has room for both of its readings and its pauses."""
    times = json.loads(narration.TIMES.read_text())
    assert times["words"] == narration.fingerprint() and len(times["shots"]) == len(narration.shots())
    for row, laid in zip(times["shots"], narration.timeline(), strict=True):
        assert laid["frames"] / shot.RATE >= narration.BEFORE + max(row["readings"].values()) + narration.AFTER - 0.01


def test_an_event_comes_when_both_readings_have_reached_it():
    """Each part of each reading fits before the next event, and the longer one fills it."""
    for row in narration.timeline():
        spoken = np.array([np.diff(row["cuts"][r]) for r in narration.READINGS])
        assert np.allclose(spoken.max(axis=0), row["rooms"]) and list(row["events"].values()) == row["starts"][1:]


def test_cues_out_of_order_or_of_other_words_are_refused(tmp_path, monkeypatch):
    """A cue that comes before the one ahead of it stops the timeline, and so do cues set for other words."""
    held = json.loads(narration.CUES.read_text(encoding="utf-8"))
    monkeypatch.setattr(narration, "CUES", tmp_path / "c.json")
    first = next(iter(held["shots"][0]["cues"].values()))
    for change, says in (({"words": "0"}, "other words"), ({}, "not in the order")):
        (tmp_path / "c.json").write_text(json.dumps({**held, **change}), encoding="utf-8")
        if not change:
            first["plain"] = -1.0
            (tmp_path / "c.json").write_text(json.dumps(held), encoding="utf-8")
        with pytest.raises(shot.FilmError, match=says):
            narration.timeline()


@pytest.mark.parametrize("change, says", [({"plain": "It climbs 2.45."}, "typed"), ({"academic": ""}, "has no academic"),
                                          ({"label": "real"}, "schematic or computed")])
def test_a_typed_number_a_missing_reading_and_a_missing_label_are_refused(tmp_path, monkeypatch, change, says):
    """Each guard of the words stops when it should."""
    changed(tmp_path, monkeypatch, **change)
    with pytest.raises(shot.FilmError, match=says):
        narration.shots()


def test_both_readings_say_that_the_route_is_not_a_motion():
    """The caution that James's paper needs is spoken in both readings, and so are both ends of the barrier."""
    losing = next(one for one in narration.shots() if one["title"] == "Losing the turn")
    known = shot.website.numbers()
    assert "not a motion in time" in losing["academic"] and "not a film of something happening" in losing["plain"]
    assert all(known[end] in losing[r] for end in ("lower", "upper") for r in narration.READINGS)


def test_numbers_are_said_digit_by_digit():
    """A number is read out as it is written; one that has no way of being said is refused."""
    assert narration.aloud("between 1.64 and 2.45") == "between one point six four and two point four five"
    with pytest.raises(shot.FilmError):
        narration.aloud("122 steps")


def test_spare_time_goes_between_sentences():
    """A reading shorter than its shot is lengthened only in its long silences, by no more than is spare."""
    rate = 24000
    voice, short, long = 0.5 * np.ones(rate), np.zeros(rate // 5), np.zeros(rate * 6 // 10)
    sound = np.concatenate([voice, short, voice, long, voice])
    slower = narration.breathe(sound, rate, 0.5)
    assert len(slower) - len(sound) == rate // 2 and np.array_equal(slower[:2 * rate + len(short)], sound[:2 * rate + len(short)])
    assert narration.breathe(sound, rate, 0) is sound


def test_times_of_other_words_are_refused(tmp_path, monkeypatch):
    """A soundtrack is not laid from times that belong to other words."""
    changed(tmp_path, monkeypatch, plain="Here is a loop.")
    with pytest.raises(shot.FilmError, match="other words"):
        narration.track(tmp_path, "plain", tmp_path / "x.wav")
