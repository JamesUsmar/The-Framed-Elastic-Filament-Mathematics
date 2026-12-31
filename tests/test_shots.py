"""Tests of the film's ten shots: their events, their numbers and their guards. They need Blender's module and render nothing."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("bpy")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "film"))
import letter  # noqa: E402
import render  # noqa: E402
import shots  # noqa: E402

NUMBERS = range(1, len(shots.SHOTS) + 1)


@pytest.mark.parametrize("number", NUMBERS)
def test_every_shot_passes_its_guards(number):
    """Each shot is made of finite meshes, inside its time, and stays in the picture above the lettering."""
    one = shots.shot(number)
    assert one.frames == shots.narration.timeline()[number - 1]["frames"] and one.title == shots.narration.shots()[number - 1]["title"]


def test_a_part_that_leaves_the_picture_or_the_time_is_refused():
    """The guards of the frame, of the time and of the mesh fail when they should."""
    good = shots.shot(10)

    def with_part(**change):
        """The last shot with one part of its own."""
        part = shots.Part("Odd", [(0, 1, 2)], shots.BLUE, {0: np.zeros((3, 3))})
        for name, value in change.items():
            setattr(part, name, value)
        return shots.Shot(10, "Odd", good.frames, {}, [part], good.look)
    shots.require_good(with_part())
    for change, says in (({"keys": {0: np.full((3, 3), 30.0)}}, "leaves the picture"), ({"keys": {0: np.full((3, 3), np.nan)}}, "finite"),
                         ({"alpha": {good.frames + 9: 1.0}}, "outside the shot")):
        with pytest.raises(shots.FilmError, match=says):
            shots.require_good(with_part(**change))


def test_a_picture_under_the_last_words_is_refused():
    """The ring of the last shot has gone to the left before the title comes; one that stays is refused."""
    one = shots.shot(10)
    with pytest.raises(shots.FilmError, match="under the words"):
        shots.clear_of_words(one.parts, lambda f: one.look(0), one.shown, one.frames)


def test_the_turn_is_shared_and_never_lost_while_the_band_is_bent():
    """In the first shot twisting and crossing add to one at every frame, and most of the turn ends up as crossing."""
    one = shots.shot(1)
    seen = [one.shown(f) for f in range(0, one.frames + 1, 5)]
    assert all(now["writhe"] + now["twist"] == pytest.approx(1) for now in seen)
    assert seen[0]["writhe"] == pytest.approx(0, abs=1e-3) and seen[-1]["writhe"] > 0.7


def test_free_moves_cost_nothing_and_bends_cost_as_computed():
    """The ring with one turn keeps its score until it is bent, and then gains; the ring with two turns only loses."""
    ring, two = shots.shot(6), shots.shot(7)
    before = [ring.shown(f)["change"] for f in range(0, ring.events["bent"])]
    after = [ring.shown(f)["change"] for f in range(ring.events["bent"], ring.frames + 1)]
    assert max(map(abs, before)) == 0 and min(after) >= 0 and max(after) > 0.05
    bent = [two.shown(f)["change"] for f in range(two.extra["cut"])]
    assert max(bent) <= 0 and min(bent) < -0.004


def test_a_free_move_keeps_the_shape():
    """Sliding, tilting and turning the arrows leave every arrow at right angles to the string and as long as it was."""
    ring = shots.shot(6)
    string = next(p for p in ring.parts if p.name == "Ring band")
    n = len(string.keys[0]) // 2
    for f in (f for f in string.keys if f <= ring.events["bent"]):
        points, arrows = string.keys[f][:n], string.keys[f][n:] - string.keys[f][:n]
        assert np.linalg.norm(arrows, axis=1) == pytest.approx(np.linalg.norm(string.keys[0][n:] - string.keys[0][:n], axis=1), abs=1e-9)
        along = np.roll(points, -1, axis=0) - np.roll(points, 1, axis=0)
        assert np.abs((along * arrows).sum(1)).max() < 1e-4


def test_the_search_only_goes_down_and_keeps_its_two_turns():
    """In the seventh shot the energy never rises, and crossing and twisting add to two."""
    one = shots.shot(7)
    seen = [one.shown(f) for f in range(one.extra["cut"], one.frames + 1)]
    assert (np.diff([now["energy"] for now in seen]) <= 1e-9).all() and all(now["writhe"] + now["twist"] == pytest.approx(2) for now in seen)


def test_the_band_closes_once_after_the_top_while_the_words_say_so():
    """In the eighth shot the turn goes on one frame, after the greatest energy, and within the sentence that says so."""
    one = shots.shot(8)
    seen = [one.shown(f) for f in range(one.frames + 1)]
    closed = one.extra["closed"]
    assert [f for f, now in enumerate(seen) if now["turns"] is None] == [closed] and seen[closed]["least"] == 0
    assert all(now["turns"] == (1 if f < closed else 0) for f, now in enumerate(seen) if f != closed)
    assert abs(int(np.argmax([now["energy"] for now in seen])) - one.extra["top"]) <= 1 and one.extra["top"] < closed
    assert one.events["gone"] < closed < one.events["order"]


def test_the_flat_ring_mirrors_no_light():
    """The camera looks down at the ring without a turn from between the angles at which it mirrors a light."""
    one = shots.shot(9)
    assert all(46 <= one.look(f).elevation <= 56 for f in range(one.extra["cut"], one.frames + 1))


def test_the_knot_touches_itself_and_no_more():
    """The outline that is pressed flat stops where two strands touch."""
    assert shots.shot(5).extra["touch"] == pytest.approx(2 * 1.06 * 0.075, abs=1e-3)


def test_no_outline_lies_in_the_surface_of_the_knot():
    """Two surfaces in one place show through each other in patches: an outline is seen beside the knot, round it, or without it."""
    one = shots.shot(5)
    knot, *outlines = one.parts
    rings = lambda part, f: shots.corners(part, f).reshape(-1, shots.SIDES, 3)      # noqa: E731
    for part in outlines:
        for f in range(min(part.keys), max(part.keys)):
            if min(shots.opacity(part, f), shots.opacity(knot, f)) > 0.05:
                moved = np.linalg.norm(rings(part, f).mean(1) - rings(knot, f).mean(1), axis=1)
                assert moved.max() < 0.05 * 0.075 or np.median(moved) > 0.15, (part.name, f)      # inside the outline, or clear of it


@pytest.mark.parametrize("number", NUMBERS)
def test_every_strip_fits_and_says_what_the_picture_is(number):
    """Each shot's strip can be drawn under both readings through its whole length, and names a schematic or a computation."""
    one = shots.shot(number)
    for f in range(1, one.frames + 1, 60):
        for reading in shots.narration.READINGS:
            assert letter.strip(one, f, reading).size == (letter.W, letter.STRIP)
        assert letter.tag(shots.narration.shots()[number - 1]["label"], one, f) in ("Schematic.", "Computed.")


@pytest.mark.parametrize("number", (7, 9))
def test_the_camera_changes_in_the_dark(number):
    """The last picture before a change of camera and the first after it are black, and the light is whole again soon."""
    one = shots.shot(number)
    cut = one.extra["cut"]
    assert letter.light(one, cut - 1) == letter.light(one, cut) == 0 and letter.light(one, cut - 12) == letter.light(one, cut + 12) == 1


def test_the_lettering_guards_fail_when_they_should(tmp_path):
    """Words and equations too long for their room, bad LaTeX and missing frames are refused."""
    with pytest.raises(shots.FilmError, match="do not fit"):
        letter.Strip().words(60, 60, "far too many words " * 9)
    with pytest.raises(shots.FilmError, match="too long"):
        letter.equation("a+b+c+d+e+f+g+h+i+j+k+l+m+n", 100)
    with pytest.raises(shots.FilmError, match="cannot set"):
        letter.equation("\\nosuchcommand", 400)
    with pytest.raises(shots.FilmError, match="has no frame"):
        letter.picture(shots.shot(1), 1, tmp_path)


def test_frames_travel_as_clips_and_come_back_under_their_numbers(tmp_path, monkeypatch):
    """Packed frames come back with their numbers and nearly their colours; a missing frame stops the packing."""
    from PIL import Image
    monkeypatch.setattr(letter, "due", lambda folder: {1: [1, 3, 5]})
    (tmp_path / "in" / "shot01").mkdir(parents=True)
    (tmp_path / "in" / "made_from.json").write_text("{}")
    for f in (1, 3):
        Image.new("RGB", (64, 36), (40 * f, 40 * f, 40 * f)).save(tmp_path / "in" / "shot01" / f"{f:04d}.png")
    with pytest.raises(shots.FilmError, match="lacks 1 frames"):
        letter.pack(tmp_path / "in", tmp_path / "clips")
    Image.new("RGB", (64, 36), (200, 200, 200)).save(tmp_path / "in" / "shot01" / "0005.png")
    letter.pack(tmp_path / "in", tmp_path / "clips")
    with pytest.raises(shots.FilmError, match="holds no clip"):
        letter.unpack(tmp_path / "in", tmp_path / "none")
    letter.unpack(tmp_path / "clips", tmp_path / "out")
    assert [np.asarray(Image.open(p)).mean() for p in sorted((tmp_path / "out" / "shot01").glob("*.png"))] == pytest.approx([40, 120, 200], abs=3)


def test_frames_of_other_scenes_are_not_mixed(tmp_path):
    """A folder of frames made from other files, or at another quality, is refused before anything is rendered."""
    (tmp_path / "made_from.json").write_text(json.dumps({"quality": "rough", "files": {}}))
    with pytest.raises(shots.FilmError, match="use a new folder"):
        render.frames(tmp_path, "rough", [1])


def test_the_stored_scenes_are_the_shots_as_they_stand():
    """The Blender files were built from the files as they are now, all ten of them."""
    for number in NUMBERS:
        record = json.loads((render.SCENES / f"shot{number:02d}.json").read_text())
        assert record["made_from"] == render.made_from() and (render.SCENES / f"shot{number:02d}.blend").exists()
