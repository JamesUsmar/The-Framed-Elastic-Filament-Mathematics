"""Tests of the studio of the rendered figures; skipped where Blender's Python module is not installed."""
import io
import json
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("bpy")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "figures"))
import common  # noqa: E402
import geometry  # noqa: E402
import studio  # noqa: E402

SCRIPT = ROOT / "figures" / "fig00_test_scene.py"          # no such script: the name the test scene writes under


@pytest.fixture
def stage(monkeypatch):
    """A small, quick stage in the draft mode, and no trace of it afterwards."""
    monkeypatch.setenv("FILAMENT_RENDER", "draft")
    monkeypatch.setitem(studio.MODES, "draft", dict(width=160, samples=4, threshold=0.5))
    yield studio.Stage(str(SCRIPT), extent=1.5, aspect=2.0)
    for left in (studio.BUILD / "drafts" / "fig00_test_scene.jpg", studio.BUILD / "render" / "fig00_test_scene.png"):
        left.unlink(missing_ok=True)


@pytest.fixture
def final_stage(monkeypatch):
    """A small, quick stage in the final mode, whose script exists only for the test, and no trace of it afterwards."""
    monkeypatch.setenv("FILAMENT_RENDER", "final")
    monkeypatch.setitem(studio.MODES, "final", dict(width=160, samples=4, threshold=0.5))
    SCRIPT.write_text('"""A scene made by the tests of the studio."""\n', encoding="utf-8")
    try:
        yield studio.Stage(str(SCRIPT), extent=1.5, aspect=2.0)
    finally:
        for suffix in (".py", ".jpg", ".blend", ".json"):
            SCRIPT.with_suffix(suffix).unlink(missing_ok=True)
        (studio.BUILD / "render" / "fig00_test_scene.png").unlink(missing_ok=True)


def test_colours():
    """sRGB white and black are linear white and black, mid grey is darker in linear light, and a ramp runs between its ends."""
    assert studio.linear("#ffffff") == (1.0, 1.0, 1.0, 1.0) and studio.linear("#000000") == (0.0, 0.0, 0.0, 1.0)
    assert 0.2 < studio.linear("#808080")[0] < 0.23
    ends = studio.ramp([0.0, 1.0], "#000000", "#ffffff")
    assert np.allclose(ends, [[0, 0, 0, 1], [1, 1, 1, 1]])


def test_a_solid_of_revolution_is_closed():
    """A lathed ball is a closed surface: its points, edges and faces satisfy V - E + F = 2."""
    verts, faces = studio._lathe([(np.sin(t), -np.cos(t)) for t in np.linspace(0, np.pi, 9)], 12)
    edges = {tuple(sorted((face[i], face[(i + 1) % len(face)]))) for face in faces for i in range(len(face))}
    assert len(verts) - len(edges) + len(faces) == 2


def test_unknown_mode_is_refused(monkeypatch):
    """A render mode other than final or draft stops the script."""
    monkeypatch.setenv("FILAMENT_RENDER", "quick")
    with pytest.raises(common.FigureError):
        studio.mode()


def test_a_draft_writes_only_a_draft(stage):
    """In the draft mode a scene is photographed into build/drafts/ and nothing is written beside the script."""
    ring = geometry.circle(1.0, 64) + np.array([0.0, 0.0, 0.4])
    stage.tube(ring, 0.05, stage.enamel(common.BLUE))
    stage.arrows(ring[::8], 0.3 * geometry.normal_field(ring, 1.0, geometry.angles(64))[::8], stage.enamel(common.ORANGE),
                 0.02)
    stage.camera(azimuth=-20, elevation=30, fit=ring)
    stage.label("a ring", ring[0], offset=(0, 6))
    picture = stage.finish([], "schematic")
    assert picture == studio.BUILD / "drafts" / "fig00_test_scene.jpg" and picture.stat().st_size > 1000
    assert not any(SCRIPT.with_suffix(suffix).exists() for suffix in (".jpg", ".blend", ".json"))
    x, y = stage.project(ring.mean(0))
    assert 0.3 < x < 0.7 and 0.3 < y < 0.7


def test_a_final_picture_keeps_its_scene_and_its_record(final_stage):
    """In the final mode the picture, the Blender file and the record are written beside the script; the record names
    what the picture was made from, and the Blender file holds no path of the machine that made it."""
    import zstandard

    ring = geometry.circle(1.0, 64) + np.array([0.0, 0.0, 0.4])
    final_stage.tube(ring, 0.05, final_stage.enamel(common.BLUE))
    final_stage.camera(azimuth=-20, elevation=30, fit=ring)
    final_stage.label("a ring", ring[0], offset=(0, 6))
    picture = final_stage.finish([], "schematic")
    assert picture == SCRIPT.with_suffix(".jpg") and picture.stat().st_size > 1000
    record = json.loads(SCRIPT.with_suffix(".json").read_text(encoding="utf-8"))
    assert record["kind"] == "schematic" and record["render"]["width"] == 160
    assert {"figures/fig00_test_scene.py", "figures/common.py", "figures/studio.py", "figures/geometry.py",
            "params/model.json"} == set(record["inputs"])
    assert record["labels"] == [{"text": "a ring", "x": record["labels"][0]["x"], "y": record["labels"][0]["y"]}]
    packed = SCRIPT.with_suffix(".blend").read_bytes()
    scene = zstandard.ZstdDecompressor().stream_reader(io.BytesIO(packed), read_across_frames=True).read()
    assert scene.startswith(b"BLENDER") and b"//fig00_test_scene" in scene
    assert str(ROOT).encode() not in scene and str(ROOT.parent).encode() not in scene


def test_the_words_of_labels_must_fit(stage):
    """A label whose words run off the picture stops the script, and so do two labels whose words overlap; labels set
    apart inside the picture pass."""
    stage.sphere((0, 0, 0.3), 0.3, stage.metal())
    stage.camera(azimuth=0, elevation=20, distance=8.0)
    stage.label("words that are far too long to fit beside the edge of a picture", (0.97, 0.5), ha="left")
    with pytest.raises(common.FigureError, match="run off the picture"):
        stage.finish([], "schematic")
    stage.labels.clear()
    stage.label("one", (0.5, 0.5))
    stage.label("two", (0.5, 0.5), offset=(1, 0))
    with pytest.raises(common.FigureError, match="overlap"):
        stage.finish([], "schematic")
    stage.labels.clear()
    stage.label("one", (0.3, 0.5))
    stage.label("two", (0.7, 0.5))
    assert stage.finish([], "schematic").exists()


def test_guards_stop_a_bad_scene(stage):
    """No camera, a curve and a mesh that are not finite, an unknown material, no arrow, a kind that is not allowed and a
    label off the picture."""
    with pytest.raises(common.FigureError):
        stage.finish([], "schematic")
    with pytest.raises(geometry.GeometryError):
        stage.tube(np.full((64, 3), np.inf), 0.05, stage.enamel(common.BLUE))
    with pytest.raises(common.FigureError):
        stage.sphere((np.inf, 0.0, 0.0), 0.3, stage.metal())
    with pytest.raises(common.FigureError):
        stage.material("velvet")
    with pytest.raises(common.FigureError):
        stage.arrows(np.zeros((2, 3)), np.zeros((2, 3)), stage.enamel(common.ORANGE), 0.02)
    stage.sphere((0, 0, 0.3), 0.3, stage.metal())
    stage.camera(azimuth=0, elevation=20, distance=8.0)
    with pytest.raises(common.FigureError):
        stage.finish([], "a photograph")
    stage.label("far away", (40.0, 0.0, 0.0))
    with pytest.raises(common.FigureError):
        stage.finish([], "schematic")
