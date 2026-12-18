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
from matplotlib.transforms import Bbox  # noqa: E402

SCRIPT = ROOT / "figures" / "fig00_test_scene.py"          # no such script: the name the test scene writes under


@pytest.fixture
def stage(monkeypatch):
    """A small, quick stage in the draft mode, and no trace of it afterwards."""
    monkeypatch.setenv("FILAMENT_RENDER", "draft")
    monkeypatch.delenv("FILAMENT_DEVICE", raising=False)
    monkeypatch.setitem(studio.MODES, "draft", dict(width=160, samples=4, threshold=0.5))
    yield studio.Stage(str(SCRIPT), extent=1.5, aspect=2.0)
    for left in (studio.BUILD / "drafts" / "fig00_test_scene.jpg", *(studio.BUILD / "render").glob("fig00_test_scene*.png")):
        left.unlink(missing_ok=True)


@pytest.fixture
def final_stage(monkeypatch):
    """A small, quick stage in the final mode, whose script exists only for the test, and no trace of it afterwards."""
    monkeypatch.setenv("FILAMENT_RENDER", "final")
    monkeypatch.delenv("FILAMENT_DEVICE", raising=False)
    monkeypatch.setitem(studio.MODES, "final", dict(width=160, samples=4, threshold=0.5))
    SCRIPT.write_text('"""A scene made by the tests of the studio."""\n', encoding="utf-8")
    try:
        yield studio.Stage(str(SCRIPT), extent=1.5, aspect=2.0)
    finally:
        for suffix in (".py", ".jpg", ".blend", ".json"):
            SCRIPT.with_suffix(suffix).unlink(missing_ok=True)
        for left in (studio.BUILD / "render").glob("fig00_test_scene*.png"):
            left.unlink(missing_ok=True)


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
    stage.label("a ring", ring.mean(0), offset=(0, 18), leader=True)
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
    final_stage.label("a ring", ring.mean(0), offset=(0, 18), leader=True)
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


def test_a_blender_file_that_keeps_a_path_stops_the_figure(final_stage, monkeypatch):
    """Without the paths forgotten, the Blender file keeps the folder where the picture was rendered: the figure stops,
    the Blender file is deleted and no record is written."""
    monkeypatch.setattr(studio.Stage, "_forget_paths", lambda self, name: None)
    ring = geometry.circle(1.0, 64) + np.array([0.0, 0.0, 0.4])
    final_stage.tube(ring, 0.05, final_stage.enamel(common.BLUE))
    final_stage.camera(azimuth=-20, elevation=30, fit=ring)
    with pytest.raises(common.FigureError, match="keeps a path of this machine"):
        final_stage.finish([], "schematic")
    assert not SCRIPT.with_suffix(".blend").exists() and not SCRIPT.with_suffix(".json").exists()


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


def settings_of(stage) -> list:
    """Every setting that the mask of the models changes, as it stands."""
    scene = stage.scene
    return [scene.render.film_transparent, scene.render.filepath, scene.render.image_settings.color_mode,
            scene.cycles.samples, scene.cycles.use_adaptive_sampling, scene.cycles.use_denoising,
            stage._camera.data.dof.use_dof, studio.bpy.context.view_layer.material_override,
            len(studio.bpy.data.materials), [made.hide_render for made in scene.objects]]


def test_words_may_not_lie_over_a_model(stage):
    """Words over a model stop the script, whether a label's or an overlay's; words on bare backdrop pass, and so do
    words on a model that their label names. The mask puts back every setting it changes, also when it stops."""
    stage.sphere((0, 0, 0.6), 0.6, stage.ghost(), name="Ball")
    stage.camera(azimuth=0, elevation=20, target=(0, 0, 0.6), distance=8.0)
    before = settings_of(stage)
    stage.label("on it", (0.5, 0.5))
    with pytest.raises(common.FigureError, match="'on it' lie over a model"):
        stage.finish([], "schematic")
    draft = studio.BUILD / "drafts" / "fig00_test_scene.jpg"
    assert not draft.exists() and settings_of(stage)[2:] == before[2:]
    stage.labels.clear()
    stage.label("on it", (0.5, 0.5), over=("Ball",))
    stage.label("beside", (0.15, 0.9))
    assert stage.finish([], "schematic").exists()
    stage.overlay(lambda ax, project: ax.text(0.5, 0.45, "drawn on", ha="center"))
    stage.labels.clear()
    with pytest.raises(common.FigureError, match="'drawn on' lie over a model"):
        stage.finish([], "schematic")


def test_no_line_drawn_over_the_picture_may_cross_words(stage):
    """A leader that crosses the words of another label stops the script, and so does a line that an overlay draws
    through words; the same words moved clear of the line pass. The picture is made wide enough for a leader of 0.6
    points to show."""
    stage.scene.render.resolution_x, stage.scene.render.resolution_y = 480, 240
    stage.sphere((0, 0, 0.6), 0.6, stage.metal(), name="Ball")
    stage.camera(azimuth=0, elevation=20, target=(0, 0, 0.6), distance=8.0)
    stage.label("a ball", (0, 0, 0.6), offset=(-200, 0), leader=True)
    stage.label("crossed", (0.22, 0.5))
    with pytest.raises(common.FigureError, match="'crossed' lie on the drawing"):
        stage.finish([], "schematic")
    stage.labels[1]["at"] = [0.22, 0.8]
    assert stage.finish([], "schematic").exists()
    stage.overlay(lambda ax, project: ax.plot([0.12, 0.32], [0.8, 0.8], color=common.INK, lw=0.6))
    with pytest.raises(common.FigureError, match="'crossed' lie on the drawing"):
        stage.finish([], "schematic")
    stage.overlays.clear()
    stage.overlay(lambda ax, project: ax.plot([0.12, 0.32], [0.65, 0.65], color=common.INK, lw=0.6))
    assert stage.finish([], "schematic").exists()


def test_a_failed_mask_puts_the_settings_back(stage, monkeypatch, tmp_path):
    """If the render of the mask fails, every setting it changed is still put back."""
    stage.sphere((0, 0, 0.6), 0.6, stage.metal())
    stage.camera(azimuth=0, elevation=20, distance=8.0)
    before = settings_of(stage)
    stage.scene.camera = None
    with pytest.raises(RuntimeError):
        stage._mask(tmp_path / "mask.png")
    stage.scene.camera = stage._camera
    monkeypatch.setattr(studio.plt, "imread", lambda path: (_ for _ in ()).throw(OSError("no picture")))
    with pytest.raises(OSError):
        stage._mask(tmp_path / "mask.png")
    assert settings_of(stage) == before


def test_a_leader_is_white_only_over_something_dark(stage):
    """A leader is in its label's colour on a light ground and white across a dark one, from edge to edge to half a
    point, through a highlight, and never white for a fleck."""
    fig, ax = studio.plt.subplots()
    box = Bbox.from_extents(0, 45, 10, 55)
    picture = np.ones((100, 400, 3))
    picture[:, 200:300] = 0.0                                  # something dark, a hundred points across
    picture[:, 250] = 1.0                                      # a highlight in it, half a point wide
    picture[:, 100:102] = 0.0                                  # a fleck
    studio.Stage._leader(ax, picture, box, (399.0, 50.0), "#1a1a19", 1.0)
    colours = [tuple(np.round(c[:3], 2)) for c in ax.collections[0].get_colors()]
    white = ax.collections[0].get_segments()[1][:, 0] * 400   # the white stretch, in pixels across the picture
    studio.plt.close(fig)
    assert colours == [(0.1, 0.1, 0.1), (1.0, 1.0, 1.0), (0.1, 0.1, 0.1)]
    assert abs(white.min() - 200) <= 0.5 and abs(white.max() - 300) <= 0.5


def test_the_device_is_the_processor_unless_a_card_is_asked_for(stage, monkeypatch):
    """The processor renders by default, an unknown device is refused, and so is a card that is not there."""
    assert stage.device == "CPU" and stage.scene.cycles.device == "CPU"
    monkeypatch.setenv("FILAMENT_DEVICE", "ABACUS")
    with pytest.raises(common.FigureError, match="FILAMENT_DEVICE"):
        studio.device()
    monkeypatch.setattr(studio, "CARDS", ())
    with pytest.raises(common.FigureError, match="no graphics card"):
        studio.use_card()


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
