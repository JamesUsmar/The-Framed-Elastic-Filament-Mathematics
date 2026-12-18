"""What every figure of the paper has in common: its lettering and sizes, and the guards on what it may read.

What it is for: each figure is drawn by its own script, ``figures/figNN_topic.py``, which runs on its own. This module
holds what those scripts share, so that each of them is about its picture. It draws nothing.

What it reads: ``results/MANIFEST.json`` and the result files a figure asks for (through ``filament.results.load``),
and ``params/`` through ``filament.params``. What it writes: through ``save``, ``figNN_topic.png`` for the PDF and
the LaTeX, ``figNN_topic.svg`` for web pages, and ``figNN_topic.json``, the record of what the figure was drawn from,
beside its script. A figure that is rendered as a three-dimensional model is written by ``figures/studio.py``
instead, as ``figNN_topic.jpg`` with its Blender file, and its record is written here by ``write_record``.

Guards (each stops the script with a ``FigureError`` and writes nothing):

* the lettering is Nimbus Sans, the face in which the PDF sets Helvetica, and a machine without it does not get a
  figure in another face (``lettering``);
* a result file must be the one ``results/MANIFEST.json`` records, byte for byte, and the manifest must match
  ``params/``, so that a figure cannot be drawn from a result edited by hand or left behind by a change of a
  parameter, and a figure that asks for a result file that does not exist stops (``result``);
* a figure that was drawn from files that have since changed is reported as stale (``stale``);
* the words of a drawn figure stand in clear space: none lies on a line, a curve, a marker, an arrow or a line of
  a contour, and no two overlap, so that every word reads without an outline behind it; a pale flat fill, such as
  a shaded band, may lie under words (``require_clear_words``, which ``save`` calls).

The SVG that ``save`` writes is the same on every run: matplotlib names each clip path and each shared shape by a
hash that is not always the same from one run to the next, so the names are replaced by numbers in the order in which
they are defined (``_steady_names``).

How it is used: a figure's script calls ``style()`` first, draws with matplotlib, and ends with ``save``; the script
of a rendered figure opens a ``Stage`` of ``figures/studio.py`` and ends with its ``finish``.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
from matplotlib import font_manager  # noqa: E402

from filament import params, results  # noqa: E402
from filament.paths import GuardError, PARAMS, RESULTS, read_json, rel, sha256_file, write_json  # noqa: E402

FIGURES = ROOT / "figures"
LETTERING = "Nimbus Sans"
TEXT_WIDTH_IN = 16.6 / 2.54               # the paper's measure: A4 less margins of 2.2 cm on each side
BASE_PT, SMALL_PT = 10.0, 9.0
DPI = 400
BLUE, ORANGE = "#2a78d6", "#eb6834"
INK, GREY, PALE = "#1a1a19", "#6b6b6b", "#dfe7f2"
KINDS = ("schematic", "plot of computed numbers")
CLEAR_PT = 1.5                            # the clear space kept round the words of a drawn figure, in points


class FigureError(RuntimeError):
    """A guard of a figure's script has stopped it: something it relies on is missing, changed or not allowed."""


def lettering() -> str:
    """The file of the lettering's regular face. Stops if the machine does not have Nimbus Sans."""
    wanted = font_manager.FontProperties(family=LETTERING)
    try:
        return font_manager.findfont(wanted, fallback_to_default=False)
    except ValueError:
        for path in font_manager.findSystemFonts():
            if "nimbussans" in Path(path).name.lower() and Path(path).suffix.lower() in (".otf", ".ttf"):
                font_manager.fontManager.addfont(path)
    try:
        return font_manager.findfont(wanted, fallback_to_default=False)
    except ValueError as error:
        raise FigureError(f"the lettering of the figures is {LETTERING}, which this machine does not have (on Ubuntu, "
                          "the package fonts-urw-base35)") from error


def style() -> None:
    """Set matplotlib for the paper's figures: the lettering, two sizes of type, plain open axes and fixed output."""
    lettering()
    matplotlib.rcParams.update({
        "font.family": LETTERING, "font.size": BASE_PT,
        "axes.titlesize": BASE_PT, "axes.labelsize": BASE_PT, "legend.fontsize": SMALL_PT,
        "xtick.labelsize": SMALL_PT, "ytick.labelsize": SMALL_PT,
        "mathtext.fontset": "cm",
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8,
        "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK,
        "legend.frameon": False, "lines.linewidth": 1.6, "savefig.dpi": DPI,
        "svg.fonttype": "path", "svg.hashsalt": "abelian-higgs-framed-filament",
    })


def result(name: str) -> dict[str, Any]:
    """A result file, after checking it against ``results/MANIFEST.json``. Stops if it does not exist or does not match."""
    if not (RESULTS / name).is_file():
        raise FigureError(f"there is no result file results/{name}")
    try:
        return results.load(name)
    except GuardError as error:
        raise FigureError(str(error)) from error


def model() -> dict[str, Any]:
    """The declared parameter record."""
    try:
        return params.model()
    except GuardError as error:
        raise FigureError(str(error)) from error


def _inputs(script: Path, names: list[str], extra: tuple | list = ()) -> dict[str, str]:
    """The SHA-256 of a figure's script, of ``figures/common.py``, of ``params/model.json``, of any further file named
    and of each result read."""
    files = [script, FIGURES / "common.py", PARAMS / "model.json"] + list(extra) + [RESULTS / n for n in names]
    return {rel(f): sha256_file(f) for f in files}


def write_record(script: str | Path, names: list[str], kind: str, extra: tuple | list = (),
                 more: dict[str, Any] | None = None) -> None:
    """Write ``figNN_topic.json``, the record of what a figure was made from, beside its script.

    ``extra`` names further files the figure depends on, whose hashes join those of the record, and ``more`` adds
    entries that describe the picture. Stops unless the figure is a schematic or a plot of computed numbers.
    """
    if kind not in KINDS:
        raise FigureError(f"a figure is a schematic or a plot of computed numbers, not {kind!r}")
    path = Path(script).resolve()
    record = {"figure": path.stem, "kind": kind, "inputs": _inputs(path, names, extra)}
    record.update(more or {})
    write_json(path.with_suffix(".json"), record)


def _draw_edge(patch, renderer) -> None:
    """Draw the edge of a patch, if it has one that shows, without its fill: the part of a patch that is ink."""
    edge, width = patch.get_edgecolor(), patch.get_linewidth()
    if width <= 0 or edge[3] <= 0:
        return
    gc = renderer.new_gc()
    gc.set_foreground(edge, isRGBA=True)
    gc.set_linewidth(width)
    if patch.get_clip_on() and patch.clipbox is not None:
        gc.set_clip_rectangle(patch.clipbox)
    renderer.draw_path(gc, patch.get_path(), patch.get_transform(), None)
    gc.restore()


def _ink(fig) -> np.ndarray:
    """Where the drawing of a figure has ink of its own: its lines, curves, markers, arrows and lines of contours.

    Each such artist of each axes is drawn alone on a blank canvas of the figure's size. Flat fills (a shaded band,
    the colours between contours, an image) are left out, and so are the axes' spines and ticks, the handles of a
    legend and the leader of a labelled arrow, which joins its words to what they name. Returns an array of booleans,
    true where there is ink, with row 0 at the top of the figure.
    """
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.collections import PolyCollection, QuadMesh
    from matplotlib.contour import ContourSet
    from matplotlib.text import Annotation

    width, height = (int(round(size)) for size in fig.bbox.size)
    renderer = RendererAgg(width, height, fig.dpi)
    for ax in fig.axes:
        if not ax.get_visible():
            continue
        for line in ax.lines:
            if line.get_visible():
                line.draw(renderer)
        for collection in ax.collections:
            if not collection.get_visible():
                continue
            if isinstance(collection, ContourSet):
                if not collection.filled:
                    collection.draw(renderer)
            elif not isinstance(collection, (PolyCollection, QuadMesh)):
                collection.draw(renderer)
        for patch in ax.patches:
            if patch.get_visible():
                _draw_edge(patch, renderer)
        for note in ax.texts:
            arrow = getattr(note, "arrow_patch", None)
            if (isinstance(note, Annotation) and arrow is not None and note.get_visible()
                    and not note.get_text().strip()):
                arrow.draw(renderer)
    return np.asarray(renderer.buffer_rgba())[..., 3] > 24


def _words(fig) -> list:
    """The words in a figure's drawing: the text and annotations of every axes, the entries of every legend and the
    figure's own text. The labels of the axes and of their ticks, which matplotlib sets outside the drawing, are not
    among them."""
    from matplotlib.text import Text

    found = list(fig.texts)
    legends = list(fig.legends)
    for ax in fig.axes:
        found += ax.texts
        if ax.get_legend() is not None:
            legends.append(ax.get_legend())
    for legend in legends:
        if legend.get_visible():
            found += legend.get_texts()
    return [words for words in found
            if isinstance(words, Text) and words.get_visible() and words.get_text().strip()]


def require_clear_words(fig, margin: float = CLEAR_PT) -> None:
    """Stop unless the words of a drawn figure stand clear of its drawing and of one another.

    The box of each piece of words (``_words``), grown by ``margin`` points all round, must hold none of the ink of
    the drawing (``_ink``), so that the words read without an outline behind them; a pale flat fill may lie under
    them. For the test of overlap between two pieces of words each box is drawn in by a tenth of its height, as the
    studio does for the lettering of a rendered figure.
    """
    from matplotlib.text import Text

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    ink = _ink(fig)
    height, width = ink.shape
    grow = margin * fig.dpi / 72.0
    boxes = []
    for words in _words(fig):
        box = Text.get_window_extent(words, renderer)
        left, right = max(0, int(np.floor(box.x0 - grow))), min(width, int(np.ceil(box.x1 + grow)))
        top, bottom = max(0, int(np.floor(height - box.y1 - grow))), min(height, int(np.ceil(height - box.y0 + grow)))
        if left < right and top < bottom and ink[top:bottom, left:right].any():
            raise FigureError(f"the words {words.get_text()!r} lie on the drawing: move them into clear space, "
                              "with a thin leader to what they name")
        inset = 0.1 * box.height
        boxes.append((words.get_text(), box.x0 + inset, box.x1 - inset, box.y0 + inset, box.y1 - inset))
    for i, (one, ax0, ax1, ay0, ay1) in enumerate(boxes):
        for other, bx0, bx1, by0, by1 in boxes[i + 1:]:
            if ax0 < bx1 and bx0 < ax1 and ay0 < by1 and by0 < ay1:
                raise FigureError(f"the words {one!r} and {other!r} overlap")


def save(fig, script: str, names: list[str], kind: str) -> None:
    """Write the figure as PNG and SVG beside its script, with the record of what it was drawn from.

    Stops, and writes nothing, unless the figure is a schematic or a plot of computed numbers and its words stand
    clear of its drawing (``require_clear_words``).
    """
    if kind not in KINDS:
        raise FigureError(f"a figure is a schematic or a plot of computed numbers, not {kind!r}")
    require_clear_words(fig)
    path = Path(script).resolve()
    stem = path.with_suffix("")
    fig.savefig(stem.with_suffix(".png"), metadata={"Software": None})
    fig.savefig(stem.with_suffix(".svg"), metadata={"Date": None, "Creator": None})
    _steady_names(stem.with_suffix(".svg"))
    write_record(path, names, kind)


def _steady_names(svg: Path) -> None:
    """Rename the hashed names of an SVG (its clip paths, shared shapes and hatches, named by matplotlib with a letter
    and ten hexadecimal digits) ``clip1``, ``shape1``, ... in the order in which they are defined, and every reference
    to them, and end its lines with a line feed alone on every system, so that the file does not change from run to
    run, or from one system to another, while the picture does not."""
    text = svg.read_text(encoding="utf-8")
    kinds = {"p": "clip", "m": "shape", "h": "hatch"}
    names: dict[str, str] = {}
    for found in re.findall(r'\bid="([a-z][0-9a-f]{10})"', text):
        if found not in names:
            kind = kinds.get(found[0], "name")
            names[found] = f"{kind}{sum(v.startswith(kind) for v in names.values()) + 1}"
    if names:
        pattern = re.compile(r'(?<=\bid=")[a-z][0-9a-f]{10}(?=")|(?<=url\(#)[a-z][0-9a-f]{10}(?=\))'
                             r'|(?<=href="#)[a-z][0-9a-f]{10}(?=")')
        text = pattern.sub(lambda m: names.get(m.group(0), m.group(0)), text)
    svg.write_bytes(text.encode("utf-8"))                               # read_text has made every line end a line feed


def picture(script: Path) -> Path | None:
    """The picture a figure's script has written for the PDF: its PNG, or its JPEG if the figure is rendered."""
    for suffix in (".png", ".jpg"):
        if Path(script).with_suffix(suffix).exists():
            return Path(script).with_suffix(suffix)
    return None


def stale(script: Path) -> list[str]:
    """The inputs of a figure that have changed since it was drawn; empty when it is up to date."""
    record = Path(script).with_suffix(".json")
    if not record.exists() or picture(script) is None:
        return [f"{rel(Path(script))} has not been run"]
    drawn = read_json(record)["inputs"]
    return [f for f, digest in drawn.items() if not (ROOT / f).exists() or sha256_file(ROOT / f) != digest]
