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
* a figure that was drawn from files that have since changed is reported as stale (``stale``).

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


def save(fig, script: str, names: list[str], kind: str) -> None:
    """Write the figure as PNG and SVG beside its script, with the record of what it was drawn from."""
    if kind not in KINDS:
        raise FigureError(f"a figure is a schematic or a plot of computed numbers, not {kind!r}")
    path = Path(script).resolve()
    stem = path.with_suffix("")
    fig.savefig(stem.with_suffix(".png"), metadata={"Software": None})
    fig.savefig(stem.with_suffix(".svg"), metadata={"Date": None, "Creator": None})
    _steady_names(stem.with_suffix(".svg"))
    write_record(path, names, kind)


def _steady_names(svg: Path) -> None:
    """Rename the hashed names of an SVG (its clip paths, shared shapes and hatches, named by matplotlib with a letter
    and ten hexadecimal digits) ``clip1``, ``shape1``, ... in the order in which they are defined, and every reference
    to them, so that the file does not change from run to run while the picture does not."""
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
        svg.write_text(text, encoding="utf-8")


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
