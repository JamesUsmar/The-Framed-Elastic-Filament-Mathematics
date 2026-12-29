"""The website's shapes and numbers, computed from the paper's results, and the assembled site.

What it is for: the explainer site under ``site/``. It writes ``build/site/``: the page with its numbers placed, its
scripts and style, and ``data.json``, the shapes that the page draws. How it is run: ``python -m filament.website``.

What it reads: ``results/circle.json`` (the circles of Table 1), ``results/barrier.json`` (the saddle and the path of
Figure 13), ``results/buckled_shape.json`` (the loop of Figure 12), ``results/static_barrier.json`` (the two bounds of
Theorem 4.4), ``params/model.json`` and the sources in ``site/``.

The mathematics. The page writes its equations in LaTeX, between ``\\[`` and ``\\]`` or ``\\(`` and ``\\)``, and
``maths`` turns each into MathML, which browsers draw themselves, so that no script is loaded for them.

The route. The results hold the numbers of the unwinding path at 122 steps, but the whole field at only six. The
path is therefore run again by ``barrier.descent``, from the saddle that the results hold, and every number it gives
is compared with the recorded one before a shape is used.

Guards. The build stops with a ``GuardError``, and writes nothing, if a number of the route differs from the recorded
one, if the four terms of the energy do not add up to it, if an equation cannot be read, if a turn is lost anywhere but where the field vanishes, if a token of the page names no number, or if the page
types a decimal number instead of a token.
"""
from __future__ import annotations

import html
import json
import re
import shutil
from pathlib import Path

import numpy as np
from latex2mathml.converter import convert

from . import barrier, framed_polygon, params
from .circle import Coefficients
from .paths import GuardError, ROOT
from .values import fmt

SITE, OUT = ROOT / "site", ROOT / "build" / "site"
FILES = ["site.css", "band.js", "story.js", "vendor/three.bundle.js", "vendor/LICENSE-three.txt",
         "vendor/latinmodern-math.woff2", "vendor/LICENSE-latinmodern-math.txt"]
STILLS = ["fig04_linking_number.jpg", "fig13_phase_slip_states.jpg"]         # shown where there is no 3D
MEDIA = ["closing-academic.mp4", "closing-plain.mp4", "closing-poster.jpg"]
MATHS = re.compile(r"\\\[(.+?)\\\]|\\\((.+?)\\\)", re.S)          # displayed and inline mathematics, written in LaTeX
TOKEN = re.compile(r"\{\{(\w+)\}\}")
SUM = 1e-4                   # and how closely the four terms must add up, at the state where one arrow is set to zero
AGREE = 1e-8                 # how closely the route run again must match the recorded numbers


def _results(name: str) -> dict:
    """One file of ``results/``."""
    return json.loads((ROOT / "results" / name).read_text())


def route(recorded: dict, c: Coefficients, lam: float) -> list[dict]:
    """The unwinding path as whole states, from the circle with one turn to the circle with none.

    Each state has ``s``, the arc length from the saddle (negative on the side of the circle with one turn), the
    energy above E_0, the radius, the least size of the arrow, the winding and the field. The state where the field
    vanishes is one of them, and there the winding is None and the arrow that vanishes is exactly zero.
    """
    start = {k: recorded["descent"]["states"][2][k] for k in ("radius", "re", "im")}
    run = barrier.descent(c, lam, len(start["re"]), start, every=True)
    for side in ("to_lk1", "to_lk0"):
        for key in ("arc", "excess", "radius", "min_modulus", "winding"):
            gap = np.abs(np.subtract(run[side][key], recorded["descent"][side][key])).max()
            if gap > AGREE:
                raise GuardError(f"the route run again differs from results/barrier.json by {gap:.1e} in {side}.{key}")

    def states(side: str, sign: int) -> list[dict]:
        """The recorded steps of one curve."""
        part = run[side]
        return [dict(s=sign * part["arc"][k], excess=part["excess"][k], least=part["min_modulus"][k],
                     turns=part["winding"][k], **part["states"][k]) for k in range(len(part["arc"]))]

    zero = run["vanishing"]
    field = {k: list(v) if isinstance(v, list) else v for k, v in zero["state"].items()}
    field["re"][zero["point"]] = field["im"][zero["point"]] = 0.0
    middle = dict(s=zero["arc"], excess=zero["excess"], least=0.0, turns=None, **field)
    path = sorted(states("to_lk1", -1) + states("to_lk0", 1) + [middle], key=lambda one: one["s"])
    for one in path:
        wanted = 1 if one["s"] < zero["arc"] else 0 if one["s"] > zero["arc"] else None
        if one["turns"] != wanted:
            raise GuardError(f"the winding is {one['turns']} at s = {one['s']}, not {wanted}")
    return path


def terms(one: dict, c: Coefficients, lam: float) -> list[float]:
    """The energy of a circular state in its four terms: length, bending, turning and size, as ``barrier.Ring`` adds them.

    Stops if they do not add up to the state's energy above E_0.
    """
    ring = barrier.Ring(c, lam, len(one["re"]))
    radius, x, y = one["radius"], np.asarray(one["re"]), np.asarray(one["im"])
    turning = ring.weight * c.alpha_theta * (x @ ring.dtd @ x + y @ ring.dtd @ y) / radius
    size = ring.weight * lam * radius / 4 * ((x * x + y * y - 1) ** 2).sum()
    parts = [2 * np.pi * c.alpha_T * radius, 2 * np.pi * c.alpha_K / radius, float(turning), float(size)]
    ground = 4 * np.pi * np.sqrt(c.alpha_T * c.alpha_K)                      # E_0, without self-repulsion
    if abs(sum(parts) - ground - one["excess"]) > SUM:
        raise GuardError(f"the terms of the energy do not add up to it at s = {one['s']}")
    return parts


def maths(text: str) -> str:
    """Turn the page's LaTeX into MathML. Stops on an equation that is not read whole."""
    def one(m: re.Match) -> str:
        """One equation."""
        made = convert(html.unescape(m.group(1) or m.group(2)), display="block" if m.group(1) else "inline")
        if re.search(r"\\|merror", made) or "&</mi>" in made:
            raise GuardError(f"an equation of the page cannot be read: {m.group(0)}")
        return made.replace('<mo stretchy="false">&#x0007C;</mo>', '<mo stretchy="false" lspace="0" rspace="0">&#x0007C;</mo>')
    return MATHS.sub(one, text)


def eight(data: dict) -> dict:
    """The loop of Figure 12, centred and laid flat, with its field in space at the middle of each edge."""
    x = np.asarray(data["vertices"], dtype=float)
    v = framed_polygon.field(x, np.asarray(data["psi_real"]) + 1j * np.asarray(data["psi_imag"]))
    centre = x.mean(axis=0)
    _, _, axes = np.linalg.svd(x - centre)
    if np.linalg.det(axes) < 0:
        axes[2] *= -1
    x, v = (x - centre) @ axes.T, v @ axes.T
    middle = 0.5 * (x + np.roll(x, -1, axis=0))
    return {"points": np.round(middle, 4).tolist(), "field": np.round(v, 4).tolist()}


def numbers() -> dict[str, str]:
    """The numbers the page may print, each by its name. A bound is rounded away from the claim, never towards it."""
    b, s, w = _results("barrier.json"), _results("static_barrier.json")["barrier"], _results("buckled_shape.json")
    table = _results("circle.json")["table1"]
    rings = {f"{name}{k}": fmt(table[str(k)][key], "f2") for k in (0, 1, 2) for name, key in (("R", "R"), ("r", "r0"))}
    return {**rings, "gap2": fmt(table["2"]["E"] - table["0"]["E"], "f2"), "start": fmt(b["lower_bound"]["gap"], "f2"), "top": fmt(b["saddle"]["excess"], "f2"),
            "vanish": fmt(b["descent"]["vanishing"]["excess"], "f2"), "climb": fmt(b["saddle"]["barrier"], "f2"),
            "lower": fmt(s["lower"], "floor2"), "upper": fmt(s["upper"], "ceil2"),
            "least_top": fmt(b["saddle"]["min_modulus"], "f2"), "lam": fmt(params.model()["lambda"], "g"),
            "alpha": fmt(params.model()["alpha_T"], "g"), "writhe": fmt(w["Wr"], "f2"), "twist": fmt(w["Tw"], "f2")}


def place(text: str, known: dict[str, str]) -> str:
    """Put the numbers in the page. Stops on an unknown token, or on a decimal typed into the words of the page."""
    unknown = sorted(set(TOKEN.findall(text)) - set(known))
    if unknown:
        raise GuardError(f"the page asks for numbers that do not exist: {unknown}")
    words = re.sub(r"<(script|style)\b.*?</\1>|<[^>]*>|https?://\S+", " ", text, flags=re.S)
    words = re.sub(r"\bTheorem \d+\.\d+", " ", words)                         # a theorem of the paper goes by its number
    typed = [m for m in re.findall(r"\d+(?:\.\d+)+", words) if m != "1.0.0"]
    if typed:
        raise GuardError(f"numbers are typed into the page: {typed}")
    return TOKEN.sub(lambda m: known[m.group(1)], text)


def build(out: Path = OUT) -> Path:
    """Compute the shapes, place the numbers and write the site. Returns its folder."""
    m = params.model()
    c, lam = Coefficients(m["alpha_T"], m["alpha_K"], m["alpha_theta"]), m["lambda"]
    recorded, table = _results("barrier.json"), _results("circle.json")["table1"]
    path = route(recorded, c, lam)
    for one in path:
        one["terms"] = [round(v, 5) for v in terms(one, c, lam)]
        for key in ("re", "im"):
            one[key] = [round(v, 4) + 0.0 for v in one[key]]
        for key in ("s", "excess", "least", "radius"):
            one[key] = round(one[key], 5) + 0.0
    data = {"rings": [{"turns": k, "radius": table[str(k)]["R"], "size": table[str(k)]["r0"]} for k in (0, 1, 2)],
            "route": path, "vanish": round(recorded["descent"]["vanishing"]["arc"], 5),
            "eight": eight(_results("buckled_shape.json"))}
    page = maths(place((SITE / "index.html").read_text(encoding="utf-8"), numbers()))
    out.mkdir(parents=True, exist_ok=True)
    for name in FILES:
        (out / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(SITE / name, out / name)
    (out / "media").mkdir(exist_ok=True)
    for name in STILLS:
        shutil.copyfile(ROOT / "figures" / name, out / "media" / name)
    if all((SITE / "media" / name).exists() for name in MEDIA):
        page = page.replace('<section id="film" class="solid" hidden>', '<section id="film" class="solid">')
    for name in MEDIA:
        if (SITE / "media" / name).exists():
            shutil.copyfile(SITE / "media" / name, out / "media" / name)
    (out / "index.html").write_text(page, encoding="utf-8", newline="\n")
    (out / "data.json").write_text(json.dumps(data, separators=(",", ":"), allow_nan=False), newline="\n")
    return out


if __name__ == "__main__":
    print(build().relative_to(ROOT))
