"""The numbers of the proposed static barrier and of the twice-wound window, from exact arithmetic and closed forms.

What it is for: the proposed wording of Remark 4.2 and Theorem 4.4 (rows A1 and A2 of ``registers/decisions.csv``)
prints the Lk = 2 window as 529/134 < lambda < 4(11 + 7 sqrt 3)/13, the repulsion weight above which the upper bending
limit disappears, and the barrier interval 1.6419 < Delta F < 2.447613. This module computes each of them, so that none
is typed into ``paper/``.

Source. The proposals, the closed forms and the trial path come from the technical review the author supplied on
19 December 2026 (``proofs/review-2026-12-19/``, ``docs/reviews/2026-12-19-review-assessment.md``). They are not a
result of a cited work. The exact enclosures are those of ``proofs/review-2026-12-19/checks/certificate.py``, which is run
here and not copied: it checks the hash of the path file, both signs of winding, every closed edge of the path, and
the length floors and the upper bound by rational comparison.

What it reads: ``proofs/review-2026-12-19/checks/`` and the circular windows of ``circle.py``. What it writes: nothing;
``results.py`` stores the dictionary it returns as ``results/static_barrier.json``.

Guards: the certificate must print status PASS; the closed-form window must agree with the one ``circle.py`` finds by
root-finding to 1e-9; and the lower bound must lie below the upper bound.
"""
from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import math
import textwrap
from typing import Any

from . import circle
from .paths import ROOT, GuardError

CHECKS = ROOT / "proofs" / "review-2026-12-19" / "checks"


def _certificate() -> tuple[Any, dict[str, Any]]:
    """Load ``certificate.py``, run it, and return the module with the JSON report it printed."""
    path = CHECKS / "certificate.py"
    if not path.exists():
        raise GuardError(f"{path} is missing: the static barrier cannot be computed without it")
    spec = importlib.util.spec_from_file_location("review_certificate", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        module.main()
    report = json.loads(out.getvalue())
    if report.get("status") != "PASS":
        raise GuardError("the exact certificate of the trial path did not pass")
    return module, report


def _vertex_table(vertices: list[dict[str, Any]]) -> str:
    """The integer data of the path as the text of a verbatim block: index, radius, lowest frequency, coefficients."""
    rows = []
    for index, vertex in enumerate(vertices):
        head = f"{index}  {vertex['radius']}  {vertex['first']}   "
        body = textwrap.wrap(" ".join(str(c) for c in vertex["coeff"]), width=70 - len(head) + 9)
        rows.append(head + body[0])
        rows += [" " * len(head) + line for line in body[1:]]
    return "\n".join(rows)


def compute(coefficients: circle.Coefficients) -> dict[str, Any]:
    """The window, the repulsion threshold and the barrier interval, with the exact enclosures behind them."""
    low = 529 / 134
    high = 4 * (11 + 7 * math.sqrt(3)) / 13
    numeric_low = circle.eckhaus_edge(coefficients, 2, circle.existence_threshold(coefficients, 2) + 1e-9, 6.0)
    numeric_high = circle.michell_edge(coefficients, 2, 5.0, 50.0)
    if abs(low - numeric_low) > 1e-9 or abs(high - numeric_high) > 1e-9:
        raise GuardError("the closed-form window of the proposed Remark 4.2 differs from the one circle.py finds")
    module, report = _certificate()
    scalars = report["scalar_enclosures_for_display"]
    if not scalars["lower"] < scalars["upper"]:
        raise GuardError("the proposed lower bound is not below the proposed upper bound")
    scale, cap, vertices = module.load()
    minima = [min(module.edge(x, y, scale, cap)) for x, y in zip(vertices, vertices[1:])]
    return {"window": {"lk2_low": low, "lk2_high": high},
            "repulsion_threshold": 3 * (math.sqrt(65) - 7) / (8 * math.pi * math.sqrt(5)),
            "barrier": {"length_floors": scalars["length_floors"], "gap_ceiling": scalars["gap_ceiling"],
                        "lower": scalars["lower"], "upper": scalars["upper"],
                        "path_sha256": module.EXPECTED,
                        "edge_minima": [str(m) for m in minima], "vertex_table": _vertex_table(vertices)}}
