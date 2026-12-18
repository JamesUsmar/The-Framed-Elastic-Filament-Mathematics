"""Build the paper's LaTeX from ``paper/``: apply the open choices, place the numbers, write ``build/``.

What it is for: one LaTeX file, the Product, made the same way every time from the parts that
``paper/manifest.json`` lists.

The choices. A passage whose wording waits on a decision of the author is written in the parts as alternatives
between lines ``%choice ID OPTION`` and ``%endchoice ID``. ``registers/decisions.csv`` says, for each ID, whether the
decision has been taken and which option stands; while it is open, the build uses its ``build_default`` and the
build manifest says so. The lines that mark the choices are dropped, so the assembled LaTeX carries only the words
chosen.

The DOI. ``paper/manifest.json`` carries the paper's DOI once it has one; until then the title page prints none.

What it reads: ``paper/manifest.json``, the parts it lists, ``paper/values.json`` and its sources,
``registers/decisions.csv``. What it writes: through ``write``, ``build/<basename>.tex`` and
``build/value_ledger.csv``.

Guards: a choice block that is unclosed, nested, names an option the register does not list, or has no row in the
register, and a register row whose choice the parts never use, each stop the build with a ``GuardError``.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Any

from . import values
from .paths import BUILD, PAPER, REGISTERS, GuardError, read_json

CHOICE = re.compile(r"^%choice (\S+) (\S+)\s*$")
END = re.compile(r"^%endchoice (\S+)\s*$")


def manifest() -> dict[str, Any]:
    """The paper's manifest."""
    return read_json(PAPER / "manifest.json")


def decisions() -> dict[str, dict[str, str]]:
    """The rows of the decisions register, by ID."""
    with open(REGISTERS / "decisions.csv", newline="", encoding="utf-8") as handle:
        return {row["id"]: row for row in csv.DictReader(handle)}


def selection(overrides: dict[str, str] | None = None) -> dict[str, str]:
    """The option each choice takes: the answer where decided, the build default where open, or an override."""
    chosen = {}
    for key, row in decisions().items():
        options = row["options"].split("|")
        option = row["answer"] if row["status"] == "decided" else row["build_default"]
        if overrides and key in overrides:
            option = overrides[key]
        if option not in options:
            raise GuardError(f"registers/decisions.csv: {key} has no option {option!r}")
        chosen[key] = option
    return chosen


def resolve(text: str, chosen: dict[str, str], where: str, seen: set[str]) -> str:
    """Keep the chosen alternative of every choice block in text and drop the marker lines."""
    out: list[str] = []
    current: tuple[str, str] | None = None
    for number, line in enumerate(text.splitlines(keepends=True), start=1):
        start, end = CHOICE.match(line), END.match(line)
        if start:
            key, option = start.groups()
            if key not in chosen:
                raise GuardError(f"{where}:{number}: the choice {key} has no row in registers/decisions.csv")
            if current and current[0] != key:
                raise GuardError(f"{where}:{number}: the choice {key} opens inside {current[0]}")
            if option not in decisions()[key]["options"].split("|"):
                raise GuardError(f"{where}:{number}: {key} has no option {option!r}")
            current = (key, option)
            seen.add(key)
            continue
        if end:
            if not current or current[0] != end.group(1):
                raise GuardError(f"{where}:{number}: %endchoice {end.group(1)} closes no open choice")
            current = None
            continue
        if current is None or chosen[current[0]] == current[1]:
            out.append(line)
    if current:
        raise GuardError(f"{where}: the choice {current[0]} is not closed")
    return "".join(out)


def doi_line() -> str:
    """The DOI line of the title page, or nothing while the paper has no DOI."""
    doi = manifest().get("doi")
    return f"\\\\\nDOI: \\href{{https://doi.org/{doi}}}{{{doi}}}" if doi else ""


def assemble(overrides: dict[str, str] | None = None) -> tuple[str, list[str], dict[str, str]]:
    """The assembled LaTeX, the value keys it uses in order, and the options chosen."""
    chosen = selection(overrides)
    seen: set[str] = set()
    parts = []
    for name in manifest()["parts"]:
        path = PAPER / name
        parts.append(resolve(path.read_text(encoding="utf-8"), chosen, f"paper/{name}", seen))
    rows = decisions()
    unused = sorted(k for k in set(chosen) - seen if rows[k]["status"] == "open")
    if unused:
        raise GuardError(f"registers/decisions.csv lists open choices the paper never uses: {', '.join(unused)}")
    text = "".join(parts).replace("\\pvdoiline", doi_line())
    keys = list(dict.fromkeys(values.TOKEN.findall(text)))
    return values.substitute(text), keys, chosen


def write(overrides: dict[str, str] | None = None) -> dict[str, Any]:
    """Write the assembled LaTeX and the ledger of its values into ``build/``. Returns what was written."""
    text, keys, chosen = assemble(overrides)
    BUILD.mkdir(exist_ok=True)
    tex = BUILD / f"{manifest()['output_basename']}.tex"
    tex.write_bytes(text.encode("utf-8"))                               # line feeds alone, on every system
    ledger = BUILD / "value_ledger.csv"
    with open(ledger, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["key", "from", "format", "raw", "printed"])
        writer.writeheader()
        writer.writerows(values.ledger(keys))
    return {"tex": tex, "ledger": ledger, "choices": chosen, "values": len(keys)}


def tex_path() -> Path:
    """Where the assembled LaTeX is written."""
    return BUILD / f"{manifest()['output_basename']}.tex"
