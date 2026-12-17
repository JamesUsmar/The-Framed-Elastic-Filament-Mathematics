"""The registry of the numbers the paper prints, and how each is formatted.

What it is for: no number is typed into ``paper/``. Each is written there as ``\\pv{key}``, and ``paper/values.json``
says where its value comes from (``params:FILE:PATH``, ``results:FILE:PATH`` or ``paper:manifest.json:PATH``, the
path a dotted list of keys and list indices) and how it is printed.

The formats: ``fN`` fixed with N decimals; ``+fN`` the same with a sign always shown; ``gN`` (``g`` alone is ``g6``)
the shortest form to N significant figures; ``int`` a whole number; ``sciN`` a mantissa with N decimals times a
power of ten in LaTeX; ``ceilN`` the value rounded up at N decimals, for an upper bound; ``floorN`` the value rounded down at N decimals,
for a lower bound; ``raw`` the declared text
as it stands; ``stability`` the words of Table 1's last column, read from a row of ``results/circle.json``.

What it reads: ``paper/values.json``, ``params/``, ``results/`` (through ``results.load``, which checks the manifest)
and ``paper/manifest.json``. What it writes: nothing; ``ledger`` gives the rows the build writes to
``build/value_ledger.csv``.

Guards: a key used in the paper that the registry lacks, a source that is not there, a format that is not known,
a ``ceil`` bound that is not above its value and a ``floor`` bound that is above it each stop the build with a ``GuardError``.
"""
from __future__ import annotations

import math
from decimal import Decimal
import re
from typing import Any

from . import params, results
from .paths import PAPER, GuardError, read_json

TOKEN = re.compile(r"\\pv\{([A-Za-z0-9_]+)\}")


def registry() -> dict[str, dict[str, str]]:
    """The registry of ``paper/values.json``."""
    return read_json(PAPER / "values.json")


def _walk(data: Any, path: str, where: str) -> Any:
    """Follow a dotted path of keys and list indices into data."""
    for part in path.split("."):
        if isinstance(data, list) and part.isdigit() and int(part) < len(data):
            data = data[int(part)]
        elif isinstance(data, dict) and part in data:
            data = data[part]
        else:
            raise GuardError(f"{where}: no {part!r} on the path {path!r}")
    return data


def raw(key: str, reg: dict[str, dict[str, str]] | None = None) -> Any:
    """The unformatted value of a key, read from its source."""
    reg = reg if reg is not None else registry()
    if key not in reg:
        raise GuardError(f"\\pv{{{key}}} is not in paper/values.json")
    kind, name, path = reg[key]["from"].split(":", 2)
    if kind == "params":
        entries = params.load(name)
        head, _, rest = path.partition(".")
        if head not in entries:
            raise GuardError(f"params/{name} has no {head}")
        value = entries[head]["value"]
        return _walk(value, rest, f"params/{name}") if rest else value
    if kind == "results":
        return _walk(results.load(name), path, f"results/{name}")
    if kind == "paper":
        return _walk(read_json(PAPER / name), path, f"paper/{name}")
    raise GuardError(f"{key}: unknown source kind {kind!r}")


def _sci(value: float, decimals: int) -> str:
    """value as m \\times 10^{e} with the mantissa to the given decimals."""
    exponent = math.floor(math.log10(abs(value)))
    mantissa = value / 10 ** exponent
    if round(mantissa, decimals) >= 10:
        mantissa, exponent = mantissa / 10, exponent + 1
    return f"{mantissa:.{decimals}f}\\times 10^{{{exponent}}}"


def fmt(value: Any, spec: str) -> str:
    """The printed form of a value under one of the formats of this module."""
    if spec == "raw":
        return str(value)
    if spec == "int":
        if int(value) != value:
            raise GuardError(f"{value!r} is not a whole number")
        return str(int(value))
    if spec == "stability":
        if value["stable"]:
            return "Yes"
        return "No (Michell)" if not value["michell"] else "No (Eckhaus)"
    m = re.fullmatch(r"(\+?)f(\d+)", spec)
    if m:
        text = f"{value:.{int(m.group(2))}f}"
        return ("+" + text if m.group(1) and value >= 0 else text).replace("-", "-")
    m = re.fullmatch(r"g(\d*)", spec)
    if m:
        return f"{value:.{int(m.group(1) or 6)}g}"
    m = re.fullmatch(r"sci(\d+)", spec)
    if m:
        return _sci(float(value), int(m.group(1)))
    m = re.fullmatch(r"ceil(\d+)", spec)
    if m:
        n = int(m.group(1))
        bound = math.ceil(value * 10 ** n) / 10 ** n
        if not bound > value:
            raise GuardError(f"the bound {bound} is not above {value}")
        return f"{bound:.{n}f}"
    m = re.fullmatch(r"floor(\d+)", spec)
    if m:
        n = int(m.group(1))
        text = f"{math.floor(value * 10 ** n) / 10 ** n:.{n}f}"
        if Decimal(text) > Decimal(value):
            raise GuardError(f"the lower bound {text} is above {value!r}")
        return text
    raise GuardError(f"unknown format {spec!r}")


def printed(key: str, reg: dict[str, dict[str, str]] | None = None) -> str:
    """The printed form of a key."""
    reg = reg if reg is not None else registry()
    return fmt(raw(key, reg), reg[key]["format"])


def substitute(text: str, reg: dict[str, dict[str, str]] | None = None) -> str:
    """Replace every ``\\pv{key}`` in text by its printed value."""
    reg = reg if reg is not None else registry()
    return TOKEN.sub(lambda m: printed(m.group(1), reg), text)


def ledger(keys: list[str]) -> list[dict[str, str]]:
    """One row for each key the paper uses: the key, its source, its format, the raw and the printed value."""
    reg = registry()
    return [{"key": k, "from": reg[k]["from"], "format": reg[k]["format"], "raw": repr(raw(k, reg)),
             "printed": printed(k, reg)} for k in keys]
