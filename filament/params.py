"""The declared parameters of the paper, read from ``params/`` with their guards.

What it reads: ``params/model.json`` (the author's parameter record) and ``params/quoted.json`` (numbers the paper
quotes from the author's own audit script). What it writes: nothing.

The guard: every entry must carry a value, its units and a source that begins ``authored:`` or ``quoted:``; an entry
without them stops the work with a ``GuardError``, so that no number enters the paper without saying where it
came from.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

from .paths import PARAMS, GuardError, read_json

FILES = ("model.json", "quoted.json", "static_barrier.json")
SOURCES = ("authored:", "quoted:")


def load(name: str, folder: Path = PARAMS) -> dict[str, dict[str, Any]]:
    """The entries of one parameter file, each checked for a value, units and a source."""
    data = read_json(folder / name)
    entries = {key: entry for key, entry in data.items() if not key.startswith("_")}
    for key, entry in entries.items():
        if not isinstance(entry, dict) or not {"value", "units", "source"} <= set(entry):
            raise GuardError(f"params/{name}: {key} needs a value, its units and a source")
        if not str(entry["source"]).startswith(SOURCES):
            raise GuardError(f"params/{name}: the source of {key} must begin 'authored:' or 'quoted:'")
    return entries


def model() -> dict[str, Any]:
    """The values of the author's parameter record, by name."""
    return {key: entry["value"] for key, entry in load("model.json").items()}


def quoted() -> dict[str, Any]:
    """The values quoted from the author's audit script, by name."""
    return {key: entry["value"] for key, entry in load("quoted.json").items()}
