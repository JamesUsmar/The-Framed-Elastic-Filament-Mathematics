"""Where the repository keeps things, and the small helpers that the other modules share.

What it reads and writes: nothing of its own. It is imported by the rest of ``filament``.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
PARAMS = ROOT / "params"
RESULTS = ROOT / "results"
PAPER = ROOT / "paper"
REGISTERS = ROOT / "registers"
FIGURES = ROOT / "figures"
SOURCE = ROOT / "source"
BUILD = ROOT / "build"


class GuardError(RuntimeError):
    """A RegGuard has stopped the work: something it relies on is missing, stale, unsourced or changed."""


def sha256_file(path: Path) -> str:
    """The SHA-256 of a file's bytes, in hexadecimal."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path: Path) -> Any:
    """Read a JSON file."""
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path: Path, data: Any) -> None:
    """Write a JSON file with sorted keys, a final newline and a line feed alone at the end of each line, on every
    system, so that the same data gives the same bytes wherever it is written."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    Path(path).write_bytes(text.encode("utf-8"))                     # bytes, so that Windows adds no carriage return


def rel(path: Path) -> str:
    """A path relative to the repository's root, with forward slashes."""
    return Path(path).resolve().relative_to(ROOT).as_posix()


def git_commit() -> str:
    """The commit the working tree stands on, with ``+dirty`` when files differ from it, or ``unknown``."""
    try:
        head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                              check=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True,
                               check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    return head + ("+dirty" if dirty else "")
