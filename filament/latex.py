"""Compile the assembled LaTeX to PDF, read its log, and record what was built from what.

What it reads: ``build/<basename>.tex`` and the figures' pictures (PNG for a drawn figure, JPEG for a rendered
one). What it writes: ``build/<basename>.pdf``, a copy of each figure's picture in ``build/figures/`` (the LaTeX
names them by ``figures/figNN_topic.png`` or ``.jpg``, so the delivered LaTeX compiles with that folder beside it)
and ``build/build_manifest.json``.

Needs ``latexmk`` and ``pdflatex`` with the Helvetica fonts and the British hyphenation patterns (on Ubuntu,
``texlive-fonts-recommended`` and ``texlive-lang-english``); ``pdffonts`` (poppler) is used when present.

Guards: the build stops with a ``GuardError`` when LaTeX fails, when the log reports an undefined reference or
citation, an overfull or underfull box, or that babel fell back to other hyphenation patterns, and when
``pdffonts`` reports a font that is not embedded; and, where ``pdftotext`` is present, when a numbered heading is
the last line of its page or breaks a word with a hyphen. The compile runs in an empty folder and fixes the PDF's dates
from ``SOURCE_DATE_EPOCH``, set to the date the title page prints, so that two builds of the same sources give the
same file.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from . import assemble
from .paths import BUILD, FIGURES, GuardError, git_commit, rel, sha256_file, write_json

REQUIRED = ("latexmk", "pdflatex")


def epoch() -> str:
    """The date the paper prints, ``date_printed`` of ``paper/manifest.json``, as seconds since 1970 at 00:00 UTC.

    The PDF's own dates are fixed from it, so that they agree with the title page.
    """
    from datetime import datetime, timezone
    day = datetime.strptime(assemble.manifest()["date_printed"], "%d %B %Y").replace(tzinfo=timezone.utc)
    return str(int(day.timestamp()))


def missing_tools() -> list[str]:
    """The tools the compile needs that are not installed."""
    return [tool for tool in REQUIRED if shutil.which(tool) is None]


def log_problems(log: str) -> list[str]:
    """What the LaTeX log reports that stops the build."""
    problems = sorted(set(re.findall(r"(?:Reference|Citation) `[^']+' on page \d+ undefined", log)))
    problems += [line.strip() for line in log.splitlines() if re.match(r"(Overfull|Underfull) \\[hv]box", line)]
    if re.search(r"No hyphenation patterns were preloaded|Package babel Warning: No hyphenation patterns", log):
        problems.append("babel has no British hyphenation patterns (install texlive-lang-english)")
    return problems


def unembedded_fonts(pdf: Path) -> list[str] | None:
    """The fonts of the PDF that are not embedded, as ``pdffonts`` lists them; None without poppler."""
    if shutil.which("pdffonts") is None:
        return None
    rows = subprocess.run(["pdffonts", str(pdf)], capture_output=True, text=True, check=True).stdout.splitlines()[2:]
    return [row.split()[0] for row in rows if len(row.split()) > 4 and row.split()[-5] != "yes"]


def stranded_headings(text: str) -> list[str]:
    """The numbered headings that are the last line of their page, in the text ``pdftotext -layout`` gives.

    A heading has a word of lower-case letters, which keeps the last line of a displayed fraction (such as ``2   L   2L``) from being taken for one."""
    found = []
    for number, page in enumerate(text.split("\f"), start=1):
        lines = [line.strip() for line in page.splitlines() if line.strip()]
        lines = [line for line in lines if not re.fullmatch(r"Page \d+ of \d+", line)]
        if lines and re.fullmatch(r"\d+(\.\d+)*\s+[A-Z].*[a-z]{3}.*[^.\d)]", lines[-1]):
            found.append(f"page {number}: {lines[-1]}")
    return found


def hyphenated_headings(text: str) -> list[str]:
    """The numbered headings that break a word with a hyphen at the end of a line, in the text ``pdftotext -layout``
    gives. A heading starts with its number, or an appendix letter, and two spaces or more, which keeps a line of
    running text that happens to start with a number or the word "A" from being taken for one."""
    found = []
    for number, page in enumerate(text.split("\f"), start=1):
        for line in page.splitlines():
            line = line.strip()
            if re.fullmatch(r"(\d+|[A-Z])(\.\d+)*\s{2,}[A-Z].*[A-Za-z]-", line):
                found.append(f"page {number}: {line}")
    return found


def compile_pdf() -> dict[str, Any]:
    """Compile ``build/<basename>.tex`` and check the log. Returns the build manifest it writes."""
    missing = missing_tools()
    if missing:
        raise GuardError(f"cannot compile without {', '.join(missing)}")
    tex = assemble.tex_path()
    base = tex.stem
    pictures = sorted(FIGURES.glob("fig[0-9][0-9]_*.png")) + sorted(FIGURES.glob("fig[0-9][0-9]_*.jpg"))
    if (BUILD / "figures").exists():
        shutil.rmtree(BUILD / "figures")
    (BUILD / "figures").mkdir(parents=True)
    for picture in pictures:
        shutil.copy2(picture, BUILD / "figures" / picture.name)
    with tempfile.TemporaryDirectory() as work:
        workdir = Path(work)
        shutil.copy2(tex, workdir / tex.name)
        shutil.copytree(BUILD / "figures", workdir / "figures")
        env = dict(os.environ, SOURCE_DATE_EPOCH=epoch(), FORCE_SOURCE_DATE="1")
        done = subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", tex.name],
                              cwd=workdir, capture_output=True, text=True, errors="replace", env=env, timeout=600, check=False)
        log = (workdir / f"{base}.log").read_text(encoding="latin-1") if (workdir / f"{base}.log").exists() else ""
        if done.returncode != 0 or not (workdir / f"{base}.pdf").exists():
            tail = "\n".join(log.splitlines()[-30:])
            raise GuardError(f"LaTeX failed:\n{tail}")
        shutil.copy2(workdir / f"{base}.pdf", BUILD / f"{base}.pdf")
        (BUILD / f"{base}.log").write_text(log, encoding="latin-1")
    problems = log_problems(log)
    if problems:
        raise GuardError("the LaTeX log reports: " + "; ".join(problems))
    pdf = BUILD / f"{base}.pdf"
    unembedded = unembedded_fonts(pdf)
    if unembedded:
        raise GuardError(f"fonts not embedded in the PDF: {', '.join(unembedded)}")
    if shutil.which("pdftotext") is not None:
        text = subprocess.run(["pdftotext", "-layout", "-enc", "UTF-8", str(pdf), "-"], capture_output=True, check=True).stdout
        stranded = stranded_headings(text.decode("utf-8"))
        if stranded:
            raise GuardError(f"headings parted from their text at the foot of a page: {'; '.join(stranded)}")
        hyphenated = hyphenated_headings(text.decode("utf-8"))
        if hyphenated:
            raise GuardError(f"headings that break a word with a hyphen: {'; '.join(hyphenated)}")
    pages = re.search(r"Output written on .*?\((\d+) pages?", log, re.S)
    record = {"commit": git_commit(), "choices": assemble.selection(),
              "open_choices": sorted(k for k, r in assemble.decisions().items() if r["status"] == "open"),
              "version": assemble.manifest()["version"], "pages": int(pages.group(1)) if pages else None,
              "fonts_checked": unembedded is not None,
              "files": {rel(p): sha256_file(p) for p in [tex, pdf, BUILD / "value_ledger.csv"]
                        + sorted((BUILD / "figures").iterdir())}}
    write_json(BUILD / "build_manifest.json", record)
    return record
