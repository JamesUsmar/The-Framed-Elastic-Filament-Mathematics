"""The checks that stop the build. Each returns a list of problems; the build goes on only when every list is empty.

What it reads: ``paper/``, ``params/``, ``results/`` (against its manifest), ``registers/``, ``figures/`` and
``source/``. What it writes: nothing.

The checks:

* ``source`` — the files supplied on 10 December 2026 in ``source/2026-12-10/`` are the bytes recorded in
  ``source/2026-12-10/SHA256SUMS``; nobody edits them.
* ``params`` — every parameter has a value, units and a source (``filament.params``).
* ``results`` — ``results/`` matches its manifest and the manifest matches ``params/``. (A full recomputation is
  ``python -m filament results --check``.)
* ``typed numbers`` — no decimal number is typed into ``paper/``: each is a ``\\pv{key}``. Whole numbers that are
  part of a formula stay, and ``symbolic constants`` checks the ones that depend on the parameters.
* ``symbolic constants`` — the integers the proof of Theorem 4.4 writes out at the declared parameters
  (sqrt(10) for sqrt(alpha_theta lambda), 10 and 5L for lambda L / 4 at L = 2 and in general, the cutoff 2, and
  1/2 and 2 pi^2 in Delta_geom) are what the parameters give.
* ``values`` — every ``\\pv{key}`` is in ``paper/values.json`` and can be read and formatted.
* ``decisions`` — every choice block has a row in ``registers/decisions.csv`` with a valid default, and the
  build manifest names each choice that is still open.
* ``references`` — every ``\\cite`` has an entry, every entry is cited, ends with ``\\doi{...}``, and that DOI is the
  one ``registers/references.csv`` records with a resolution check.
* ``equations`` — no ``\\[ ... \\]``, no starred mathematical environment, no typed equation number.
* ``figures`` — each included picture is ``figures/figNN_topic.png``, or ``figures/figNN_topic.jpg`` for a figure
  rendered as a three-dimensional model, with its script beside it (and, for a rendered figure, the Blender file of
  its scene), numbered as the PDF numbers it, up to date with its inputs, placed with ``[!htbp]``, captioned as a
  schematic or a plot of computed numbers, labelled, referred to in the text, with a ``\\FloatBarrier`` before the
  next heading; and every figure's script in ``figures/`` is used by the paper.
* ``plain words`` — every section ends with a paragraph in plain words.
* ``product`` — the assembled LaTeX carries no drafting or history of its development, and no comment lines.
* ``date`` — the date the title page prints, ``date_printed`` of ``paper/manifest.json``, is a day, and no earlier
  than the newest change to the paper that ``CHANGELOG.md`` records under a heading “Changed (day)”, or than
  the newest answer of the author recorded in ``registers/decisions.csv``.
"""
from __future__ import annotations

import csv
import math
import re
from typing import Callable

from . import assemble, params, results, values
from .paths import FIGURES, PAPER, REGISTERS, SOURCE, GuardError, sha256_file

DECIMAL = re.compile(r"(?<![\w\\{.])\d+\.\d+")
DRAFTING = re.compile(r"\b(draft|TODO|FIXME|revised|revision|earlier version|was changed|OptionC|Attempt\d|"
                      r"placeholder|to be decided)\b", re.I)


def _parts() -> dict[str, str]:
    """The text of each part of the paper, by name."""
    return {name: (PAPER / name).read_text(encoding="utf-8") for name in assemble.manifest()["parts"]}


def check_source() -> list[str]:
    """The supplied files are unchanged."""
    sums = SOURCE / "2026-12-10" / "SHA256SUMS"
    if not sums.exists():
        return ["source/2026-12-10/SHA256SUMS is missing"]
    problems = []
    for line in sums.read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        path = SOURCE / "2026-12-10" / name.strip()
        if not path.exists() or sha256_file(path) != digest:
            problems.append(f"source/2026-12-10/{name.strip()} is not the file supplied")
    return problems


def check_params() -> list[str]:
    """Every parameter has a value, units and a source."""
    problems = []
    for name in params.FILES:
        try:
            params.load(name)
        except GuardError as error:
            problems.append(str(error))
    return problems


def check_results() -> list[str]:
    """``results/`` matches its manifest and ``params/``."""
    return results.manifest_problems()


def check_typed_numbers() -> list[str]:
    """No decimal number is typed into ``paper/``."""
    problems = []
    for name, text in _parts().items():
        for number, line in enumerate(text.splitlines(), start=1):
            if line.startswith("%choice") or line.startswith("%endchoice"):
                continue
            for match in DECIMAL.finditer(re.sub(r"\\pv\{[^}]*\}|\\doi\{[^}]*\}|\\scan\{[^}]*\}|\\(?:vspace|addvspace)\{[^}]*\}|"
                                                 r"\\\\\[[^\]]*\]|width=[0-9.]+\\textwidth|p\{[0-9.]+\\textwidth\}",
                                                 "", line)):
                problems.append(f"paper/{name}:{number}: the number {match.group()} is typed, not placed by \\pv")
    return [p for p in problems if "preamble.tex" not in p]


def check_symbolic_constants() -> list[str]:
    """The integers written out in the proof of Theorem 4.4 agree with the parameters."""
    p = params.model()
    problems = []
    if not math.isclose(p["alpha_theta"] * p["lambda"], 10):
        problems.append("the proof writes sqrt(10) for sqrt(alpha_theta lambda)")
    if not math.isclose(p["lambda"] / 4, 5) or not math.isclose(p["lambda"] / 4 * p["L_cutoff"], 10):
        problems.append("the proof writes 5L and 10 for lambda L / 4")
    if p["L_cutoff"] != 2:
        problems.append("the proof's cases are written for L <= 2")
    if not (p["alpha_T"] == p["alpha_K"] == 0.5):
        problems.append("Delta_geom(L) = L/2 + 2 pi^2/L - 2 pi is written for alpha_T = alpha_K = 1/2")
    return problems


def check_values() -> list[str]:
    """Every value the paper uses can be read and printed."""
    reg = values.registry()
    problems = []
    used = set()
    for text in _parts().values():
        used.update(values.TOKEN.findall(text))
    for key in sorted(used):
        try:
            values.printed(key, reg)
        except GuardError as error:
            problems.append(f"\\pv{{{key}}}: {error}")
    problems += [f"paper/values.json: {k} is not used" for k in sorted(set(reg) - used)]
    return problems


def check_decisions() -> list[str]:
    """Every choice is registered with a valid default, and the build would say which are open."""
    problems = []
    try:
        assemble.assemble()
    except GuardError as error:
        problems.append(str(error))
    for key, row in assemble.decisions().items():
        if row["status"] not in ("open", "decided"):
            problems.append(f"registers/decisions.csv: {key} has status {row['status']!r}")
        if row["status"] == "decided" and not (row["answer"] and row["decided_on"] and row["record"]):
            problems.append(f"registers/decisions.csv: {key} is decided without the answer, the day and the record")
        if row["status"] == "open" and row["answer"]:
            problems.append(f"registers/decisions.csv: {key} is open but has an answer")
    decided = {k for k, r in assemble.decisions().items() if r["status"] == "decided"}
    for where, text in _parts().items():
        for key in sorted(set(re.findall(r"^%choice (\w+) ", text, re.M)) & decided):
            problems.append(f"{where}: {key} is decided but its alternatives are still in the source")
    return problems


def check_references() -> list[str]:
    """Citations, entries and DOIs agree with the reference register.

    Every alternative of every choice counts, so an entry cited only in a wording still to be decided is checked
    too; the lines that mark the choices are dropped first, so that a marker after an entry is not read as its text.
    An entry ends with its DOI, ``\\doi{...}``, resolved at doi.org as the register records; or, for a work with no
    DOI and only by the author's decision recorded in the register's ``doi_check`` with the address, with a link to
    a scan of it, ``\\scan{...}``.
    """
    text = re.sub(r"^%(choice|endchoice) .*\n?", "", "".join(_parts().values()), flags=re.M)
    with open(REGISTERS / "references.csv", newline="", encoding="utf-8") as handle:
        register = {row["bibitem"]: row for row in csv.DictReader(handle)}
    cited = set()
    for group in re.findall(r"\\cite\{([^}]*)\}", text):
        cited.update(k.strip() for k in group.split(","))
    entries = dict(re.findall(r"\\bibitem\{([^}]*)\}(.*?)(?=\\bibitem|\\end\{thebibliography\})", text, re.S))
    problems = [f"\\cite{{{k}}} has no entry" for k in sorted(cited - set(entries))]
    problems += [f"the entry {k} is never cited" for k in sorted(set(entries) - cited)]
    for key, body in entries.items():
        doi = re.findall(r"\\doi\{([^}]*)\}\s*$", body.strip())
        scan = re.findall(r"\\scan\{([^}]*)\}\s*$", body.strip())
        row = register.get(key)
        if not doi and not scan:
            problems.append(f"the entry {key} does not end with \\doi{{...}}")
        elif row is None:
            problems.append(f"the entry {key} is not in registers/references.csv")
        elif doi and (row["doi"] != doi[0] or "doi.org" not in row["doi_check"]):
            problems.append(f"the DOI of {key} is not the one registers/references.csv records as resolving")
        elif scan and (row["doi"] or scan[0] not in row["doi_check"] or "author's decision" not in row["doi_check"]):
            problems.append(f"the entry {key} links a scan, and registers/references.csv does not record the "
                            f"author's decision to link that scan in place of a DOI")
    return problems


def check_equations() -> list[str]:
    """Every displayed equation is numbered and cited by label."""
    problems = []
    for name, text in _parts().items():
        if re.search(r"\\\[(?!\s*[0-9.]+(em|cm|pt)\])", text.replace("\\\\[", "")):
            problems.append(f"paper/{name}: an unnumbered display \\[ ... \\]")
        if re.search(r"\\begin\{(equation|align|gather|multline|eqnarray)\*\}", text):
            problems.append(f"paper/{name}: a starred mathematical environment")
        if re.search(r"\\(notag|nonumber)\b", text):
            problems.append(f"paper/{name}: \\notag or \\nonumber")
        if re.search(r"(equation|eq\.)~?\(\d+\)", text):
            problems.append(f"paper/{name}: an equation cited by a typed number")
    return problems


def is_rendered(script) -> bool:
    """Whether a figure's script renders a three-dimensional model with ``figures/studio.py`` (it then needs Blender)."""
    return bool(re.search(r"^import studio$", script.read_text(encoding="utf-8"), re.M))


def check_figures() -> list[str]:
    """The figures the paper includes are drawn by their scripts, up to date, and set as the rules ask."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("figures_common", FIGURES / "common.py")
    common = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(common)
    problems = []
    included: set[str] = set()
    for variant in _variants():
        problems += _check_figure_text(common, variant, included)
    problems = list(dict.fromkeys(problems))
    problems += [f"figures/{script.name} is not a figure of the paper" for script in sorted(FIGURES.glob("fig[0-9][0-9]_*.py"))
                 if script.stem not in included]
    for name, part in _parts().items():
        chunks = re.split(r"\\(?:sub)?section\{", part)
        for chunk in chunks[:-1]:
            if "\\begin{figure}" in chunk and not chunk.rstrip().endswith("\\FloatBarrier"):
                problems.append(f"paper/{name}: a figure without \\FloatBarrier before the next heading")
    return problems


def _variants() -> list[str]:
    """The assembled text with every open choice at its build default, and with every open choice that has a
    ``proposed`` option set to it, so that a figure inside a choice is checked in either wording."""
    texts = [assemble.assemble()[0]]
    proposed = {row["id"]: "proposed" for row in assemble.decisions().values()
                if row["status"] == "open" and "proposed" in row["options"].split("|")}
    if proposed:
        texts.append(assemble.assemble(proposed)[0])
    return texts


def _check_figure_text(common, text: str, included: set[str]) -> list[str]:
    """The figure rules applied to one assembled text."""
    problems: list[str] = []
    figures = re.findall(r"\\begin\{figure\}(\[[^\]]*\])(.*?)\\end\{figure\}", text, re.S)
    for number, (placement, body) in enumerate(figures, start=1):
        path = re.search(r"\\includegraphics(?:\[[^\]]*\])?\{figures/(fig(\d\d)_[a-z0-9_]+)\.(png|jpg)\}", body)
        if not path:
            problems.append(f"figure {number}: not included as figures/figNN_topic.png or .jpg")
            continue
        stem, nn, suffix = path.groups()
        included.add(stem)
        if int(nn) != number:
            problems.append(f"figure {number}: its file is numbered {nn}")
        script = FIGURES / f"{stem}.py"
        if not script.exists():
            problems.append(f"figure {number}: no script figures/{stem}.py")
        else:
            problems += [f"figure {number}: {item} has changed since it was drawn" for item in common.stale(script)]
            rendered = is_rendered(script)
            if rendered != (suffix == "jpg"):
                problems.append(f"figure {number}: a rendered figure is included as .jpg and a drawn one as .png")
            if rendered and not (FIGURES / f"{stem}.blend").exists():
                problems.append(f"figure {number}: the Blender file figures/{stem}.blend is missing")
        if placement != "[!htbp]":
            problems.append(f"figure {number}: placed with {placement}, not [!htbp]")
        caption = re.search(r"\\caption\{(.*)\}\s*\\label\{([^}]*)\}", body, re.S)
        if not caption:
            problems.append(f"figure {number}: no caption followed by a label")
            continue
        if not caption.group(1).startswith(("Schematic", "Plot of computed numbers")):
            problems.append(f"figure {number}: the caption does not say whether it is a schematic or a plot")
        if text.count(f"\\ref{{{caption.group(2)}}}") < 1:
            problems.append(f"figure {number}: no sentence refers to it")
    return problems


def check_plain_words() -> list[str]:
    """Every section has a paragraph in plain words."""
    problems = []
    for name, text in _parts().items():
        if name.startswith("sections/") and "\\begin{plainwords}" not in text:
            problems.append(f"paper/{name}: no paragraph in plain words")
    return problems


def check_product() -> list[str]:
    """No drafting or development history, and no comment lines, in the assembled LaTeX."""
    try:
        text, _, _ = assemble.assemble()
    except GuardError as error:
        return [str(error)]
    problems = [f"the assembled LaTeX says {m.group()!r}" for m in DRAFTING.finditer(text)]
    problems += [f"a comment line in the assembled LaTeX: {line[:60]!r}" for line in text.splitlines()
                 if line.lstrip().startswith("%")]
    return problems


def check_date() -> list[str]:
    """The title page's date is no earlier than the newest recorded change to the paper or answer of the author."""
    from datetime import datetime
    from .paths import ROOT

    def day(text: str):
        """The day a date such as '19 December 2026' names."""
        return datetime.strptime(text, "%d %B %Y").date()

    printed = assemble.manifest().get("date_printed", "")
    try:
        when = day(printed)
    except ValueError:
        return [f"paper/manifest.json: date_printed {printed!r} is not a day such as '19 December 2026'"]
    log = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    changes = [day(d) for d in re.findall(r"^### Changed \((\d{1,2} [A-Z][a-z]+ \d{4})", log, re.M)]
    answers = [datetime.strptime(r["decided_on"], "%Y-%m-%d").date()
               for r in assemble.decisions().values() if r["decided_on"]]
    newest = max(changes + answers, default=when)
    if newest > when:
        return [f"the title page prints {printed}, but the paper changed on {newest:%d %B %Y} "
                f"(CHANGELOG.md, registers/decisions.csv): set date_printed in paper/manifest.json"]
    return []


CHECKS: dict[str, Callable[[], list[str]]] = {
    "source": check_source, "params": check_params, "results": check_results,
    "typed numbers": check_typed_numbers, "symbolic constants": check_symbolic_constants, "values": check_values,
    "decisions": check_decisions, "references": check_references, "equations": check_equations,
    "figures": check_figures, "plain words": check_plain_words, "product": check_product, "date": check_date,
}


def run_all() -> dict[str, list[str]]:
    """Run every check; the problems each found, by name."""
    out = {}
    for name, check in CHECKS.items():
        try:
            out[name] = check()
        except GuardError as error:
            out[name] = [str(error)]
    return out

