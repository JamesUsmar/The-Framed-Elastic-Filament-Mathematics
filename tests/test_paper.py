"""Tests of the paper: the checks pass, both readings of every open choice assemble, and the guards can fail."""
import csv
import re

import pytest

from filament import assemble, checks, values
from filament.paths import GuardError, REGISTERS, ROOT, SOURCE


def test_all_checks_pass():
    """Every check of python -m filament check passes."""
    assert {name: problems for name, problems in checks.run_all().items() if problems} == {}


@pytest.mark.parametrize("option", ["original", "proposed"])
def test_every_choice_assembles_both_ways(option):
    """The paper assembles with every open choice set to either option, and no marker line is left."""
    keys = assemble.decisions().keys()
    text, _, chosen = assemble.assemble({k: option for k in keys})
    assert set(chosen.values()) == {option}
    assert "%choice" not in text and "%endchoice" not in text


def test_build_default_is_the_proposed_wording():
    """No choice is open; F1, F10, F15, F16, F19, F24 and A4 carry the author's answers.

    T1, the title the author chose on 19 December 2026, replaces F1's title and has no subtitle; the title page
    prints “ORCID iD”, linked to his record.

    C2 and C3, the wordings of 19 December 2026, carry the author's sign-off of that day, and C4 his decision to cite
    Michell 1890, which has no DOI, by a link to its scan, and C5 his sign-off of the abstract in the third person.
    """
    rows = assemble.decisions()
    assert {r["id"] for r in rows.values() if r["status"] == "open"} == set()
    assert {k: rows[k]["answer"] for k in ("F15", "F16")} == {"F15": "proposed", "F16": "proposed"}
    assert {k: rows[k]["answer"] for k in ("C2", "C3", "C4", "C5")} == dict.fromkeys(("C2", "C3", "C4", "C5"), "proposed")
    text, _, _ = assemble.assemble()
    assert "hardening into" not in text
    assert "not which shape replaces it" in text and "what shape they would buckle into" in text
    assert "keep their shape while turning steadily about an axis" in text and "\\cite{Wolgemuth2000}" in text
    assert "Michell test \\cite{Michell1890,Goriely2006}" in text and "\\scan{https://rcin.org.pl/" in text
    assert "Messenger of Mathematics \\textbf{19} (1890), 181--184." in text
    assert "Variational Existence" in text
    assert "is a strict local minimiser of $F_C$ in $\\mathcal{D}_F$ modulo $SE(3)" in text
    assert "linearly stable local minimisers" not in text and "linearly stable critical points" not in text
    assert ("\\newcommand{\\papertitlehead}{Topological Metastability and Variational Existence}\n"
            "\\newcommand{\\papertitletail}{for a Framed Filament}") in text
    assert "Abelian--Higgs Framed Filament" not in text and "papersubtitle" not in text
    assert "ORCID iD: \\href{https://orcid.org/0009-0001-2491-1066}" in text
    assert "this is a modelling choice" in text
    assert ("the circular quadratic tests and two bounds on the static cost of unwinding for $F_C$"
            in text)
    assert "Variational Closure" not in text and "close the static variational core" not in text
    assert {k: rows[k]["answer"] for k in [f"W{i}" for i in range(1, 15)]} == dict.fromkeys([f"W{i}" for i in range(1, 15)], "proposed")
    assert "Two whole numbers" not in text and "cannot drop suddenly" not in text and "for a long time" not in text
    assert "the energy of the limiting shape cannot be higher" in text and "preserving the counts of positive, negative and zero directions" in text
    assert "total angle $2\\pi k/N$" in text and "``metastable'' means only" in text
    assert rows["C6"]["answer"] == "proposed" and "stands for \\emph{constrained}" in text
    abstract = text.split("\\begin{minipage}{\\textwidth}", 1)[1].split("\\end{minipage}", 1)[0]
    assert "This paper formulates and analyses" in abstract and "The paper establishes three" in abstract
    assert re.search(r"\b[Ww]e\b", abstract) is None


def test_the_wordings_decided_on_22_december_are_printed():
    """Rows W16 to W22 and A4, which the author chose on 22 December 2026 ('All eight as proposed, with strand'),
    print the wordings of docs/reviews/2026-12-22-open-wordings/, and the words they replace are gone.

    The lettering of Figures 10, 11 and 23 is checked here in their scripts; the check "figures" holds each picture
    to its script.
    """
    rows = assemble.decisions()
    assert {k: rows[k]["answer"] for k in ("A4", *[f"W{i}" for i in range(16, 23)])} == dict.fromkeys(
        ("A4", *[f"W{i}" for i in range(16, 23)]), "proposed")
    text, _, _ = assemble.assemble()
    flat = re.sub(r"\s+", " ", text)
    assert "fails, with a thin frosted circle where the ring was.}" in flat
    assert ("for the circle with $Lk = 0$ and the circles with $Lk = \\pm 1$" in flat
            and "with the limit of each as $n \\to \\infty$ (dashed)" in flat and "with its limit as" not in flat)
    assert "(frosted), an orange line its path, and the dashed ring the starting height." in flat
    assert "\\section{Research Annex: Open Obstructions Towards Fundamental Physics}" in flat and "Toward " not in flat
    assert "window $3.9478 < \\lambda < 7.1151$ in which" in flat
    assert "Positive second variation\\\\ at $\\lambda=20$, $\\alpha_{\\mathrm{ex}}=0$" in flat and "Stable at" not in flat
    assert "positive second variation for $\\lambda > 1.786$" in flat and "stable $\\lambda" not in flat
    assert "positive second variation for $529/134" in flat and "no window of positive second variation on $[0.1, 50]$" in flat
    assert "no stable circular window" not in flat
    assert "|\\dot{\\gamma}(u)|\\,|\\dot{\\gamma}(y)|\\,du\\,dy" in flat and "normalised so that every round circle" not in flat
    assert "\\bfseries\\raggedright\\hyphenpenalty\\@M" in flat
    figure10 = (SOURCE.parent / "figures" / "fig10_stability_window.py").read_text(encoding="utf-8")
    assert '"positive second\\nvariation for\\n"' in figure10 and "linearly stable" not in figure10
    figure11 = (SOURCE.parent / "figures" / "fig11_two_instabilities.py").read_text(encoding="utf-8")
    assert '("inside the window:", "positive second variation")' in figure11 and "linearly stable" not in figure11
    figure23 = (SOURCE.parent / "figures" / "fig23_separate_loops.py").read_text(encoding="utf-8")
    assert 'NAMES = ("one strand", "two strands", "three strands")' in figure23
    assert '"extra energy per strand\\nfrom the other strands"' in figure23
    assert 'extended from one strand to several in one chosen way"' in figure23


def test_decided_choice_left_in_the_source_is_caught(monkeypatch):
    """A decided choice whose alternatives are still in the source stops the check."""
    parts = checks._parts()
    parts["front.tex"] += "\n%choice F1 original\nold\n%choice F1 proposed\nnew\n%endchoice F1\n"
    monkeypatch.setattr(checks, "_parts", lambda: parts)
    assert any("F1 is decided" in p for p in checks.check_decisions())


def test_an_entry_inside_a_choice_is_checked(monkeypatch):
    """An entry that stands inside a choice is checked like any other, and the marker after it is not read as its text.

    The entry below is cited nowhere and is not in the register. Had the closing marker been read as part of the
    entry, the check would say only that the entry does not end with its DOI.
    """
    parts = checks._parts()
    parts["bibliography.tex"] = parts["bibliography.tex"].replace(
        "\\end{thebibliography}",
        "%choice A4 proposed\n\\bibitem{Nobody2000}\nA.~Nobody, \\emph{Nothing}. \\doi{10.0000/none}\n"
        "%endchoice A4\n\n\\end{thebibliography}")
    monkeypatch.setattr(checks, "_parts", lambda: parts)
    problems = checks.check_references()
    assert "the entry Nobody2000 is never cited" in problems
    assert "the entry Nobody2000 is not in registers/references.csv" in problems
    assert not any("Nobody2000 does not end" in p for p in problems)


def test_decided_readings_print_the_supplied_after_text():
    """F15 and F16, decided by the author on 21 December 2026, print word for word the 'after' text of
    source/2026-12-10/edits.json, and F16's 'before' sentence, which left E undefined, is gone."""
    import json
    edits = {e["id"]: e for e in json.loads((SOURCE / "2026-12-10" / "edits.json").read_text())}
    text, _, _ = assemble.assemble()
    flat = re.sub(r"\s+", " ", text)
    for key in ("F15", "F16"):
        assert re.sub(r"\s+", " ", edits[key]["after"]) in flat, key
    assert "the linking class of $X_*^{(Lk)}$. On $\\mathcal{H}_\\perp$" in flat
    assert flat.count("On $\\mathcal{H}_\\perp$, the exact $W^{2,2}$ coercivity constant") == 1


def test_typed_number_is_caught(monkeypatch):
    """A decimal typed into a section stops the check."""
    parts = checks._parts()
    name = "sections/03-existence.tex"
    parts[name] += "\nThe value is 1.2345.\n"
    monkeypatch.setattr(checks, "_parts", lambda: parts)
    assert checks.check_typed_numbers()


def test_unknown_value_key_is_refused():
    """A \\pv key that the registry lacks stops the build."""
    with pytest.raises(GuardError):
        values.substitute("\\pv{no_such_key}")


def test_unclosed_choice_is_refused():
    """A choice that is opened and never closed stops the build."""
    with pytest.raises(GuardError):
        assemble.resolve("%choice F19 proposed\ntext\n", {"F19": "proposed"}, "test", set())


def test_drafting_word_is_caught(monkeypatch):
    """A drafting word in the assembled LaTeX stops the check."""
    monkeypatch.setattr(assemble, "assemble", lambda overrides=None: ("this is a draft\n", [], {}))
    assert checks.check_product()


def test_reference_register_rows_have_a_resolution_record():
    """Every reference has a DOI and a record of its resolution at doi.org, or, having none, the author's decision."""
    with open(REGISTERS / "references.csv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            assert (row["doi"] and "doi.org" in row["doi_check"]) or (
                not row["doi"] and "author's decision" in row["doi_check"]), row["key"]


def test_a_scan_without_the_authors_decision_is_caught(monkeypatch):
    """An entry that links a scan in place of a DOI, with no decision of the author's in the register, stops the check.

    The scan of Michell 1890 is linked by the author's decision; pointing its entry at another address, which the
    register does not record, must fail.
    """
    parts = checks._parts()
    parts["bibliography.tex"] = parts["bibliography.tex"].replace(
        "\\scan{https://rcin.org.pl/", "\\scan{https://example.org/", 1)
    assert "https://example.org/" in parts["bibliography.tex"]
    monkeypatch.setattr(checks, "_parts", lambda: parts)
    assert any("Michell1890 links a scan" in p for p in checks.check_references())


def test_a_stale_date_is_caught(monkeypatch):
    """A title page dated before the newest change to the paper or answer of the author stops the check.

    The paper printed 10 December 2026, the date of the supplied source, after it had changed many times; that date
    must now fail, and so must a date that is not a day.
    """
    real = assemble.manifest()
    monkeypatch.setattr(assemble, "manifest", lambda: {**real, "date_printed": "10 December 2026"})
    assert any("set date_printed" in p for p in checks.check_date())
    monkeypatch.setattr(assemble, "manifest", lambda: {**real, "date_printed": "December 2026"})
    assert any("is not a day" in p for p in checks.check_date())


def test_the_pdf_dates_follow_the_title_page():
    """The dates the PDF records are those of the day the title page prints, at midnight UTC."""
    from datetime import datetime, timezone
    from filament import latex
    day = datetime.fromtimestamp(int(latex.epoch()), tz=timezone.utc)
    assert f"{day.day} {day:%B %Y}" == assemble.manifest()["date_printed"]


def test_formats():
    """The formats print as the paper prints."""
    assert values.fmt(28600.0, "sci2") == "2.86\\times 10^{4}"
    assert values.fmt(6.178831705e-05, "sci2") == "6.18\\times 10^{-5}"
    assert values.fmt(10.0117435, "+f5") == "+10.01174"
    assert values.fmt(1.0791878, "ceil2") == "1.08"
    with pytest.raises(GuardError):
        values.fmt(1.08, "ceil2")
    assert values.fmt(1.406659, "floor3") == "1.406"
    assert values.fmt(0.918805, "floor3") == "0.918"
    with pytest.raises(GuardError):  # 1.4 is stored just below 1.4, so "1.4" would claim more than the value
        values.fmt(1.4, "floor1")


def test_the_title_page_and_the_citation_file_carry_the_same_doi():
    """The DOI the author gave on 21 December 2026 is printed on the title page as a link to doi.org, and
    CITATION.cff gives the same DOI."""
    from filament.paths import ROOT
    doi = assemble.manifest()["doi"]
    assert doi == "10.5281/zenodo.25478423"
    text, _, _ = assemble.assemble()
    assert f"DOI: \\href{{https://doi.org/{doi}}}{{{doi}}}" in text
    assert f'doi: "{doi}"' in (ROOT / "CITATION.cff").read_text(encoding="utf-8")


def test_the_version_and_its_date_agree_wherever_they_are_given():
    """``paper/manifest.json``, ``CITATION.cff``, the README, the wiki and the release notes name one version, and
    ``CITATION.cff`` gives it the day the title page prints."""
    from datetime import datetime

    manifest = assemble.manifest()
    version, printed = manifest["version"], manifest["date_printed"]
    day = datetime.strptime(printed, "%d %B %Y").date().isoformat()
    citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    assert f'version: "{version}"\n' in citation and f"date-released: {day}\n" in citation
    for page in ("README.md", "docs/wiki/Home.md"):
        assert f"version {version}, dated {printed}" in (ROOT / page).read_text(encoding="utf-8"), page
    assert f"version {version}" in (ROOT / "docs" / "releases" / f"v{version}" / "release-notes.md").read_text(encoding="utf-8")
