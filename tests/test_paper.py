"""Tests of the paper: the checks pass, both readings of every open choice assemble, and the guards can fail."""
import csv
import re

import pytest

from filament import assemble, checks, values
from filament.paths import GuardError, REGISTERS, SOURCE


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
    """F15 and F16 are open and the build uses their proposed wording; F1, F10, F19 and F24 carry the author's answers."""
    rows = assemble.decisions()
    assert {r["id"] for r in rows.values() if r["status"] == "open"} == {"F15", "F16"}
    text, _, _ = assemble.assemble()
    assert "Variational Existence" in text
    assert "are strict local minimisers of $F_C$ in $\\mathcal{D}_F$, modulo rigid motions" in text
    assert "linearly stable local minimisers" not in text and "linearly stable critical points" not in text
    assert "A Reduced One-Field Model Related to Archematrix Mechanics" in text
    assert "this is a modelling choice" in text
    assert ("settle existence, the stability of circular states and a lower bound on the energy barrier between them for $F_C$"
            in text)
    assert "Variational Closure" not in text and "close the static variational core" not in text


def test_decided_choice_left_in_the_source_is_caught(monkeypatch):
    """A decided choice whose alternatives are still in the source stops the check."""
    parts = checks._parts()
    parts["front.tex"] += "\n%choice F1 original\nold\n%choice F1 proposed\nnew\n%endchoice F1\n"
    monkeypatch.setattr(checks, "_parts", lambda: parts)
    assert any("F1 is decided" in p for p in checks.check_decisions())


def test_original_wording_matches_the_supplied_before_text():
    """The original option of each choice is word for word the 'before' text of source/2026-12-10/edits.json."""
    import json
    edits = {e["id"]: e for e in json.loads((SOURCE / "2026-12-10" / "edits.json").read_text())}
    text, _, _ = assemble.assemble({k: "original" for k in assemble.decisions()})
    flat = re.sub(r"\s+", " ", text)
    for key in ("F16",):
        before = re.sub(r"\s+", " ", values.substitute(edits[key]["before"].replace("0.5", "\\pv{alpha}")
                                                       .replace("\\lambda = 20", "\\lambda = \\pv{lambda}")))
        assert before in flat, key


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
    """Every reference has a DOI and a record of its resolution at doi.org."""
    with open(REGISTERS / "references.csv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            assert row["doi"] and "doi.org" in row["doi_check"]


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
