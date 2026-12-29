"""Tests of the page of key points and précis and of the Declarations (clauses H26 and H21 of ``docs/product-description.md``).

What these pages say is James's. He signed them off on 20 December 2026 by choosing "Yes, all three as written" on
a card that showed him the text; ``docs/reviews/2026-12-20-key-points/signed_off.md`` records the question, his
answer and the text shown, and says how the paper prints it. These tests hold the paper to that record: page 2
prints the ten key points and the three paragraphs of the précis he read, and the Declarations print the six
statements he read, word for word and nothing else. The first tests read the assembled LaTeX and need no LaTeX;
the last builds the PDF and reads its text, and is skipped where LaTeX is not installed.

On 29 December 2026 he chose "Yes, with both corrections", which corrected the statement on data and code;
``docs/releases/v1.0.0/decision.md`` records that and holds the Declarations as they now stand.

A change to either page takes his sign-off of the new words and a new record, and these tests are pointed at that
record in the same pull request.

Run from the repository root:  python -m pytest tests/test_front_matter.py
"""
from __future__ import annotations

import re
import shutil
import subprocess

import pytest

from filament import assemble
from filament.paths import ROOT

RECORD = ROOT / "docs" / "reviews" / "2026-12-20-key-points" / "signed_off.md"
DECISION = ROOT / "docs" / "releases" / "v1.0.0" / "decision.md"  # the Declarations as corrected on 29 December 2026
HEADINGS = ("Key points:", "Précis for general readers")
REFS = {"prop:localmin": "4.5", "sec:obstructions": "7", "sec:audit": "5"}  # the numbers the PDF prints; the PDF test checks them


def latex() -> str:
    """The assembled LaTeX of the paper, with its values placed."""
    return assemble.assemble()[0]


def macro(name: str, text: str) -> str:
    """What a one-line macro of the preamble expands to."""
    found = re.search(r"\\newcommand\{\\" + name + r"\}\{(.*)\}\n", text)
    assert found, f"the preamble defines no \\{name}"
    return found.group(1)


def page(text: str) -> str:
    """Page 2 as the assembled LaTeX has it: from the line that numbers it to the contents."""
    start = text.index("\\setcounter{page}{2}\n") + len("\\setcounter{page}{2}\n")
    return text[start:text.index("\\tableofcontents")]


def declarations(text: str) -> str:
    """The Declarations as the assembled LaTeX has them: from their heading to the bibliography."""
    start = text.index("\\section*{Declarations}")
    return text[start:text.index("\\begin{thebibliography}")]


def words(latex_text: str, full: str) -> list[str]:
    """The paragraphs a piece of LaTeX prints, as plain words: one for each key point, heading and paragraph."""
    text = re.sub(r"\\pdfbookmark\[\d\]\{[^{}]*\}\{[^{}]*\}", "", latex_text)
    text = re.sub(r"\\phantomsection\\addcontentsline\{toc\}\{section\}\{[^{}]*\}", "", text)
    text = text.replace("\\aitoolname", macro("aitoolname", full)).replace("\\paperlicence", macro("paperlicence", full))
    text = re.sub(r"(Proposition|Section)~\\ref\{([^{}]*)\}", lambda m: f"{m.group(1)} {REFS[m.group(2)]}", text)
    text = re.sub(r"\{\\urlstyle\{same\}\\url\{([^{}]*)\}\}", r"\1", text)
    text = re.sub(r"\{\\large\\bfseries ([^{}]*)\\par\}", r"\n\n\1\n\n", text)
    text = re.sub(r"\\section\*\{([^{}]*)\}", r"\n\n\1\n\n", text)
    text = re.sub(r"\\(?:textbf|emph)\{([^{}]*)\}", r"\1", text)
    text = re.sub(r"\$\\lambda\$", "λ", text)
    text = re.sub(r"\$([+-]?)(\w)\$", lambda m: m.group(1).replace("-", "−") + m.group(2), text)
    text = text.replace("$C_R$", "C_R")
    text = text.replace("``", "“").replace("''", "”")
    text = re.sub(r"\\(?:begin|end)\{itemize\}(?:\[[^\]]*\])?", "", text)
    text = re.sub(r"\\(?:setstretch|addvspace)\{[^{}]*\}|\\setlength\{\\parskip\}\{[^{}]*\}", "", text)
    text = re.sub(r"\\(?:par|begingroup|endgroup|newpage|clearpage|sloppy)\b", "", text)
    assert "\\item" in text or "Declarations" in text
    paragraphs = [" ".join(part.split()) for part in re.split(r"\n\s*\n|\\item ", text)]
    assert not any(c in part for part in paragraphs for c in "\\{}$"), "markup this test does not know"
    return [part for part in paragraphs if part]


def shown(part: str) -> list[str]:
    """The paragraphs of one part of the text James signed off, as the record holds them, as they are to print."""
    record = (DECISION if part == "Declarations" else RECORD).read_text(encoding="utf-8")
    body = record.split("## The text shown with that option\n", 1)[1]
    text = body.split(f"### {part}\n", 1)[1].split("\n### ", 1)[0]
    if part == "Key points":
        text = re.sub(r"\n(?=\d+\. )", "\n\n", text)
    paragraphs = [" ".join(p.split()) for p in text.split("\n\n") if p.strip()]
    if part == "Key points":
        return [re.sub(r"^\d+\. (.*) \[[^\]]*\]$", r"\1", p) for p in paragraphs]
    if part == "Declarations":
        return [re.sub(r"^\*\*([^*]+)\*\*.*?“(.*)”.*$", r"\1 \2", p) for p in paragraphs]
    return [p.replace("**", "").replace("*", "") for p in paragraphs]


def agreed_page() -> list[str]:
    """Page 2 as James signed it off: the two headings, the ten key points and the three paragraphs of the précis."""
    return [HEADINGS[0], *shown("Key points"), HEADINGS[1], *shown("Précis for general readers")]


def agreed_declarations() -> list[str]:
    """The Declarations as James signed them off: their heading and six statements."""
    return ["Declarations", *shown("Declarations")]


def test_the_record_holds_his_answer_and_the_whole_text():
    record = RECORD.read_text(encoding="utf-8")
    assert 'he chose **"Yes, all three as written"**' in record
    assert len(shown("Key points")) == 10 and len(shown("Précis for general readers")) == 3
    assert len(shown("Declarations")) == 6


def test_the_correction_of_the_declarations_changed_the_data_statement_alone():
    """Of the six statements signed off on 20 December, only the one on data and code differs in the later record."""
    assert "**“Yes, with both corrections”**" in DECISION.read_text(encoding="utf-8")
    before = RECORD.read_text(encoding="utf-8").split("### Declarations\n", 1)[1].strip().split("\n\n")
    after = DECISION.read_text(encoding="utf-8").split("### Declarations\n", 1)[1].strip().split("\n\n")
    differ = [b for a, b in zip(before, after, strict=True) if a != b]
    assert len(differ) == 1 and differ[0].startswith("**Data and code availability.**")


def test_page_two_prints_the_words_james_signed_off_and_no_other():
    text = latex()
    assert words(page(text), text) == agreed_page()


def test_the_declarations_print_the_words_james_signed_off_and_no_other():
    text = latex()
    assert words(declarations(text), text) == agreed_declarations()


def test_a_changed_word_would_be_seen():
    """The comparison can fail: one word of either page changed no longer matches the record."""
    text = latex()
    changed = page(text).replace("A cheaper path might exist.", "No cheaper path exists.")
    assert words(changed, text) != agreed_page()
    changed = declarations(text).replace("received no funding", "received funding")
    assert words(changed, text) != agreed_declarations()


def test_the_declarations_start_a_new_page_before_the_references_and_are_in_the_contents():
    text = latex()
    assert "\\clearpage\n\\section*{Declarations}\n\\phantomsection\\addcontentsline{toc}{section}{Declarations}" in text
    assert text.index("\\section*{Declarations}") < text.index("\\begin{thebibliography}")
    assert text.index("\\setcounter{page}{2}") < text.index("Key points:") < text.index("\\tableofcontents")


def test_the_cross_references_point_at_the_proof_and_the_annex():
    text = latex()
    proposition = text[text.index("\\label{prop:localmin}") - 400:text.index("\\label{prop:localmin}")]
    assert "\\begin{proposition}" in proposition and "computer-assisted" in proposition.lower()
    section = text[text.index("\\label{sec:obstructions}") - 200:text.index("\\label{sec:obstructions}")]
    assert "\\section{Research Annex: Open Obstructions" in section


def _pdf_words(pdf_text: str) -> str:
    """The text of the built PDF with every space, hyphen, line break and mark of a subscript removed, and quotation marks made straight,
    so that line breaks and hyphenation do not hide or create a difference of words."""
    text = pdf_text.replace("’", "'").replace("“", '"').replace("”", '"').replace("•", "")
    return re.sub(r"[\s\-_]", "", text)


@pytest.mark.skipif(shutil.which("latexmk") is None or shutil.which("pdftotext") is None, reason="LaTeX is not installed")
def test_the_built_pdf_prints_both_pages_as_signed_off():
    """In the PDF, page 2 holds the key points and the whole précis, and the Declarations page holds the six
    statements, with the cross-references and macros printed as the record has them."""
    from filament import latex as build

    assemble.write()
    build.compile_pdf()
    pdf = ROOT / "build" / f"{assemble.manifest()['output_basename']}.pdf"
    pages = subprocess.run(["pdftotext", "-layout", "-enc", "UTF-8", str(pdf), "-"], capture_output=True, check=True)
    texts = pages.stdout.decode("utf-8").split("\f")
    two = _pdf_words(texts[1])
    for paragraph in agreed_page():
        assert _pdf_words(paragraph) in two, paragraph[:60]
    holding = [t for t in texts if "Generative Artificial Intelligence statement." in t]
    assert len(holding) == 1
    here = _pdf_words(holding[0])
    for paragraph in agreed_declarations():
        assert _pdf_words(paragraph) in here, paragraph[:60]
