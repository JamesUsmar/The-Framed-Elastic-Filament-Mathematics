"""Tests of the built PDF; skipped where LaTeX is not installed."""
import shutil

import pytest

from filament import assemble, latex


@pytest.mark.skipif(shutil.which("latexmk") is None, reason="LaTeX is not installed")
def test_pdf_builds_cleanly():
    """The PDF compiles with no undefined reference, no bad box and every font embedded."""
    assemble.write()
    record = latex.compile_pdf()
    assert record["pages"] and record["pages"] > 5
    assert record["open_choices"] == sorted(k for k, r in assemble.decisions().items() if r["status"] == "open")


def test_a_heading_alone_at_the_foot_of_a_page_is_found():
    """A numbered heading with nothing under it on its page is reported; one followed by its text is not."""
    foot = "\n                 Page 14 of 28\n\f"
    heading = "4.3    Finite-barrier topological metastability\n"
    assert latex.stranded_headings("Some text.\n" + heading + foot) == ["page 1: " + heading.strip()]
    assert latex.stranded_headings(heading + "Theorem 4.4. Some text.\n" + foot) == []
    assert latex.stranded_headings("Some text.\n  2   L            2L\n" + foot) == []


def test_a_heading_that_breaks_a_word_with_a_hyphen_is_found():
    """A numbered heading whose line ends in a broken word is reported; whole headings and running text are not."""
    page = ("7     Research Annex: Open Obstructions Towards Fundamental Phys-\n      ics\n"
            "4.3    Finite-barrier topological metastability\n"
            "A     Proof of the second-variation formula\n"
            "A Lagrangian law needs a kinetic energy, which is an added struc-\n"
            "2 Then the circle is a strict local min-\n")
    assert latex.hyphenated_headings(page) == [
        "page 1: 7     Research Annex: Open Obstructions Towards Fundamental Phys-"]
    assert latex.hyphenated_headings("A.2    Differentiating the ordered double integral\n") == []
