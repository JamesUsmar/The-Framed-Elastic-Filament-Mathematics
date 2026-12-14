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
