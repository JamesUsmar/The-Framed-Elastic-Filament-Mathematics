"""Tests of results/: it matches its manifest, and a fresh computation agrees with it."""
import pytest

from filament import results
from filament.paths import RESULTS, GuardError


def test_manifest_matches():
    """results/ is what its manifest records, and params/ has not changed since."""
    assert results.manifest_problems() == []


@pytest.mark.slow
def test_fresh_computation_agrees():
    """Recomputing every result gives the stored numbers (takes about ten seconds)."""
    assert results.check() == []


def test_edited_result_is_refused(tmp_path, monkeypatch):
    """A result file that differs from the manifest stops anything that reads it."""
    copy = tmp_path / "results"
    copy.mkdir()
    for f in RESULTS.iterdir():
        (copy / f.name).write_bytes(f.read_bytes())
    (copy / "circle.json").write_text((copy / "circle.json").read_text().replace("1.0", "1.5", 1))
    monkeypatch.setattr(results, "RESULTS", copy)
    with pytest.raises(GuardError):
        results.load("circle.json")
