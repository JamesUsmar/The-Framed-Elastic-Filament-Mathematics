"""The checks supplied with the review of 19 December 2026 pass, and they stop when their input is altered.

What it is for: keeps `proofs/review-2026-12-19/checks/` honest. It runs the four checks through `run_all.py` and
compares with the archived records, then shows the guard on `path.json` (a hash of its bytes) by changing one vertex in a
copy and expecting a non-zero exit status.
Reads: `proofs/review-2026-12-19/checks/`. Writes: a temporary copy only. Run by `python -m pytest`.
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

CHECKS = Path(__file__).resolve().parent.parent / "proofs" / "review-2026-12-19" / "checks"


def _run(script: Path) -> subprocess.CompletedProcess:
    """Run one script in its own folder and return the finished process."""
    return subprocess.run([sys.executable, str(script)], cwd=script.parent, capture_output=True, text=True)


def test_all_four_checks_pass_and_match_the_archive():
    done = _run(CHECKS / "run_all.py")
    assert done.returncode == 0, done.stderr
    summary = json.loads(done.stdout)
    assert summary["status"] == "PASS"
    assert summary["symbolic_identities"] == 12 and summary["matched_positive_integers"] == 28
    assert summary["numerical_cases"] == 136
    assert 1.6419 < summary["display_only"]["lower"] and summary["display_only"]["upper"] < 2.447613


def test_the_certificate_stops_on_an_altered_path(tmp_path):
    copy = tmp_path / "checks"
    shutil.copytree(CHECKS, copy)
    path = copy / "path.json"
    data = json.loads(path.read_text())
    data["vertices"][1]["radius"] += 1
    path.write_text(json.dumps(data, indent=2))
    done = _run(copy / "certificate.py")
    assert done.returncode != 0 and "wrong fixed path bytes" in done.stderr
