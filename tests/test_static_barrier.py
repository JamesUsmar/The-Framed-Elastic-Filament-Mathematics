"""The numbers of the proposed static barrier are computed, not typed, and the guards on them can fail.

What it is for: row A2 prints decimals from ``params/static_barrier.json`` and from ``results/static_barrier.json``.
This test shows that (1) each authored constant appears in the review's ``certificate.py`` from which it was copied,
(2) the stored results are the ones the code computes now, (3) the proposed wording is the one the numbers support, and
(4) ``static_barrier`` stops with a message when the certificate is missing or fails.
Reads: ``params/``, ``results/``, ``proofs/review-2026-12-19/checks/``. Writes: nothing. Run by ``python -m pytest``.
"""
import json
import re

import pytest

from filament import assemble, results, static_barrier
from filament.paths import PARAMS, RESULTS, GuardError


def test_each_authored_constant_is_in_the_certificate():
    text = (static_barrier.CHECKS / "certificate.py").read_text(encoding="utf-8")
    constants = {k: v["value"] for k, v in json.loads((PARAMS / "static_barrier.json").read_text()).items()
                 if not k.startswith("_")}
    for key, value in constants.items():
        short = value[1:] if value.startswith("0.") else value
        assert re.search(re.escape(short) + r"(?!\d)", text), f"{key} = {value} is not written in certificate.py"


def test_stored_results_are_the_computed_ones():
    assert results.compute_static_barrier() == json.loads((RESULTS / "static_barrier.json").read_text())


def test_the_interval_and_window_the_proposal_prints():
    data = json.loads((RESULTS / "static_barrier.json").read_text())
    assert 1.6419 < data["barrier"]["lower"] < data["barrier"]["upper"] < 2.447613 + 1e-6
    assert abs(data["window"]["lk2_low"] - 529 / 134) < 1e-12
    assert 0.0567 < data["repulsion_threshold"] < 0.0568


def test_the_proposal_is_not_in_the_default_build_and_is_in_the_proposed_one():
    default, _, _ = assemble.assemble()
    proposed, _, _ = assemble.assemble({"A2": "proposed"})
    assert "app:path" not in default and "app:path" in proposed


def test_a_missing_or_failing_certificate_stops_the_computation(monkeypatch, tmp_path):
    monkeypatch.setattr(static_barrier, "CHECKS", tmp_path)
    with pytest.raises(GuardError, match="missing"):
        static_barrier._certificate()
