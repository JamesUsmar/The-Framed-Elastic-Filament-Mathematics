"""The sentence of Remark 4.2 on the buckled shapes, held to the author's words and to the runs it reports.

The author signed the sentence off as written on 21 December 2026 (row S1 of ``registers/decisions.csv``). These
tests stop a change to its words without a new sign-off, and stop it from staying in the paper if the results of the
exploration it reports (``explorations/2026-12-20-buckled-shapes/``) stop saying what it says: that the circle with
Lk = 2 gives way suddenly at the upper end of its window, and that the energy falls from it to a loop in which part,
not all, of the twist has become writhe. They read the result files and need no JAX.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SECTION = ROOT / "paper" / "sections" / "04-stability.tex"
RESULTS = ROOT / "explorations" / "2026-12-20-buckled-shapes"
SENTENCE = (
    "A numerical exploration of a discretisation of $F_C$ at these coefficients, which is a computation and not a "
    "proof, finds this pattern for $X_*^{(2)}$: it loses stability abruptly at the upper end of its window, and "
    "lowering the energy from it beyond that end leads towards a figure-of-eight loop in which part of the twist has "
    "become writhe (\\texttt{explorations/\\allowbreak buckled\\_shapes.py} in the code that builds this paper)."
)
LK2_CASES = ("lk2_lambda20_aex0_moden2", "lk2_lambda20_aex0.02_moden2", "lk2_lambda25_aex0.04_moden2")


def test_sentence_is_the_signed_off_one():
    """Remark 4.2 prints the sentence word for word, once, after the sentence on the law of motion."""
    text = SECTION.read_text(encoding="utf-8")
    assert text.count(SENTENCE) == 1
    assert text.index("which $F_C$ does not fix (Section~\\ref{sec:obs_dynamics}).") < text.index(SENTENCE)


def test_a_changed_word_is_caught():
    """The comparison above fails on a one-word change, so it is not vacuous."""
    changed = SENTENCE.replace("abruptly", "gradually")
    assert changed != SENTENCE and changed not in SECTION.read_text(encoding="utf-8")


def test_the_script_it_names_exists():
    """The path the sentence prints is a file of the repository."""
    assert (ROOT / "explorations" / "buckled_shapes.py").is_file()


def test_the_loss_is_abrupt_at_every_repulsion_run():
    """At every alpha_ex run, the branch leaving the upper edge bends back into the window (a subcritical onset)."""
    onset = json.loads((RESULTS / "onset.json").read_text(encoding="utf-8"))
    runs = {key: value for key, value in onset.items() if not key.startswith("_")}
    assert runs, "onset.json holds no run"
    for key, run in runs.items():
        assert run["coefficient_dlambda_over_amplitude_squared"] < 0, key
        assert run["gives_way"].startswith("suddenly"), key


@pytest.mark.parametrize("case", LK2_CASES)
def test_the_energy_falls_to_a_loop_with_part_of_the_twist_as_writhe(case):
    """From the unstable Lk = 2 circle the energy falls, Lk stays 2, and the writhe is a part of it, neither 0 nor 2."""
    run = json.loads((RESULTS / "descents.json").read_text(encoding="utf-8"))[case]
    assert run["energy"] < run["circle_energy"]
    assert abs(run["Wr_plus_Tw"] - 2) < 0.05
    assert 0.5 < run["Wr"] < 1.5
