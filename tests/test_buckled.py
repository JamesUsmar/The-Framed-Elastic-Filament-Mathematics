"""Tests of the discretised F_C of filament/buckled.py, used by the exploration of 20 December 2026.

They check the discretisation against the closed forms of Theorem 4.1 and make each guard of the module fail once.
They need JAX (requirements-explore.txt) and are skipped without it.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

jax = pytest.importorskip("jax")

from filament import buckled  # noqa: E402
from filament.buckled import BranchStopped, Model, Settings, discrete_circle, follow, linking, moebius  # noqa: E402
from filament.circle import Coefficients, energy  # noqa: E402
from filament.paths import GuardError  # noqa: E402

C = Coefficients(0.5, 0.5, 0.5)


@pytest.fixture(scope="module")
def model64():
    """The model on 64 vertices, compiled once."""
    return Model(Settings(C, n=64))


def test_moebius_energy_of_a_regular_polygon_is_four():
    """On the arcs through the midpoints a regular polygon is a round circle, so E_M = 4."""
    for n in (16, 64):
        a = 2 * np.pi * np.arange(n) / n
        x = np.stack([np.cos(a), np.sin(a), 0 * a], axis=1)
        assert abs(float(moebius(x)) - 4.0) < 1e-10


def test_moebius_energy_converges_at_second_order():
    """For a curve that is not round the differences between N, 2N and 4N fall by about four each time."""
    values = []
    for n in (64, 128, 256):
        a = 2 * np.pi * np.arange(n) / n
        x = np.stack([np.cos(a) * (1 + 0.3 * np.cos(2 * a)), np.sin(a) * (1 + 0.3 * np.cos(2 * a)),
                      0.4 * np.sin(3 * a)], axis=1)
        values.append(float(moebius(x)))
    ratio = (values[1] - values[0]) / (values[2] - values[1])
    assert 3.0 < ratio < 5.0


def test_circles_match_the_closed_form_and_their_stability(model64):
    """Energies within (2 pi / N)^2 of equation (16), Wr + Tw = Lk, and the downhill directions of Table 1."""
    for lk, expected in ((0, 0), (1, 0), (2, 2)):
        z = discrete_circle(model64, lk, 20.0)
        assert abs(float(model64.f(z, 20.0, 0.0)) / energy(C, lk, 20.0) - 1) < (2 * math.pi / 64) ** 2
        assert abs(linking(z, 64)[2] - lk) < 1e-9
        vals, _ = model64.reduced_spectrum(z, 20.0, 0.0)
        assert int(np.sum(vals < -1e-9)) == expected


def test_guard_stops_a_circle_far_from_the_closed_form(model64, monkeypatch):
    """discrete_circle stops when the closed form it is compared with is wrong."""
    true = buckled.equilibrium
    monkeypatch.setattr(buckled, "equilibrium", lambda c, lk, lam: (1.05 * true(c, lk, lam)[0], true(c, lk, lam)[1]))
    with pytest.raises(GuardError):
        discrete_circle(model64, 1, 20.0)


def test_guard_stops_newton_that_does_not_converge(model64):
    """newton stops when it has not reached its tolerance within its iterations."""
    z = buckled.circle_state(model64.st, 1, 2.0, 0.5)
    with pytest.raises(GuardError):
        buckled.newton(model64, z, 20.0, 0.0, max_iter=1)


def test_guard_stops_a_family_whose_linking_number_is_not_the_one_expected(model64):
    """follow stops when Wr + Tw is not the integer it was told to keep."""
    z = discrete_circle(model64, 2, 7.0)
    _, vecs = model64.reduced_spectrum(z, 7.0, 0.0)
    with pytest.raises(BranchStopped):
        follow(model64, z, 7.0, 0.0, "lam", vecs[:, 0], 0.05, 2, lambda p: False, 3, z)


def test_polygon_writhe_matches_a_fine_gauss_sum():
    """The exact writhe of a polygon agrees with a midpoint Gauss sum over the same polygon cut into fine pieces."""
    t = 2 * np.pi * np.arange(24) / 24
    x = np.stack([np.sin(t) + 2 * np.sin(2 * t), np.cos(t) - 2 * np.cos(2 * t), -np.sin(3 * t)], axis=1)
    fine = np.concatenate([x[i] + (x[(i + 1) % 24] - x[i]) * k / 30 for i in range(24) for k in [np.arange(30)[:, None]]])
    e = np.roll(fine, -1, axis=0) - fine
    m = fine + e / 2
    d = m[:, None, :] - m[None, :, :]
    r3 = np.sum(d ** 2, axis=2) ** 1.5
    np.fill_diagonal(r3, 1.0)
    w = np.sum(np.cross(e[:, None, :], e[None, :, :]) * d, axis=2) / r3
    np.fill_diagonal(w, 0.0)
    assert abs(buckled.polygon_writhe(x) - w.sum() / (4 * math.pi)) < 1e-3
