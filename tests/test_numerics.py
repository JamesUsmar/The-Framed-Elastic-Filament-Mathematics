"""Tests of the numerical core: the closed forms against independent values, and the guards that stop bad input."""
import math

import numpy as np
import pytest

from filament import barrier, circle, hessian
from filament.paths import GuardError

C = circle.Coefficients(0.5, 0.5, 0.5)


def test_circle_lk0_is_unit_circle():
    """At Lk = 0 the circle has R = 1, r0 = 1 and energy 2 pi (alpha_T + alpha_K) = 2 pi."""
    assert circle.equilibrium(C, 0, 20.0) == (1.0, 1.0)
    assert math.isclose(circle.energy(C, 0, 20.0), 2 * math.pi)


def test_existence_thresholds_are_exact():
    """disc = 0 at lambda = 12 alpha_T alpha_theta^2 Lk^4 / B^2: 1.5, 3.84 and 4.86 for Lk = 1, 2, 3."""
    assert [round(circle.existence_threshold(C, lk), 12) for lk in (1, 2, 3)] == [1.5, 3.84, 4.86]


def test_missing_branch_is_refused():
    """Below the threshold there is no circle, and the guard says so instead of returning a complex number."""
    with pytest.raises(GuardError):
        circle.equilibrium(C, 2, 3.0)


def test_lk0_schur_eigenvalue_is_nine_pi():
    """The least n = 2 Schur eigenvalue at Lk = 0 is 9 pi; the Richardson step brings the discretisation to it."""
    value = np.linalg.eigvalsh(hessian.schur(hessian.mode_hessian(hessian.Grid(64), C, 2, 0, 20.0))).min()
    assert abs(value - 9 * math.pi) < 1e-6


def test_window_edges_agree_with_full_hessian():
    """The Lk = 2 window from criteria (18) and (19) is the window from the discretised Hessian."""
    grid = hessian.Grid(64)
    low = circle.eckhaus_edge(C, 2, 3.85, 6.0)
    high = circle.michell_edge(C, 2, 5.0, 10.0)
    assert abs(hessian.schur(hessian.mode_hessian(grid, C, 1, 2, low))[4, 4]) < 1e-5
    assert abs(np.linalg.eigvalsh(hessian.schur(hessian.mode_hessian(grid, C, 2, 2, high))[:4, :4]).min()) < 1e-5


def test_non_critical_circle_is_refused():
    """A circle that is not an equilibrium stops the Hessian code."""
    grid = hessian.Grid(32)
    with pytest.raises(GuardError):
        hessian.circle_is_critical(grid, circle.Coefficients(0.5, 0.5, 0.5), 1, 20.0, tolerance=-1.0)


def test_lower_bound_cases():
    """The three cases of the proof of Theorem 4.4 at L_c = 2, in closed form where they have one."""
    b = barrier.lower_bound(C, 20.0, 2.0)
    assert math.isclose(b["case1"], (2 - 2 * math.pi) ** 2 / 4)
    assert math.isclose(b["case2"], 4 / 3 * math.sqrt(10))
    r = b["case3_r"]
    assert math.isclose(barrier.bogomolnyi(C, 20.0, r), barrier.potential(20.0, 2.0, r), rel_tol=1e-12)
    assert b["at_cutoff"] == b["case3"]
    assert b["optimum"] > b["at_cutoff"]


def test_geometric_excess_closed_form():
    """Delta_geom(L) = (L - 2 pi)^2 / (2L) at alpha_T = alpha_K = 1/2."""
    for length in (0.5, 2.0, 6.0, 12.0):
        assert math.isclose(barrier.geometric_excess(C, length), (length - 2 * math.pi) ** 2 / (2 * length))


def test_lambda_sur_and_real_coefficients():
    """With real coefficients the least ratio is half of equation (24): the convention of open decision F15."""
    for lk in (0, 1):
        ratio = hessian.fixed_modulus_ratio(hessian.Grid(64), C, 2, lk)
        assert abs(ratio - circle.lambda_sur(C, lk) / 2) < 1e-6
