"""Tests of the numerical core: the closed forms against independent values, and the guards that stop bad input."""
import math

import numpy as np
import pytest

from filament import barrier, circle, hessian, minimality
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
    """With real coefficients the least ratio is half of equation (24): the convention that decision F15 settles."""
    for lk in (0, 1):
        ratio = hessian.fixed_modulus_ratio(hessian.Grid(64), C, 2, lk)
        assert abs(ratio - circle.lambda_sur(C, lk) / 2) < 1e-6


@pytest.mark.parametrize("lk, n", [(1, 2), (2, 2), (1, 3), (-1, 2), (0, 2), (1, 1)])
def test_frame_gives_the_signs_printed_in_theorem_4_1(lk, n):
    """With e1 = e2 x T the phase columns of the Hessian are those of the vectors v_c and v_s printed in the proof.

    The block (2 pi alpha_theta r0^2 / R)(v_c v_c^T + v_s v_s^T) is the only part of the second variation that involves
    the phase coefficients (d1, d2), so its last two columns are compared with the finite differences entry by entry.
    """
    radius, r0 = circle.equilibrium(C, lk, 20.0)
    fd = hessian.mode_hessian(hessian.Grid(64), C, n, lk, 20.0)
    v_c = np.array([-lk, 0, 0, n, 2 * lk / r0, 0, 0, n], dtype=float)
    v_s = np.array([0, -lk, -n, 0, 0, 2 * lk / r0, -n, 0], dtype=float)
    printed = 2 * math.pi * C.alpha_theta * r0 ** 2 / radius * (np.outer(v_c, v_c) + np.outer(v_s, v_s))
    assert np.abs(printed[:, 6:] - fd[:, 6:]).max() < 1e-6


def test_mirror_frame_would_be_caught():
    """The mirror-image frame e1 = T x e2 changes the sign of the entry between w and theta, which the test above sees."""
    radius, r0 = circle.equilibrium(C, 1, 20.0)
    fd = hessian.mode_hessian(hessian.Grid(64), C, 2, 1, 20.0)
    entry = 2 * math.pi * C.alpha_theta * r0 ** 2 / radius * 4      # the printed entry between b1 and d1 at n = 2
    assert abs(fd[2, 6] - entry) < 1e-6 and abs(fd[2, 6] + entry) > 1.0


@pytest.mark.parametrize("lk, n", [(1, 2), (-1, 2), (0, 3), (1, 5)])
def test_closed_form_block_agrees_with_finite_differences_entry_by_entry(lk, n):
    """The transcribed block H_n, in real coordinates, is the finite-difference Hessian, signs included."""
    fd = hessian.mode_hessian(hessian.Grid(64), C, n, lk, 20.0)
    closed = minimality.real_form(minimality.block(C, lk, 20.0, n))
    assert np.abs(closed - fd).max() < 2e-5 * max(1.0, np.abs(fd).max())
