"""Tests of the geometry the rendered figures share: the frame, linking, writhe and twist, and the guards."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "figures"))
import geometry  # noqa: E402


def wobbly(n: int = 400) -> np.ndarray:
    """A closed curve that leaves its plane, for the tests that need one."""
    phi = geometry.angles(n)
    return geometry.chart(1.0, 0.12 * np.cos(2 * phi), 0.25 * np.sin(2 * phi + 0.4) + 0.1 * np.cos(3 * phi), n=n)


def test_frame_is_right_handed_and_points_to_the_centre():
    """On a circle run through anticlockwise e1 = e2 x T points to the centre, e2 is vertical and e1 x e2 = T."""
    ring = geometry.circle(1.3, 64)
    unit, e1, e2 = geometry.paper_frame(ring)
    assert np.allclose(e1, -ring / 1.3, atol=1e-12)
    assert np.allclose(e2, [0.0, 0.0, 1.0], atol=1e-12)
    assert np.allclose(np.cross(e1, e2), unit, atol=1e-12)


@pytest.mark.parametrize("winds", [-1, 0, 1, 2, 3])
def test_a_field_that_turns_lk_times_has_linking_number_lk(winds):
    """theta = Lk phi on the circle has linking number Lk, and it is the usual Gauss linking number of the push-off."""
    ring = geometry.circle(1.0, 400)
    field = geometry.normal_field(ring, 1.0, winds * geometry.angles(400))
    geometry.require_normal(ring, field)
    assert abs(geometry.linking_number(ring, field) - winds) < 1e-3
    assert abs(geometry.gauss_linking(ring, ring + 0.05 * field) - winds) < 1e-3
    assert abs(geometry.twist(ring, field) - winds) < 1e-9 and abs(geometry.writhe(ring)) < 1e-9


def test_linking_is_writhe_plus_twist_off_the_plane():
    """Lk = Wr + Tw for a curve that leaves its plane, with Lk a whole number."""
    curve = wobbly()
    field = geometry.normal_field(curve, 1.0, geometry.angles(400))
    linking = geometry.require_linking(curve, field, 1)
    assert abs(linking - geometry.writhe(curve) - geometry.twist(curve, field)) < 5e-3


def test_mirror_frame_counts_in_its_own_sense(monkeypatch):
    """With the mirror-image frame e1 points outwards and theta = phi still counts as Lk = 1, the usual number being -1."""
    monkeypatch.setattr(geometry, "FRAME", "T x e2")
    ring = geometry.circle(1.0, 400)
    assert np.allclose(geometry.paper_frame(ring)[1], ring, atol=1e-12)
    field = geometry.normal_field(ring, 1.0, geometry.angles(400))
    assert abs(geometry.linking_number(ring, field) - 1) < 1e-3
    assert abs(geometry.gauss_linking(ring, ring + 0.05 * field) + 1) < 1e-3


def test_moebius_energy_of_a_circle_is_four():
    """The Moebius energy of a round circle is 4, whatever its radius, and it is larger off the circle."""
    assert abs(geometry.mobius_energy(geometry.circle(1.0, 400)) - 4) < 1e-3
    assert abs(geometry.mobius_energy(geometry.circle(2.7, 400)) - 4) < 1e-3
    assert geometry.mobius_energy(wobbly()) > 4.01


def test_covariant_derivative():
    """A field held fixed in the frame of the circle has no covariant derivative; one that turns Lk times has Lk r / R."""
    ring = geometry.circle(2.0, 256)
    still = geometry.normal_field(ring, 0.8, 0.7)
    assert np.abs(geometry.covariant_derivative(ring, still)).max() < 1e-10
    turning = geometry.normal_field(ring, 0.8, 3 * geometry.angles(256))
    rate = geometry.covariant_derivative(ring, turning)
    assert np.allclose(np.linalg.norm(rate, axis=1), 3 * 0.8 / 2.0, atol=1e-9)
    assert np.abs((rate * geometry.tangent(ring)[0]).sum(1)).max() < 1e-10


def test_length_and_curvature_of_a_circle():
    """A circle of radius R has length 2 pi R and curvature 1 / R."""
    ring = geometry.circle(1.7, 128)
    assert abs(geometry.length(ring) - 2 * np.pi * 1.7) < 1e-10
    assert np.allclose(np.linalg.norm(geometry.curvature(ring), axis=1), 1 / 1.7, atol=1e-10)


def test_guards_stop_what_is_not_so(monkeypatch):
    """Each guard refuses what it is there to refuse."""
    ring = geometry.circle(1.0, 128)
    field = geometry.normal_field(ring, 1.0, geometry.angles(128))
    with pytest.raises(geometry.GeometryError):
        geometry.require_curve(np.zeros((8, 3)))
    with pytest.raises(geometry.GeometryError):
        geometry.require_curve(np.full((64, 3), np.nan))
    with pytest.raises(geometry.GeometryError):
        geometry.require_normal(ring, geometry.tangent(ring)[0])
    with pytest.raises(geometry.GeometryError):
        geometry.require_linking(ring, field, 2)
    with pytest.raises(geometry.GeometryError):
        geometry.linking_number(ring, 0 * field)
    upright = np.stack([np.cos(geometry.angles(128)), 0 * geometry.angles(128), np.sin(geometry.angles(128))], axis=1)
    with pytest.raises(geometry.GeometryError):
        geometry.paper_frame(upright)
    monkeypatch.setattr(geometry, "FRAME", "left")
    with pytest.raises(geometry.GeometryError):
        geometry.paper_frame(ring)
