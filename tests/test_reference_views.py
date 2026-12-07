"""Points of view of the pictures of other geometries: those of the reference, turned by the
rotation that superimposes the reference on them (scene_3d.views_of, Kabsch).

Moved from tests/test_report_review_27.py (review of the acetone POV-Ray report, 27/11/2026) on 07/12/2026 (audit point E4: test files named after a review
split by feature); the tests are unchanged.
"""
import numpy as np
import pytest

from quchemreport.utility_services import geometry as geometry_tools
from tests.helpers import read_steps


def geometry(path, solver="gaussian"):
    m = read_steps(path, solver)[-1]
    xyz = np.asarray(m.results.geometry.elements_3D_coords, dtype=float).reshape(-1, 3)
    return xyz, m.molecule.connectivity.atom_pairs, m.molecule.atoms_Z


def rotation(axis, degrees):
    axis = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    a = np.radians(degrees)
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(a) * k + (1 - np.cos(a)) * k @ k


@pytest.fixture
def reference_views():
    from quchemreport.visualization_engine import scene_3d
    return scene_3d


def test_kabsch_rotation_recovers_a_rotation():
    from quchemreport.utility_services.geometry import kabsch_rotation
    xyz, _, _ = geometry("gaussian/h2co/OPT.log")
    rot = rotation([1, 2, 3], 70)
    moved = (xyz - xyz.mean(axis=0)) @ rot.T + [3.0, -1.0, 2.0]
    assert np.allclose(kabsch_rotation(xyz, moved), rot, atol=1e-8)
    assert np.isclose(np.linalg.det(kabsch_rotation(xyz, moved)), 1.0)


def test_rotated_geometry_is_seen_from_the_same_side(reference_views):
    """A geometry of the reference in another orientation gets the reference views turned with it."""
    xyz, pairs, Z = geometry("gaussian/h2co/OPT.log")
    from quchemreport.utility_services.settings import ImageSettings
    images = ImageSettings(reference=reference_views.reference_geometry(xyz, pairs, Z))
    ref = reference_views.views_of(xyz, pairs, Z, images=images)
    rot = rotation([0.3, -1, 0.5], 125)
    turned = reference_views.views_of(xyz @ rot.T + 1.5, pairs, Z, images=images)
    assert len(turned) == len(ref)
    for v, w in zip(ref, turned):
        assert np.allclose(rot @ v.direction, w.direction, atol=1e-8)
        assert np.allclose(rot @ v.up, w.up, atol=1e-8)


def test_excited_state_geometry_takes_the_reference_views(reference_views):
    """S1 of H2CO is pyramidal: its views are those of the reference turned by the Kabsch
    rotation (for acetone, its own views looked at it from another side)."""
    xyz, pairs, Z = geometry("gaussian/h2co/OPT.log")
    es, es_pairs, es_Z = geometry("gaussian/h2co/OPT_ES1.log")
    from quchemreport.utility_services.settings import ImageSettings
    images = ImageSettings(reference=reference_views.reference_geometry(xyz, pairs, Z))
    ref = reference_views.views_of(xyz, pairs, Z, images=images)[0]
    moved = reference_views.views_of(es, es_pairs, es_Z, images=images)[0]
    rot = geometry_tools.kabsch_rotation(xyz, es)
    assert np.allclose(moved.direction, rot @ ref.direction)
    # the view of the S1 geometry in the reference frame is the reference view
    assert np.allclose(moved.up, rot @ ref.up)


def test_other_molecule_keeps_its_own_views(reference_views):
    xyz, pairs, Z = geometry("gaussian/h2co/OPT.log")
    other, o_pairs, o_Z = geometry("gaussian/ch3x_mep/SP_CH3Cl.log")
    from quchemreport.utility_services.settings import ImageSettings
    own = reference_views.views_of(other, o_pairs, o_Z, ImageSettings())
    images = ImageSettings(reference=reference_views.reference_geometry(xyz, pairs, Z))
    again = reference_views.views_of(other, o_pairs, o_Z, images=images)
    assert all(np.allclose(a.direction, b.direction) for a, b in zip(own, again))
