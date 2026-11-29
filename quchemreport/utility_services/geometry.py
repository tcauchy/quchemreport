"""Geometric tools shared by several layers.

Moved here on 29/11/2026 (review step 4c): same_geometry was in quality_check_engine.conformity
and kabsch_rotation in visualization_engine.visu_mayavi, but data_enrichment.compute also needs
to know whether two logs share a geometry (single points of the Fukui functions, TD logs read
with the orbitals of the reference); geometric tools belong to utility_services, which every
layer may use. The functions are unchanged.
"""

import numpy as np

from quchemreport.utility_services.parameters import SAME_GEOMETRY_ATOL


def same_geometry(model_a, model_b, atol=SAME_GEOMETRY_ATOL):
    """Whether two models have the same atoms at the same Cartesian coordinates.

    The orientation counts: the grids computed from one log are drawn with the atoms of the
    other one, so a rotated copy of the geometry is not the same.

    Parameters
    ----------
    model_a, model_b : LogData
    atol : float, optional
        Tolerance on each coordinate (Angstrom).

    Returns
    -------
    bool
    """
    a = model_a.results.geometry.elements_3D_coords
    b = model_b.results.geometry.elements_3D_coords
    if a is None or b is None or model_a.molecule.atoms_Z != model_b.molecule.atoms_Z:
        return False
    a, b = np.array(a, dtype=float).reshape(-1, 3), np.array(b, dtype=float).reshape(-1, 3)
    return a.shape == b.shape and np.allclose(a, b, rtol=0, atol=atol)


def kabsch_rotation(source, target):
    """Rotation R (det +1) that best superimposes source on target, both (n, 3) and centred on
    their means: target - mean ~ (source - mean) @ R.T."""
    p = source - source.mean(axis=0)
    q = target - target.mean(axis=0)
    u, _, vt = np.linalg.svd(p.T @ q)
    d = np.sign(np.linalg.det(vt.T @ u.T)) or 1.0
    return vt.T @ np.diag([1.0, 1.0, d]) @ u.T
