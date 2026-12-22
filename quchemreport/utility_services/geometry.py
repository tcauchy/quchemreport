"""Geometric tools shared by several layers.

Moved here on 29/11/2026 (review step 4c): same_geometry was in quality_check_engine.conformity
and kabsch_rotation in visualization_engine.scene_3d, but data_enrichment.compute also needs
to know whether two logs share a geometry (single points of the Fukui functions; TD logs, whose own orbitals are
used only at the geometry of the reference, data_enrichment.excited_states._td_orbitals); geometric tools belong to utility_services, which every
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
    their means: target - mean ~ (source - mean) @ R.T.

    References
    ----------
    .. [1] W. Kabsch, Acta Cryst. A 1976, 32, 922, doi:10.1107/S0567739476001873.
    .. [2] W. Kabsch, Acta Cryst. A 1978, 34, 827, doi:10.1107/S0567739478001680 (the best orthogonal
       matrix can be a reflection: the sign of the determinant gives the proper rotation, as here).
    """
    p = source - source.mean(axis=0)
    q = target - target.mean(axis=0)
    u, _, vt = np.linalg.svd(p.T @ q)
    d = np.sign(np.linalg.det(vt.T @ u.T)) or 1.0
    return vt.T @ np.diag([1.0, 1.0, d]) @ u.T


def superposition_rmsd(source, target, mirror=False):
    """RMSD (Angstrom) of source on target after their best superposition, atoms in the same order.

    The superposition is a translation and a proper rotation (kabsch_rotation, det +1): the
    orientation does not count, but a mirror image is not superimposable on a chiral geometry.
    With ``mirror``, the mirror image of source (z -> -z) is superimposed instead, which gives
    the best improper superposition: a small value then means that source is the other
    enantiomer of target (conformity.check_same_conformer).

    Parameters
    ----------
    source, target : array_like, (n, 3)
    mirror : bool, optional

    Returns
    -------
    float
    """
    p = np.asarray(source, dtype=float).reshape(-1, 3) * ([1.0, 1.0, -1.0] if mirror else 1.0)
    q = np.asarray(target, dtype=float).reshape(-1, 3)
    rotation = kabsch_rotation(p, q)
    p, q = p - p.mean(axis=0), q - q.mean(axis=0)
    return float(np.sqrt(((p @ rotation.T - q) ** 2).sum(axis=1).mean()))
