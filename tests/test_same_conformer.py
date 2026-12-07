"""Same conformer by superposition, not only by nuclear repulsion energy (audit point A2, 06/12/2026).

conformity.check_same_conformer superimposes every ground-state log on the first one by rotation
(geometry.superposition_rmsd) and stops on a mirror image (other enantiomer) or another conformer,
the maintainer's decision. Real logs (tests/data, validation point_A2): gaussian/hcfclbr/TD_mirror,
the TD of HCFClBr on the mirror image of OPT, passed the nuclear repulsion check with rotatory
strengths of opposite sign. Two distinct MMFF conformers of 1,3-butanediol (tests/data/geometries)
have the same nuclear repulsion energy within its tolerance, 0.35 A apart.
"""
import contextlib
import io
import os
from types import SimpleNamespace

import numpy as np
import pytest

from quchemreport.quality_check_engine import conformity
from quchemreport.utility_services.geometry import superposition_rmsd
from quchemreport.utility_services.parameters import SAME_CONFORMER_RMSD
from tests.helpers import read_steps

GEOMETRIES = os.path.join(os.path.dirname(__file__), "data", "geometries")
SYMBOL_Z = {"H": 1, "C": 6, "O": 8}


def xyz(name):
    with open(os.path.join(GEOMETRIES, name)) as fd:
        lines = fd.read().split("\n")
    rows = [line.split() for line in lines[2:2 + int(lines[0])]]
    return [SYMBOL_Z[r[0]] for r in rows], np.array([[float(v) for v in r[1:4]] for r in rows])


def model(path, job_type):
    """First step of a log of tests/data, with the job type the YAML file would give."""
    m = read_steps(path)[0] if job_type != "opt" else read_steps(path)[-1]
    m.comp_details.general.job_type = [job_type]
    return m


def fake(name, atoms_Z, coords, job_type="sp"):
    return SimpleNamespace(metadata=SimpleNamespace(log_file=name), molecule=SimpleNamespace(atoms_Z=atoms_Z),
                           comp_details=SimpleNamespace(general=SimpleNamespace(job_type=[job_type])),
                           results=SimpleNamespace(geometry=SimpleNamespace(elements_3D_coords=coords.tolist())))


def nre(atoms_Z, coords):
    z = np.array(atoms_Z, dtype=float)
    d = np.sqrt(((coords[:, None] - coords[None]) ** 2).sum(-1))
    iu = np.triu_indices(len(z), 1)
    return float((np.outer(z, z)[iu] / d[iu]).sum())


def check(models):
    data = conformity.extract_data_models(models)
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        conformity.check_nuclear_repulsion(data)


# ---------------------------------------------------------------- superposition

def test_rotated_copy_superimposes_and_mirror_image_does_not():
    _, coords = xyz("butanediol_conformer_a.xyz")
    rng = np.random.default_rng(1)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    q *= np.sign(np.linalg.det(q))                        # proper rotation
    rotated = coords @ q.T + [3.0, -1.0, 2.0]
    assert superposition_rmsd(rotated, coords) < 1e-10
    mirror = coords * [1.0, 1.0, -1.0]
    assert superposition_rmsd(mirror, coords) > 0.3       # chiral conformer: not superimposable
    assert superposition_rmsd(mirror, coords, mirror=True) < 1e-10


def test_butanediol_conformers_have_the_same_nre_but_are_apart():
    atoms_a, a = xyz("butanediol_conformer_a.xyz")
    atoms_b, b = xyz("butanediol_conformer_b.xyz")
    assert atoms_a == atoms_b
    assert conformity.same_nre(nre(atoms_a, a), nre(atoms_b, b))
    assert superposition_rmsd(b, a) > 0.3 and superposition_rmsd(b, a, mirror=True) > 0.3


def test_threshold_between_noise_and_conformers():
    _, coords = xyz("butanediol_conformer_a.xyz")
    assert superposition_rmsd(np.round(coords, 3), coords) < SAME_CONFORMER_RMSD / 10


# ---------------------------------------------------------------- the check

def test_other_conformer_with_the_same_nre_stops():
    atoms, a = xyz("butanediol_conformer_a.xyz")
    _, b = xyz("butanediol_conformer_b.xyz")
    with pytest.raises(conformity.ConformityError, match="not the same conformer: RMSD 0.7"):
        conformity.check_same_conformer([fake("a.log", atoms, a, "opt"), fake("b.log", atoms, b)])


def test_rotated_copy_passes():
    atoms, a = xyz("butanediol_conformer_a.xyz")
    rotated = a @ np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], dtype=float).T
    conformity.check_same_conformer([fake("a.log", atoms, a, "opt"), fake("b.log", atoms, rotated)])


def test_optimized_excited_states_are_left_out():
    atoms, a = xyz("butanediol_conformer_a.xyz")
    _, b = xyz("butanediol_conformer_b.xyz")
    conformity.check_same_conformer([fake("a.log", atoms, a, "opt"), fake("b.log", atoms, b, "opt_es")])


def test_real_logs_at_the_reference_geometry_pass():
    check([model("gaussian/hcfclbr/OPT.log", "opt"), model("gaussian/hcfclbr/TD.log", "td"),
           model("gaussian/hcfclbr/SPplus.log", "sp")])


def test_td_of_the_other_enantiomer_stops():
    models = [model("gaussian/hcfclbr/OPT.log", "opt"), model("gaussian/hcfclbr/TD_mirror.log", "td")]
    rot = [m.results.excited_states.et_rot for m in (model("gaussian/hcfclbr/TD.log", "td"), models[1])]
    # the CD of the other enantiomer (up to 4e-4 apart: TD started from guess=read, TD_mirror from scratch)
    assert np.allclose(rot[0], -np.array(rot[1]), atol=1e-3)
    with pytest.raises(conformity.ConformityError, match="mirror image of that of"):
        check(models)


def test_atoms_in_another_order_stop():
    # SPplus_permuted: the atoms of SPplus in another order (O H C H)
    with pytest.raises(conformity.ConformityError, match="not in the same order"):
        check([model("gaussian/h2co/OPT.log", "opt"), model("gaussian/h2co/SPplus_permuted.log", "sp")])
