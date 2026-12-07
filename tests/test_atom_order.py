"""Atoms of the same conformer listed in another order are put in the order of the reference
(utility_services.atom_order, scanlog.align_atom_order; audit point A2, 06/12/2026, the
maintainer's decision: reorder rather than ask for the calculations again).

Real g09 D.01 logs of tests/data computed with the atoms in another order (validation point_A2):
once reordered, every field of the parsed model must equal that of the log computed in the order of
the reference, up to the noise of two SCF runs: a per-atom field left out fails the comparison.
"""
import contextlib
import io
import math
import os
import tempfile

import numpy as np
import pytest
import yaml

from quchemreport.config.config import Config
from quchemreport.data_enrichment import conceptual_dft
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.quality_check_engine import conformity
from quchemreport.utility_services.atom_order import atom_permutation, reorder_atoms
from tests.helpers import read_steps, report_config

# Fields that differ between two runs for reasons other than the atom order
NOT_COMPARED = {
    "metadata.log_file",                          # file names
    "results.wavefunction.SCF_values",            # TD/FREQ start from guess=read: no SCF values
    "results.wavefunction.MO_coefs",              # sign of each MO: compared through the density
    "results.freq.vibration_disp",                # sign of each mode: compared up to the sign
}


def differences(a, b, path=""):
    """Paths where two model dumps differ (numbers: 1e-3 absolute or 1e-4 relative, the noise of
    two SCF runs printed with 4 to 6 decimals)."""
    if path in NOT_COMPARED:
        return []
    if isinstance(a, dict) and isinstance(b, dict):
        return [d for k in sorted(set(a) | set(b)) for d in differences(a.get(k), b.get(k), f"{path}.{k}".strip("."))]
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            return [f"{path}: length {len(a)} != {len(b)}"]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in differences(x, y, f"{path}[{i}]")]
    if isinstance(a, float) and isinstance(b, (int, float)) or isinstance(b, float) and isinstance(a, (int, float)):
        return [] if math.isclose(a, b, rel_tol=1e-4, abs_tol=1e-3) else [f"{path}: {a} != {b}"]
    return [] if a == b else [f"{path}: {str(a)[:60]} != {str(b)[:60]}"]


def density(model):
    """Occupied density matrix in the AO basis (independent of the sign of each MO)."""
    c = np.array(model.results.wavefunction.MO_coefs)[0]
    n = model.results.wavefunction.homo_indexes[0] + 1
    return c[:n].T @ c[:n]


def reordered(path_ref, path_other, step=0):
    ref, other = read_steps(path_ref)[step], read_steps(path_other)[step]
    perm = atom_permutation(ref.molecule.atoms_Z, ref.results.geometry.elements_3D_coords,
                            other.molecule.atoms_Z, other.results.geometry.elements_3D_coords)
    assert perm is not None
    before = differences(ref.model_dump(), other.model_dump())
    reorder_atoms(other, perm)
    return ref, other, before


# ---------------------------------------------------------------- every field, real logs

def test_td_with_permuted_atoms_equals_td_once_reordered():
    ref, other, before = reordered("gaussian/hcfclbr/TD.log", "gaussian/hcfclbr/TD_permuted.log")
    assert any(d.startswith("molecule.atoms_Z") for d in before)          # the logs did differ
    assert differences(ref.model_dump(), other.model_dump()) == []
    assert ref.comp_details.general.basis_set_md5 == other.comp_details.general.basis_set_md5
    assert np.abs(density(ref) - density(other)).max() < 1e-4             # coefficients printed to 1e-5


def test_freq_with_permuted_atoms_equals_freq_once_reordered():
    ref, other, _ = reordered("gaussian/hcfclbr/FREQ.log", "gaussian/hcfclbr/FREQ_permuted.log")
    assert differences(ref.model_dump(), other.model_dump()) == []
    for a, b in zip(ref.results.freq.vibration_disp, other.results.freq.vibration_disp):
        a, b = np.array(a), np.array(b)
        assert min(np.abs(a - b).max(), np.abs(a + b).max()) < 2e-2       # displacements printed to 0.01


def test_hirshfeld_and_cm5_charges_follow_the_atoms():
    ref, other, _ = reordered("gaussian/solvent/SP_SMD.log", "gaussian/solvent/SP_SMD_permuted.log")
    assert differences(ref.model_dump(), other.model_dump()) == []
    assert other.results.wavefunction.CM5_partial_charges is not None


def test_ecp_core_electrons_basis_and_orbitals_follow_the_atoms():
    # SP_permuted is a single point at the last geometry of OPT, in another orientation
    ref, other = read_steps("gaussian/ch3i/OPT.log")[-1], read_steps("gaussian/ch3i/SP_permuted.log")[0]
    perm = atom_permutation(ref.molecule.atoms_Z, ref.results.geometry.elements_3D_coords,
                            other.molecule.atoms_Z, other.results.geometry.elements_3D_coords)
    reorder_atoms(other, perm)
    g, h = ref.comp_details.general, other.comp_details.general
    assert h.core_electrons_per_atoms == g.core_electrons_per_atoms and 46 in g.core_electrons_per_atoms
    assert (h.basis_set_md5, h.ao_names) == (g.basis_set_md5, g.ao_names)
    assert np.allclose(other.results.wavefunction.Mulliken_partial_charges,
                       ref.results.wavefunction.Mulliken_partial_charges, atol=1e-3)


# ---------------------------------------------------------------- matching

def test_no_matching_for_another_conformer_or_the_mirror_image():
    from tests.test_same_conformer import xyz
    atoms, a = xyz("butanediol_conformer_a.xyz")
    _, b = xyz("butanediol_conformer_b.xyz")
    assert atom_permutation(atoms, a, atoms, b) is None
    assert atom_permutation(atoms, a, atoms, a * [1.0, 1.0, -1.0]) is None
    assert atom_permutation(atoms, a, atoms[::-1], a[::-1]) == list(range(len(atoms)))[::-1]


def test_equivalent_atoms_renumbered_are_the_same_conformer():
    # the hydrogens of the methyl group of 1,3-butanediol listed in another order
    from tests.test_same_conformer import xyz
    atoms, a = xyz("butanediol_conformer_a.xyz")
    methyl_h = [i for i in range(len(atoms)) if atoms[i] == 1][:3]
    order = list(range(len(atoms)))
    order[methyl_h[0]], order[methyl_h[1]] = order[methyl_h[1]], order[methyl_h[0]]
    perm = atom_permutation(atoms, a, [atoms[i] for i in order], a[order])
    assert perm is not None


# ---------------------------------------------------------------- in a report

def models(entries):
    cfg = report_config(entries)
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()), \
            contextlib.redirect_stderr(io.StringIO()) as err:
        data = process_logfile_list(Config(**yaml.safe_load(yaml.safe_dump(cfg))), log_storage_path=tmp)[1]
    return data, err.getvalue()


def test_condensed_fukui_with_a_permuted_ion_are_right():
    opt = {"path": "gaussian/h2co/OPT.log", "type": ["opt"], "reference": True}
    right, _ = models([opt, {"path": "gaussian/h2co/SPplus.log", "type": ["sp"]}])
    permuted, err = models([opt, {"path": "gaussian/h2co/SPplus_permuted.log", "type": ["sp"]}])
    assert "the atoms of SPplus_permuted" in err and "are put in the order of OPT" in err
    with contextlib.redirect_stdout(io.StringIO()):
        expected = conceptual_dft.CDFT_plus_indices(right[-2], right[-1])
        found = conceptual_dft.CDFT_plus_indices(permuted[-2], permuted[-1])
    assert np.allclose(found[1], expected[1], atol=1e-4)                  # O -0.4436, not -0.7188
    conformity.check_same_conformer(permuted)                             # no stop


def test_logs_in_the_reference_order_are_not_touched():
    data, err = models([{"path": "gaussian/hcfclbr/OPT.log", "type": ["opt"], "reference": True},
                        {"path": "gaussian/hcfclbr/TD.log", "type": ["td"]}])
    assert "listed in another order" not in err
    alone, in_report = read_steps("gaussian/hcfclbr/TD.log")[0].model_dump(), data[-1].model_dump()
    for section in ("molecule", "results"):                               # comp_details: + YAML job type
        assert alone[section] == in_report[section]
    alone["comp_details"]["general"]["job_type"] = in_report["comp_details"]["general"]["job_type"]
    assert alone["comp_details"] == in_report["comp_details"]


def test_mirror_image_is_not_reordered_and_stops():
    data, _ = models([{"path": "gaussian/hcfclbr/OPT.log", "type": ["opt"], "reference": True},
                      {"path": "gaussian/hcfclbr/TD_mirror.log", "type": ["td"]}])
    with pytest.raises(conformity.ConformityError, match="mirror image"):
        conformity.check_same_conformer(data)


# ---------------------------------------------------------------- matching of large molecules

@pytest.mark.parametrize("name", ["mol03", "mol10"])
def test_renumbered_large_geometry_is_matched_quickly(name):
    # 85 and 408 atoms: the enumeration of the graph automorphisms (0dda859) reached its cap of
    # 100000 numberings in 17 and 30 s (validation point_A3/measure_chirality.txt)
    import time
    from rdkit import Chem
    with open(os.path.join(os.path.dirname(__file__), "data", "geometries", f"{name}.xyz")) as fd:
        lines = fd.read().split("\n")
    rows = [line.split() for line in lines[2:2 + int(lines[0])]]
    z = [Chem.GetPeriodicTable().GetAtomicNumber(r[0]) for r in rows]
    x = np.array([[float(v) for v in r[1:4]] for r in rows])
    order = np.random.default_rng(6).permutation(len(z))
    start = time.time()
    perm = atom_permutation(z, x, [z[i] for i in order], x[order] @ np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]).T)
    assert time.time() - start < 5
    assert perm is not None and [z[order[p]] for p in perm] == z
