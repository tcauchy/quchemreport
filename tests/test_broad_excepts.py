"""Exceptions caught by name (review step 11, Thomas Cauchy's decisions of 06/12/2026).

Until then, "except Exception" (or a bare except) also caught the bugs of the program: the MEP
surface extrema and a POV-Ray picture were skipped with one line and no traceback, a failure of
RDKit and a bug looked the same. Now the expected failures keep their message, and a bug either
skips its part with its traceback (MEP extrema, POV-Ray: the VTK picture is kept) or stops the
program (RDKit). The bare excepts of the log reader are checked in
validation/revue_complete_20261128/point_excepts (every log of tests/data gives the same models).
"""
import types

import numpy as np
import pytest

from quchemreport.data_enrichment import electron_count, mep_surface, wavefunction
from quchemreport.utility_services import molecule_graph
from quchemreport.visualization_engine import povray


def _mep_maps():
    """compute_MEP_maps arguments with a 2x2x2 grid and the grid computation replaced."""
    maps = types.SimpleNamespace()
    computed = types.SimpleNamespace(derived=types.SimpleNamespace(
        wavefunction=types.SimpleNamespace(MEP_maps=maps), section_status=None))
    ref = types.SimpleNamespace(
        results=types.SimpleNamespace(geometry=types.SimpleNamespace(elements_3D_coords=[0.0, 0.0, 0.0])),
        molecule=types.SimpleNamespace(charge=0, atoms_Z=[1]))
    return computed, ref


def test_bug_in_the_mep_extrema_skips_them_with_the_traceback(monkeypatch, capsys):
    grid = np.zeros((2, 2, 2))
    monkeypatch.setattr(electron_count, "electron_count_error", lambda ref_data: None)
    monkeypatch.setattr(wavefunction, "compute_MEP_worker_direct",
                        lambda ref_data, nproc, step: (grid, grid, grid, grid, grid, "rho"))

    def bug(*args, **kwargs):
        raise KeyError("vertex")

    monkeypatch.setattr(mep_surface, "mep_surface_extrema", bug)
    computed, ref = _mep_maps()
    assert wavefunction.compute_MEP_maps(computed, ref, 2, 0.075) == "rho"      # the report goes on
    err = capsys.readouterr().err
    assert "Warning: the MEP surface extrema is skipped because of an unexpected error" in err
    assert "Traceback" in err and "KeyError: 'vertex'" in err
    # and the status of the section says so (audit point B3)
    [status] = computed.derived.section_status
    assert (status.section, status.status) == ("mep", "failed")


@pytest.mark.parametrize("failure, bug", [(RuntimeError("Parse Error"), False),
                                          (FileNotFoundError("povray"), False),
                                          (KeyError("mesh2"), True)])
def test_povray_failure_keeps_the_vtk_picture(monkeypatch, capsys, tmp_path, failure, bug):
    def export(*args, **kwargs):
        raise failure

    monkeypatch.setattr(povray, "export", export)
    monkeypatch.setattr(povray, "_warned", set())
    assert povray.save(None, str(tmp_path / "img-MO-homo.png"), (100, 100), "povray", 1) is False
    err = capsys.readouterr().err
    assert err.startswith("Warning: ")
    assert ("Traceback" in err) == bug
    assert ("is skipped because of an unexpected error" in err) == bug


def test_rdkit_failure_falls_back_but_a_bug_stops(monkeypatch):
    from rdkit.Chem import rdDetermineBonds
    coords = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]])

    def rdkit_failure(*args, **kwargs):
        raise ValueError("Explicit valence for atom # 0 is greater than permitted")

    monkeypatch.setattr(molecule_graph, "connectivity_molecule", rdkit_failure)
    assert molecule_graph.symmetry_classes([1, 1], coords) == [0, 1]     # one class per atom
    monkeypatch.undo()
    monkeypatch.setattr(rdDetermineBonds, "DetermineBondOrders", rdkit_failure)
    assert molecule_graph.identifiers([1, 1], coords).note                # no InChI, with the reason

    def bug(*args, **kwargs):
        raise NameError("bond_pairs")

    monkeypatch.setattr(rdDetermineBonds, "DetermineBondOrders", bug)
    with pytest.raises(NameError):
        molecule_graph.identifiers([1, 1], coords)
    monkeypatch.setattr(molecule_graph, "connectivity_molecule", bug)
    with pytest.raises(NameError):
        molecule_graph.symmetry_classes([1, 1], coords)
