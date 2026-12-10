"""Chirality from the geometry, not from the rotatory strengths (audit point A3, 06/12/2026).

chiroptics.compute_chirality: a log is chiroptical (CD / CPL spectra, magnetic transition dipoles,
dissymmetry factors) when its geometry is not superimposable on its mirror image (above
CHIRAL_MIRROR_RMSD, 0.015 A, the maintainer's choice) and one |R| is above CHIRAL_ROTATORY_STRENGTH.
Real logs: acetone with ORCA 6.1 is achiral within 3e-4 A, yet R reaches 4.2 (known error 1.14);
planar biphenyl, achiral within 8.4e-4 A, R up to 0.17 with Gaussian; twisted biphenyl (a chiral
conformation of an achiral compound) and HCFClBr are chiral (validation point_A3/FINDINGS.md).
"""
import contextlib
import io
from types import SimpleNamespace

import pytest

from quchemreport.data_enrichment import chiroptics
from quchemreport.report_generator.excited_states import chiroptical_note
from quchemreport.utility_services.parameters import CHIRAL_MIRROR_RMSD
from tests.helpers import read_steps


def computed(path, solver="gaussian", rot=None):
    """The fields of ComputedData that compute_chirality reads, for one log of tests/data."""
    m = read_steps(path, solver)[-1]
    return SimpleNamespace(
        metadata=SimpleNamespace(log_files=[path.split("/")[-1]]),
        molecule=SimpleNamespace(atoms_Z=[m.molecule.atoms_Z]),
        results=SimpleNamespace(geometry=SimpleNamespace(elements_3D_coords=[m.results.geometry.elements_3D_coords]),
                                excited_states=SimpleNamespace(et_rot=[rot if rot is not None else m.results.excited_states.et_rot])),
        derived=SimpleNamespace(excited_states=SimpleNamespace(mirror_distance=[None], chiroptical=[None],
                                                               largest_rotatory_strength=[None])))


def run(data):
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        chiroptics.compute_chirality(data)
    return out.getvalue()


@pytest.mark.parametrize("path, solver, chiral, distance", [
    ("gaussian/hcfclbr/TD.log", "gaussian", True, (1.0, 2.0)),
    ("gaussian/biphenyl/TD.log", "gaussian", True, (0.5, 2.0)),         # chiral conformation of an achiral compound
    ("gaussian/biphenyl/TD_PLANAR.log", "gaussian", False, (1e-4, 2e-3)),
    ("orca6/acetone_soc/OPT_ES1.out", "orca", False, (1e-4, 1e-3)),
    ("gaussian/h2co/TD.log", "gaussian", False, (0.0, 1e-6)),
])
def test_chirality_from_the_geometry(path, solver, chiral, distance):
    data = computed(path, solver)
    out = run(data)
    d = data.derived.excited_states.mirror_distance[0]
    assert distance[0] <= d <= distance[1] or (chiral and d == float("inf"))
    assert data.derived.excited_states.chiroptical[0] is chiral
    if not chiral and max(abs(r) for r in data.results.excited_states.et_rot[0]) > 1e-3:
        assert "numerical noise of the program" in out                # acetone ORCA, planar biphenyl


def test_noise_of_an_achiral_geometry_is_explained_in_the_report():
    data = computed("orca6/acetone_soc/OPT_ES1.out", "orca")
    run(data)
    note = chiroptical_note(data, 0, "circularly polarized luminescence", "OPT_ES1.out")
    assert "superimposable on its mirror image" in note and "numerical noise" in note and "up to 4.2" in note


def test_chiral_geometry_with_a_flat_spectrum_is_not_drawn():
    # the maintainer's decision: a flat CD is replaced by a sentence (the R are in the table)
    data = computed("gaussian/hcfclbr/TD.log", rot=[1e-4, -5e-4, 2e-4])
    run(data)
    assert data.derived.excited_states.mirror_distance[0] > CHIRAL_MIRROR_RMSD
    assert data.derived.excited_states.chiroptical[0] is False
    assert "would be flat" in chiroptical_note(data, 0, "circular dichroism", "TD.log")


def test_largest_rotatory_strength_is_stored():
    """compute_chirality stores max |R| of each log (ComputedData), quoted by chiroptical_note; computed
    by the report until 10/12/2026 (audit point E1). HCFClBr, Gaussian 09: |R| of the log."""
    data = computed("gaussian/hcfclbr/TD.log")
    run(data)
    rot = data.results.excited_states.et_rot[0]
    assert data.derived.excited_states.largest_rotatory_strength[0] == max(abs(r) for r in rot) > 1.0
