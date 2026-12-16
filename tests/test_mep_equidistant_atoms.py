"""MEP extremum equidistant from several atoms: all of them are its nearest atoms (known error 1.15, fixed
15/12/2026; Thomas Cauchy: list them all, within half a grid step, a list in the JSON file).

The positive belt at the waist of O2 is equidistant from both O atoms; np.argmin took one of them by the last
bits of the coordinates. Real log gaussian/o2/OPT.log (snapshot o2_g09), translated by 1e-10 bohr along the
vectors of seeds 0 and 2 of the study (studies/2026-12-06-audits/known_error_1_15, job 63397): before the fix the
ring maximum was given O N°2 and O N°1; after, both O atoms in both runs. A translation changes no physical
value, only the last bits of where the molecule falls on the grid.

Run (see tests/README.md): tests/run_tests.sh -k equidistant
"""
import contextlib
import io

import numpy as np
import pytest

from quchemreport.data_enrichment import electrostatic_potential, mep_surface
from quchemreport.data_enrichment.wavefunction import _view_and_centre
from quchemreport.utility_services import units
from quchemreport.utility_services.parameters import GRID_STEP
from tests.helpers import read_steps


@pytest.mark.parametrize("seed", [0, 2])                  # O N°2 and O N°1 before the fix
def test_waist_maximum_of_o2_has_both_oxygens(seed):
    model = read_steps("gaussian/o2/OPT.log")[-1]
    v = np.random.default_rng(seed).normal(size=3)
    v *= 1e-10 / np.linalg.norm(v)                         # bohr, as in study.py
    xyz = np.asarray(model.results.geometry.elements_3D_coords, dtype=float).reshape(-1, 3) + v * units.ANGSTROM_PER_BOHR
    shape = np.shape(model.results.geometry.elements_3D_coords)
    model.results.geometry.elements_3D_coords = xyz.reshape(shape).tolist()
    coords = xyz / units.ANGSTROM_PER_BOHR
    with contextlib.redirect_stdout(io.StringIO()):
        rho, mep, X, Y, Z, _ = electrostatic_potential.MEP_on_grid(model, grid_step=GRID_STEP, nproc=4)
    extrema = mep_surface.merge_rings(
        mep_surface.mep_surface_extrema(rho, mep, X, Y, Z, coords, atoms_Z=list(model.molecule.atoms_Z)),
        coords, _view_and_centre(model)[2], tie=mep_surface.NEAREST_ATOM_TIE * float(X[1, 0, 0] - X[0, 0, 0]))
    waist = [e for e in extrema if e["kind"] == "max" and e.get("ring")]
    assert len(waist) == 1
    assert waist[0]["atoms"] == [0, 1] and waist[0]["atom"] == 0
    assert abs(waist[0]["value"] * units.KCAL_MOL_PER_HARTREE - 5.687) < 0.01


def test_nearest_atoms_tolerance():
    coords = [[0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [0.0, 3.0, 0.0]]
    assert mep_surface.nearest_atoms([2.0, 0.0, 0.0], coords, 0.0375)[0] == [0, 1]
    assert mep_surface.nearest_atoms([2.0, 0.0, 0.1], coords, 0.0375)[0] == [1]   # 0.1 bohr closer to atom 1
    atoms, distance = mep_surface.nearest_atoms([2.0, 0.0, 0.0], coords, 0.0)
    assert atoms == [0, 1] and np.isclose(distance, np.sqrt(5.0))                  # exact tie
