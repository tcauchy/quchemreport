"""Every number of the report in <name>_results.json (audit point B2, the maintainer's decisions of 08/12/2026:
units in the names of the keys, schema "0.1 (draft)", written by default)."""
import json
import math

import numpy as np

from quchemreport.report_generator import export_json
from quchemreport.utility_services.computed_data import MEPExtremum, init_computed_data
from quchemreport.utility_services.units import KCAL_MOL_PER_HARTREE, PM_PER_BOHR


def computed():
    cd = init_computed_data(1)
    cd.metadata.log_files = ["TD.log"]
    cd.metadata.ref_log_file_idx = 0
    cd.comp_details.general.package = "gaussian"
    cd.molecule.formula = "CH2O"
    cd.molecule.charges = [0]
    cd.results.geometry.elements_3D_coords = [[0.0, 0.0, 0.0, 0.0, 0.0, 1.2]]
    cd.results.wavefunction.total_molecular_energy = [-114.2]
    cd.results.excited_states.et_energies = [[33102.6]]
    cd.results.excited_states.et_oscs = [[float("nan")]]
    cd.derived.excited_states.selected_indices = [[0]]
    cd.derived.wavefunction.MEP_maps.surface_extrema = [MEPExtremum("min", -0.05, [0, 0, 2.0], 1, 1.5, [0, 0, 1.0],
                                                                    0.01, 1, 1)]
    return cd


def test_content_and_units():
    data = export_json.results(computed(), warnings=["a warning"])
    assert data["schema_version"] == "0.1 (draft)"
    assert data["molecule"]["geometry_angstrom"] == [[0.0, 0.0, 0.0], [0.0, 0.0, 1.2]]
    state = data["logs"][0]["excited_states"][0]
    assert state["number"] == 1 and state["energy_cm1"] == 33102.6
    assert math.isclose(state["energy_eV"], 4.1042, abs_tol=1e-4)        # H2CO S1, as printed by Gaussian
    assert math.isclose(state["wavelength_nm"], 1e7 / 33102.6)
    assert state["oscillator_strength"] is None                           # NaN -> null
    assert state["selected"] is True
    ext = data["mep_extrema"][0]
    assert ext["nearest_atom"] == 2                                       # numbered from 1
    assert math.isclose(ext["value_kcal_mol"], -0.05 * KCAL_MOL_PER_HARTREE)
    assert math.isclose(ext["distance_pm"], 1.5 * PM_PER_BOHR)
    assert data["warnings"] == ["a warning"]


def test_written_file_is_strict_json(tmp_path):
    cd = computed()
    cd.metadata.output_dir = str(tmp_path)
    path = export_json.write_results_json(cd, "h2co", warnings=[])
    with open(path) as fd:
        text = fd.read()
    assert "NaN" not in text and json.loads(text)["molecule"]["formula"] == "CH2O"
    assert path.endswith("h2co_results.json")


def test_numpy_values_become_plain():
    assert export_json._plain({"a": np.float64(1.5), "b": np.array([1, 2]), "c": np.nan}) == {"a": 1.5, "b": [1, 2], "c": None}
