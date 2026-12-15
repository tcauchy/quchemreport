"""R(velocity) and the dissymmetry factor g are computed in data_enrichment and stored in
ComputedData; the report reads them (review step 4d, 30/11/2026: every number is computed in
data_enrichment, the report only lays them out).
"""

import ast
from pathlib import Path

from quchemreport.data_enrichment import chiroptics, compute, excited_states
from quchemreport.utility_services.computed_data import init_computed_data


def test_velocity_rotatory_strengths_stored_for_every_log():
    data = init_computed_data(2)
    es = data.results.excited_states
    es.et_energies[0] = [30000.0, 40000.0]
    es.et_veldips[0] = [[0.1, 0.0, 0.2], [0.0, 0.3, 0.0]]
    es.et_magdips[0] = [[0.0, 0.5, 0.4], [0.2, 0.1, 0.0]]
    excited_states.compute_velocity_rotatory_strengths(data)
    stored = data.derived.excited_states.rotatory_strengths_velocity
    assert stored[0] == chiroptics.rotatory_strengths_velocity(es.et_energies[0], es.et_veldips[0], es.et_magdips[0])
    assert stored[1] is None                  # log without excited states


def test_dissymmetry_only_for_a_chiral_state():
    chiral = {"dipole": [0.1, 0.2, 0.0], "magnetic": [0.0, 0.1, 0.3]}
    excited_states.add_dissymmetry(chiral, [1.5, -2.0], 1, [1.4, -1.8], [[0.0, 0.1, 0.0], [0.2, 0.0, 0.1]],
                                   [30000.0, 40000.0])
    assert chiral["dissymmetry_length"] == chiroptics.dissymmetry_factor(-2.0, [0.1, 0.2, 0.0])
    assert chiral["dissymmetry_velocity"] == chiroptics.dissymmetry_factor_velocity(-1.8, [0.2, 0.0, 0.1], 40000.0)
    # without velocity dipoles: g(length) only
    alone = {"dipole": [0.1, 0.2, 0.0], "magnetic": [0.0, 0.1, 0.3]}
    excited_states.add_dissymmetry(alone, [1.5, -2.0], 1)
    assert alone["dissymmetry_velocity"] is None and alone["dissymmetry_length"] is not None
    achiral = {"dipole": [0.1, 0.2, 0.0], "magnetic": None}
    excited_states.add_dissymmetry(achiral, [1.5, -2.0], 1)
    assert "dissymmetry_length" not in achiral and "dissymmetry_velocity" not in achiral
    excited_states.add_dissymmetry(None, [1.5], 0)   # no transition density: nothing to do


def test_report_does_not_compute_them():
    """The report no longer imports the functions that compute R(velocity) and g (every module of
    report_generator: generate_report.py was split into section modules on 04/12/2026)."""
    package = Path(compute.__file__).resolve().parent.parent / "report_generator"
    imported = {alias.name for source in package.glob("*.py") for node in ast.walk(ast.parse(source.read_text()))
                if isinstance(node, ast.ImportFrom) for alias in node.names}
    assert not imported & {"rotatory_strengths_velocity", "dissymmetry_factor"}
