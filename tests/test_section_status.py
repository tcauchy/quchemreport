"""Status of each section of the report (data_enrichment.section_status, audit point B3, 08/12/2026)."""
import types

import pytest

from quchemreport.data_enrichment import section_status
from quchemreport.data_enrichment.compute_flags import ComputeFlags


def _computed():
    return types.SimpleNamespace(derived=types.SimpleNamespace(section_status=None))


def _config(thermo=True):
    frequencies = types.SimpleNamespace(thermo_data=thermo, IR_spectrum=False)
    return types.SimpleNamespace(output=types.SimpleNamespace(include=types.SimpleNamespace(frequencies=frequencies)))


def _statuses(computed):
    out = {}
    for s in computed.derived.section_status:
        out.setdefault(s.section, []).append((s.status, s.reason, s.log_file))
    return out


@pytest.fixture
def present(monkeypatch):
    """Sections whose results exist (the others have none); no incomplete amplitudes by default."""
    sections = set()
    monkeypatch.setattr(section_status, "_present", lambda cd, section: section in sections)
    monkeypatch.setattr(section_status, "_incomplete_amplitudes", lambda cd: [])
    monkeypatch.setattr(section_status, "_not_drawn", lambda cd, section: [])
    # no Gaussian full TD-DFT printed above the cutoffs (test_full_tddft_printing.py tests that rule)
    monkeypatch.setattr(section_status, "_printing_limits", lambda cd, flags: {})
    return sections


def test_mark_refuses_an_unknown_section_or_status():
    with pytest.raises(ValueError):
        section_status.mark(_computed(), "mep", "skipped")
    with pytest.raises(ValueError):
        section_status.mark(_computed(), "NMR", "computed")


def test_every_section_gets_one_status(present):
    present.update({"molecular_orbitals", "thermochemistry"})
    computed = _computed()
    flags = ComputeFlags(compute_MEP_maps=False)
    section_status.finalize(computed, flags, _config())
    statuses = _statuses(computed)
    assert set(statuses) == set(section_status.SECTIONS)
    assert statuses["molecular_orbitals"] == [("computed", None, None)]
    assert statuses["mep"] == [("not requested", None, None)]
    assert statuses["thermochemistry"] == [("computed", None, None)]
    # requested, nothing in the logs: the reason says what is missing
    assert statuses["excited_states"] == [("unavailable", "no excited state calculation", None)]


def test_thermochemistry_and_phosphorescence_follow_their_options(present):
    computed = _computed()
    section_status.finalize(computed, ComputeFlags(compute_optimized_ES_emission_spectrum=False),
                            _config(thermo=False))
    statuses = _statuses(computed)
    assert statuses["thermochemistry"] == [("not requested", None, None)]
    assert statuses["phosphorescence"] == [("not requested", None, None)]


def test_a_section_skipped_for_one_log_and_computed_for_another_keeps_both(present):
    present.add("nto")
    computed = _computed()
    section_status.mark(computed, "nto", "unavailable", "no excitation amplitudes in the log", "b.log")
    section_status.finalize(computed, ComputeFlags(), _config())
    assert _statuses(computed)["nto"] == [("unavailable", "no excitation amplitudes in the log", "b.log"),
                                          ("computed", None, None)]


def test_a_marked_section_without_results_keeps_its_reason_only(present):
    computed = _computed()
    section_status.mark(computed, "mep", "failed", "error in the MEP map")
    section_status.finalize(computed, ComputeFlags(), _config())
    assert _statuses(computed)["mep"] == [("failed", "error in the MEP map", None)]


def test_an_approximate_mark_is_not_doubled_by_computed(present):
    present.add("nto")
    computed = _computed()
    section_status.mark(computed, "nto", "approximate", "state 3: printed amplitudes incomplete", "a.log")
    section_status.finalize(computed, ComputeFlags(), _config())
    assert [s for s, _, _ in _statuses(computed)["nto"]] == ["approximate"]


def test_incomplete_amplitudes_make_the_excited_states_approximate(present, monkeypatch):
    present.add("excited_states")
    monkeypatch.setattr(section_status, "_incomplete_amplitudes", lambda cd: ["a.log: states 2, 5"])
    computed = _computed()
    section_status.finalize(computed, ComputeFlags(), _config())
    [(status, reason, _)] = _statuses(computed)["excited_states"]
    assert status == "approximate" and reason.endswith("a.log: states 2, 5")


def test_cd_spectrum_counts_only_where_it_is_drawn():
    """The CD spectrum of an achiral geometry is computed but not drawn (chiroptical_note): not 'computed'."""
    cd = types.SimpleNamespace(results=None, derived=types.SimpleNamespace(
        excited_states=types.SimpleNamespace(chiroptical=[False, True], CD_spectrum=[[1.0], None])))
    assert not section_status._present(cd, "cd_spectrum")
    cd.derived.excited_states.chiroptical = [True, True]
    assert section_status._present(cd, "cd_spectrum")


def test_table_of_the_report_and_json_export():
    from quchemreport.report_generator import export_json
    from quchemreport.report_generator.section_status import section_status_rows
    from quchemreport.utility_services.computed_data import init_computed_data
    cd = init_computed_data(1)
    cd.metadata.log_files = ["TD.log"]
    cd.metadata.ref_log_file_idx = 0
    section_status.mark(cd, "nto", "unavailable", "no excitation amplitudes in the log", "TD.log")
    section_status.mark(cd, "nto", "computed")
    section_status.mark(cd, "mep", "not requested")
    # order of the report (MEP before NTO), the title once per section, the log file before the reason
    assert section_status_rows(cd) == [
        ("Molecular electrostatic potential", "not requested", ""),
        ("Natural transition orbitals", "unavailable", "TD.log: no excitation amplitudes in the log"),
        ("", "computed", "")]
    assert export_json.results(cd)["section_status"][0] == {
        "section": "nto", "status": "unavailable", "reason": "no excitation amplitudes in the log",
        "log_file": "TD.log"}


def test_cd_spectrum_not_drawn_says_why(present, monkeypatch):
    """Formaldehyde: rotatory strengths of noise, geometry superimposable on its mirror image."""
    computed = types.SimpleNamespace(metadata=types.SimpleNamespace(log_files=["TD.log"]), derived=types.SimpleNamespace(
        section_status=None, excited_states=types.SimpleNamespace(CD_spectrum=[[0.0]], chiroptical=[False],
                                                                  mirror_distance=[0.0002])))
    monkeypatch.undo()
    monkeypatch.setattr(section_status, "_present", lambda cd, section: False)
    monkeypatch.setattr(section_status, "_incomplete_amplitudes", lambda cd: [])
    monkeypatch.setattr(section_status, "_printing_limits", lambda cd, flags: {})
    section_status.finalize(computed, ComputeFlags(compute_optimized_ES_CPL_spectrum=False), _config())
    [(status, reason, log_file)] = _statuses(computed)["cd_spectrum"]
    assert status == "unavailable" and log_file == "TD.log"
    assert reason.startswith("achiral in this geometry (superimposable on its mirror image within 0.02 pm")


@pytest.mark.parametrize("available", [None, "f_plus", "f_minus", "dual_descriptor"])
def test_fukui_status_accepts_missing_functions(available):
    """An ion may be absent, leaving one or more Fukui grids as None."""
    from quchemreport.utility_services.computed_data import FukuiData, init_computed_data

    cd = init_computed_data(1)
    functions = cd.derived.reactivity.fukui_functions
    if available is not None:
        setattr(functions, available, FukuiData(voxels=[1.0], grid_X=None, grid_Y=None, grid_Z=None))
    assert section_status._present(cd, "fukui_functions") is (available is not None)
