"""Table of the log files, grouped by kind of calculation (logfiles.logfile_rows).

Moved from tests/test_report_review_27.py (review of the acetone POV-Ray report, 27/11/2026) on 07/12/2026 (audit point E4: test files named after a review
split by feature); the tests are unchanged.
"""
from types import SimpleNamespace

import numpy as np


def fake_series():
    """ComputedData-like object of the acetone series: OPT, FREQ, TD, TD_T, SP+, SP-, S1, T1."""
    rng = np.random.default_rng(0)
    ref = rng.normal(size=(4, 3))
    es = ref + 0.05
    logs = ["OPT.log", "FREQ.log", "TD.log", "TD_T.log", "SPplus.log", "SPminus.log", "OPT_ES1.log", "OPT_ET1.log"]
    jobs = [["opt"], ["freq"], ["td"], ["td"], ["sp"], ["sp"], ["opt_es"], ["opt_es"]]
    coords = [ref] * 6 + [es, es + 0.1]
    sym = [None, None, ["Singlet-A"] * 3, ["Triplet-A"] * 2, None, None, ["Singlet-A"], ["Triplet-A"]]
    data = SimpleNamespace(
        metadata=SimpleNamespace(ref_log_file_idx=0, log_files=logs),
        comp_details=SimpleNamespace(general=SimpleNamespace(job_type=jobs)),
        molecule=SimpleNamespace(charges=[0, 0, 0, 0, 1, -1, 0, 0], multiplicity=[1, 1, 1, 1, 2, 2, 1, 1],
                                 atoms_Z=[[6, 8, 1, 1]] * 8),
        results=SimpleNamespace(geometry=SimpleNamespace(elements_3D_coords=[c.ravel().tolist() for c in coords]),
                                excited_states=SimpleNamespace(et_sym=sym)),
        derived=SimpleNamespace(molecule=SimpleNamespace(geometry_groups=None)))
    # the groups of identical geometries are computed in data_enrichment since 10/12/2026 (audit point E1)
    from quchemreport.data_enrichment.molecule import geometry_groups
    geometry_groups(data)
    return data


def test_logfile_rows_follow_the_sequence(monkeypatch):
    from quchemreport.report_generator import layout, logfiles
    monkeypatch.setattr(layout, "config_logfile", lambda config, cd, i: SimpleNamespace(excited_state_number=1))
    rows = logfiles.logfile_rows(fake_series(), config=None)
    assert [r[1] for r in rows] == ["OPT.log (reference)", "FREQ.log", "TD.log", "TD_T.log", "SPplus.log",
                                    "SPminus.log", "OPT_ES1.log", "OPT_ET1.log"]
    assert [r[0] for r in rows] == ["Ground-state optimization", "Frequencies", "Vertical excited states", "",
                                    "Single points", "", "Excited-state optimizations", ""]
    assert [r[2] for r in rows] == ["0, 1", "0, 1", "0, 1", "0, 1", "+1, 2", "-1, 2", "0, 1", "0, 1"]
    assert [r[3] for r in rows] == ["optimized"] + ["of OPT.log"] * 5 + ["optimized", "optimized"]
    assert [r[4] for r in rows] == ["", "", "3 singlets", "2 triplets", "", "", "S1", "T1"]


def test_orca_opt_freq_in_one_job(monkeypatch):
    from quchemreport.report_generator import layout, logfiles
    monkeypatch.setattr(layout, "config_logfile", lambda config, cd, i: SimpleNamespace(excited_state_number=1))
    cd = fake_series()
    cd.comp_details.general.job_type[0] = ["opt", "freq"]
    rows = logfiles.logfile_rows(cd, config=None)
    assert rows[0][0] == "Ground-state optimization and frequencies"
