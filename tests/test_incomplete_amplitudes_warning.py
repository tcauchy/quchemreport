"""The "incomplete amplitudes" warning under the density differences names the drawn states only
(review finding 1.10, fixed 04/12/2026).

It was given every state of the log, so it named states without picture nor row in the table:
H2CO G09 (relevant selection) draws S1-S4 and T1-T3, and the warning named S4 and T4 (sum of the
squared printed amplitudes 0.979 and 0.975, below nto.X_NORM_COMPLETE_THRESHOLD).
"""
import re

import pytest

from tests.helpers import run_report

LOGS = [{"path": "gaussian/h2co/OPT.log", "type": "opt", "reference": True},
        {"path": "gaussian/h2co/TD.log", "type": "td"},
        {"path": "gaussian/h2co/TD_T.log", "type": "td"}]


@pytest.mark.slow                   # full report with two TD logs, about 50 s
def test_warning_names_the_drawn_states_only():
    report = run_report(LOGS, **{"output.include.excited_states.selection.mode": "relevant"})
    assert report.returncode == 0, report.output[-2000:]
    drawn = {f.split("-EDD-")[1][:-4] for f in report.images("-EDD-")}
    assert drawn == {"S1", "S2", "S3", "S4", "T1", "T2", "T3"}
    named = [re.sub(r" \(.*", "", s) for w in re.findall(r"The printed excitation amplitudes of (.*?) are "
                                                         r"incomplete", report.tex) for s in w.split(", ")]
    assert named == ["S4"]                                      # ["S4", "T4"] before


def test_amplitude_norms_are_computed_once():
    """excited_states.compute_amplitude_norms (10/12/2026, audit point E1): the sum of the squared
    printed amplitudes of every state, stored in ComputedData and read by the warning of the report and
    by section_status (each computed it before). H2CO G09 TD.log: S4 0.979 (the value of the warning,
    review finding 1.10); NaN amplitudes (ORCA without TDA) left out; a state without amplitudes: None."""
    import math
    from quchemreport.data_enrichment.excited_states import compute_amplitude_norms
    from quchemreport.utility_services.computed_data import init_computed_data
    from tests.helpers import read_steps
    data = init_computed_data(2)
    data.results.excited_states.et_transitions = [
        read_steps("gaussian/h2co/TD.log")[-1].results.excited_states.et_transitions,
        [[((7, 0), (8, 0), 0.6), ((6, 0), (8, 0), math.nan)], []]]
    compute_amplitude_norms(data)
    norms = data.derived.excited_states.amplitude_norms
    assert round(norms[0][3], 3) == 0.979 and all(0.9 < n <= 1.0 + 1e-6 for n in norms[0])
    assert math.isclose(norms[1][0], 0.36) and norms[1][1] is None


def test_no_finite_amplitude_gives_no_norm():
    """ORCA without TDA (orca6/h2co/TD_noTDA.out): every coefficient NaN (cclib reads the weights only); the
    sum over no amplitude is None, not 0.0 ("incomplete"), since 10/12/2026 (point_E1/PLAN.md 11 b)."""
    from quchemreport.data_enrichment.excited_states import amplitude_norm, compute_amplitude_norms
    from quchemreport.utility_services.computed_data import init_computed_data
    from tests.helpers import read_steps
    data = init_computed_data(1)
    data.results.excited_states.et_transitions = [read_steps("orca6/h2co/TD_noTDA.out", "orca")[-1]
                                                  .results.excited_states.et_transitions]
    compute_amplitude_norms(data)
    assert data.derived.excited_states.amplitude_norms[0] == [None] * 5
    assert amplitude_norm([((7, 0), (8, 0), 0.6)]) == 0.36 and amplitude_norm([]) is None
