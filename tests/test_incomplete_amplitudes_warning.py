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
