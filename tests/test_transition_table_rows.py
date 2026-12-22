"""Every selected excited state keeps its row in the transition tables (review finding 1.3).

Until 04/12/2026, in full and si reports, the table was left out when the charge-transfer indices
(Lambda, d_CT, q_CT) were not computed (no MO coefficients in the logs), and the rows of the
states without indices were skipped (no excitation amplitudes, or only their weights with ORCA
without TDA): a table with a header and no row, although the wavelength, f and R are read. With
ORCA without TDA a text report stopped ("cannot convert float NaN to integer"). Now the columns
are shown when at least one state has the indices, "N/A" for the others (Thomas Cauchy,
04/12/2026). Logs: tests/data/gaussian/h2co OPT_noMO, TD_noMO and orca6/h2co TD_noTDA (5701791).
"""
import math
import re

import pytest

from quchemreport.report_generator.excited_states import (build_CIS_string, MAIN_EXCITATION_MIN_WEIGHT,
                                                          EMITTING_MAIN_EXCITATION_MIN_WEIGHT)
from tests.helpers import WITHOUT_PICTURES, run_report
from tests.test_real_calculations import _td_without_amplitudes

NO_MAP = {"output.include.wavefunction.MEP_maps": False}
G09_NO_MO = [{"path": "gaussian/h2co/OPT_noMO.log", "type": "opt", "reference": True},
             {"path": "gaussian/h2co/TD_noMO.log", "type": "td"}]
ORCA_NO_TDA = [{"path": "orca6/h2co/OPT_FREQ.out", "type": ["opt", "freq"], "reference": True},
               {"path": "orca6/h2co/TD_noTDA.out", "type": "td"}]


def absorption_rows(tex):
    """Rows of the first "Vertical excitations" table (None: no such table)."""
    m = re.search(r"Table\. Vertical excitations from the ground state\.(.*?)\\end\{tabular\}", tex, re.DOTALL)
    if m is None:
        return None
    return [r for r in m.group(1).split(r"\hline")[2].strip().splitlines() if r.strip() != "%"]


def test_main_excitations_without_coefficients():
    # ORCA without TDA: cclib gives NaN coefficients
    assert build_CIS_string([((7, 0), (8, 0), math.nan)], [7]) == "N/A"
    assert build_CIS_string([((7, 0), (8, 0), math.nan), ((6, 0), (8, 0), 0.9)], [7]) == "H-1$\\to$L (81)"
    assert build_CIS_string([((7, 0), (8, 0), 0.99)], [7]) == "H$\\to$L (98)"


def test_main_excitations_of_the_emitting_states_from_one_percent():
    # Emitting states (14/12/2026): with every amplitude printed, the weights below 1 % (shown as "(0)"
    # with threshold 0, 2402 times in the camphor report) are left out; with the default printing every
    # printed weight is at least 1 % (|c| > 0.1, smallest printed 0.10012), so nothing changes.
    printed_by_default = [((7, 0), (8, 0), 0.98), ((6, 0), (8, 0), 0.10012)]
    every_amplitude = printed_by_default + [((2, 0), (8, 0), 0.0021), ((7, 0), (12, 0), -0.0001)]
    assert build_CIS_string(printed_by_default, [7], filter_threshold=EMITTING_MAIN_EXCITATION_MIN_WEIGHT) == \
        build_CIS_string(printed_by_default, [7], filter_threshold=0) == "H$\\to$L (96), H-1$\\to$L (1)"
    assert build_CIS_string(every_amplitude, [7], filter_threshold=EMITTING_MAIN_EXCITATION_MIN_WEIGHT) == \
        "H$\\to$L (96), H-1$\\to$L (1)"
    assert "(0)" in build_CIS_string(every_amplitude, [7], filter_threshold=0)
    # the vertical states keep 5 %
    assert build_CIS_string(every_amplitude, [7], filter_threshold=MAIN_EXCITATION_MIN_WEIGHT) == "H$\\to$L (96)"


def test_full_report_without_mo_coefficients_keeps_the_rows():
    report = run_report(G09_NO_MO, **NO_MAP)
    assert report.returncode == 0, report.output[-2000:]
    rows = absorption_rows(report.tex)
    assert rows is not None and len(rows) == 5                  # no table before
    assert "hole-electron overlap" not in report.tex             # columns hidden
    # the reason recorded for the log, with the keywords of its program (Codex review of 5ac4272..b190566, F3d)
    assert "not computed: no orbitals in the TD log" in report.tex and "add pop=full gfprint to the TD." in report.tex


def test_report_without_tda_does_not_stop():
    # a text report until 10/12/2026 (text removed): the same rows in a report without pictures
    report = run_report(ORCA_NO_TDA, "orca", **WITHOUT_PICTURES)
    assert report.returncode == 0, report.output[-2000:]       # NaN crash before
    rows = absorption_rows(report.tex)
    assert len(rows) == 5 and all(r.rstrip("\\%").endswith("N/A") for r in rows)
    assert "weights of the excitations without their coefficients" in report.tex
    # no coefficient is not "incomplete": the status said "printed excitation amplitudes incomplete
    # (...): TD_noTDA.out: states 1, 2, 3, 4, 5" until 10/12/2026 (sum over no amplitude = 0.0)
    assert "amplitudes incomplete" not in report.tex


@pytest.mark.slow
def test_full_report_without_tda_keeps_the_rows_and_says_why():
    report = run_report(ORCA_NO_TDA, "orca", **NO_MAP)
    assert report.returncode == 0, report.output[-2000:]
    rows = absorption_rows(report.tex)
    assert len(rows) == 5                                        # 0 rows before
    assert "hole-electron overlap" not in report.tex
    assert "Warning: the log gives the weights of the excitations without their coefficients" in report.output
    assert not report.images("EDD")


@pytest.mark.slow
def test_full_report_without_amplitudes_keeps_the_rows():
    report = run_report([{"path": "gaussian/h2co/OPT.log", "type": "opt", "reference": True},
                         {"path": _td_without_amplitudes(), "type": "td"}], **NO_MAP)
    assert report.returncode == 0, report.output[-2000:]
    assert len(absorption_rows(report.tex)) == 5                 # 0 rows before
    assert "not computed: no excitation amplitudes for the state(s) {[}1, 2, 3, 4, 5{]}." in report.tex


@pytest.mark.parametrize("layout, rows", [("full", 3), ("minimal", 3)])
def test_table_shows_the_selected_states(layout, rows):
    # the selection is stored (derived.excited_states.selected_indices) and given to the table of
    # every report (text reports kept every state until text was removed, 10/12/2026)
    report = run_report(G09_NO_MO, **NO_MAP, **{"output.layout": layout,
                                                "output.include.excited_states.selection.mode": "first_n",
                                                "output.include.excited_states.selection.first_n": 3})
    assert report.returncode == 0, report.output[-2000:]
    assert len(absorption_rows(report.tex)) == rows
