"""The tables fit the page. The condensed Fukui table: since 08/12/2026 its title held the reference, on one line, and the table was
88.5 pt wider than the text, cut at the edge of the page (seen on 16/12/2026). The table of the excited states: 19 to 58 pt beyond the text with the
columns R(velocity), <S^2> and Lambda, d_CT, q_CT (same date)."""
import re
import subprocess

import pytest
from pylatex import Section

from quchemreport.report_generator import excited_states, layout, reactivity
from quchemreport.utility_services.computed_data import init_computed_data


def overfull(doc, tmp_path):
    """Widths (pt) beyond the text of the boxes of a document, as pdflatex gives them."""
    doc.generate_tex(str(tmp_path / "x"))
    log = subprocess.run(["pdflatex", "-draftmode", "-interaction=nonstopmode", "x.tex"], cwd=tmp_path, text=True,
                         errors="replace", stdout=subprocess.PIPE, stderr=subprocess.STDOUT).stdout
    assert "Fatal error" not in log and "\n!" not in log, log[-1500:]
    return [float(w) for w in re.findall(r"Overfull \\hbox \(([\d.]+)pt", log)]


def test_condensed_fukui_table(tmp_path):
    doc = layout.generate_empty_document("full")              # the page of the report
    with doc.create(Section("REACTIVITY")):
        # more than FUKUI_ALL_ATOMS atoms: with the sentence on the atoms listed
        n = reactivity.FUKUI_ALL_ATOMS + 5
        values = [0.0] * (n - 2) + [-0.3, 0.3]
        reactivity.render_fukui_table(doc, [6] * n, values, values, values, "Mulliken")
    assert "doi:10.1021/ja00279a008" in doc.dumps() and "standard deviation" in doc.dumps()
    assert overfull(doc, tmp_path) == []


@pytest.mark.parametrize("symmetries, s2, columns", [
    (["Singlet-A1", "Singlet-B2"], None, 11),                    # h2co_si: 25.4 pt too wide before
    (["Triplet-A", "Singlet-B2"], None, 12),                     # ranks (No.) and symmetries
    (["Triplet-PIG", "Triplet-SGU"], [2.0412, 2.0101], 12),      # o2_g09: 58.4 pt
    (["Triplet-B3U", "Singlet-B3U"], [2.0412, 2.0101], 13),      # every column
])
def test_excited_states_table(tmp_path, symmetries, s2, columns):
    """Wide values in every column: negative rotatory strengths of three digits, two open-shell excitations."""
    cd = init_computed_data(1)
    cd.metadata.log_files = ["TD.log"]
    results, derived = cd.results.excited_states, cd.derived.excited_states
    cd.results.wavefunction.homo_indexes = [[8, 6] if s2 else [8]]
    cd.molecule.multiplicity = [3 if s2 else 1]
    results.et_sym, results.et_s2 = [symmetries], [s2]
    results.et_energies, results.et_oscs = [[33102.6, 133102.6]], [[0.0001, 1.2345]]
    results.et_rot, derived.rotatory_strengths_velocity = [[-123.45, 123.45]], [[-123.45, 123.45]]
    results.et_transitions = [[[((5, 0), (9, 0), 0.7), ((6, 1), (10, 1), -0.7)]] * 2]
    if not s2:
        results.et_transitions = [[[((5, 0), (9, 0), 0.7), ((6, 0), (10, 0), -0.7)]] * 2]
    derived.Tozer_lambda, derived.d_ct, derived.q_ct = [[0.55, 0.45]], [[1234.56, 0.01]], [[0.75, 1.02]]
    doc = layout.generate_empty_document("full")
    with doc.create(Section("EXCITED STATES")):
        assert excited_states.render_excited_state_transitions_table(doc, cd, 0)
    assert rf"\multicolumn{{{columns}}}{{c}}{{Source: TD.log}}" in doc.dumps()
    assert overfull(doc, tmp_path) == []
