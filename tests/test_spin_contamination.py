"""<S^2> of the SCF determinant (audit finding F-SCI-4, 16/12/2026): read, shown beside A and I, warning beyond 0.1.

Real contaminated case: butadiene ions, UHF/6-31G* (tests/data/gaussian/butadiene): <S^2> 0.8805 (cation) and 0.8266
(anion) for 0.75; before this change the report gave I and the indices without a word."""
import json
import os
import subprocess
import sys

import pytest
import yaml

from quchemreport.data_enrichment import spin_contamination
from quchemreport.report_generator import reactivity, wavefunction
from quchemreport.utility_services.computed_data import SpinState, init_computed_data
from tests.helpers import ROOT, WITHOUT_PICTURES, read_steps, report_config

BUTADIENE = "gaussian/butadiene/"


@pytest.mark.parametrize("log, solver, s2", [
    (BUTADIENE + "HF_SPplus.log", "gaussian", 0.8805),           # " S**2 before annihilation     0.8805,   after     0.7516"
    (BUTADIENE + "HF_OPT.log", "gaussian", None),                # closed shell: not printed
    ("gaussian/h2co/SPplus.log", "gaussian", 0.7596),
    ("gaussian/o2/OPT.log", "gaussian", 2.0073),                 # optimization: the last geometry
    ("orca6/h2co/SPplus.out", "orca", 0.759593),                 # "Expectation value of <S**2>     :     0.759593"
    ("orca6/o2/OPT_FREQ.out", "orca", 2.007028),
])
def test_value_printed_by_the_program(log, solver, s2):
    assert read_steps(log, solver)[-1].results.wavefunction.scf_s2 == (None if s2 is None else pytest.approx(s2, abs=1e-6))


def test_pure_spin_states():
    assert [spin_contamination.pure_spin_s2(m) for m in (1, 2, 3, 4)] == [0, 0.75, 2, 3.75]
    assert spin_contamination.is_contaminated(0.8805, 2) and not spin_contamination.is_contaminated(0.8266, 2)
    assert spin_contamination.is_contaminated(1.01, 1)           # open-shell singlet


def computed(cation):
    cd = init_computed_data(2)
    cd.results.wavefunction.A, cd.results.wavefunction.I = -2.67, 7.56
    cd.derived.reactivity.cation_spin = cation
    cd.derived.wavefunction.spin_states = [None, cation]
    return cd


def cdft_table(cd):
    from pylatex import Section
    section = Section("x")
    reactivity.render_CDFT_global_indices(section, cd, "full")
    return section.dumps()


def test_column_beside_a_and_i():
    tex = cdft_table(computed(SpinState("cation.log", 2, 0.8805, 0.75, True)))
    assert r"\textbf{0.8805} (cation; pure: 0.75)" in tex
    tex = cdft_table(computed(SpinState("cation.log", 2, 0.7596, 0.75, False)))
    assert "0.7596 (cation; pure: 0.75)" in tex and r"\textbf{0.7596}" not in tex
    assert "langle" not in cdft_table(computed(None))            # closed-shell ions: the former table


def test_note_groups_the_models():
    cd = init_computed_data(3)
    assert wavefunction.spin_contamination_note(cd, [0, 1, 2]) == ""
    cd.derived.wavefunction.spin_states = [SpinState("O2_OPT.log", 3, 2.0073, 2.0, False),
                                           SpinState("TD.log", 3, 2.0073, 2.0, False),
                                           SpinState("ion.log", 2, 0.8805, 0.75, True)]
    note = wavefunction.spin_contamination_note(cd, [0, 1, 2])
    assert r"2.0073 (pure spin state: 2.00) for O2\_OPT.log, TD.log;" in note and r"\textbf{0.8805}" in note


def test_report_with_contaminated_ions(tmp_path):
    """Whole run: warning in the terminal, value in the table, the note and the JSON, sections approximate."""
    cfg = report_config([{"path": BUTADIENE + "HF_OPT.log", "type": "opt", "reference": True},
                         {"path": BUTADIENE + "HF_SPplus.log", "type": "sp"},
                         {"path": BUTADIENE + "HF_SPminus.log", "type": "sp"}], **WITHOUT_PICTURES,
                        **{"output.include.reactivity.CDFT_indices": True})
    cfg["output"]["output_path"] = str(tmp_path / "output")
    (tmp_path / "report.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    run = subprocess.run([sys.executable, os.path.join(ROOT, "cli.py"), "-c", "report.yaml"], cwd=tmp_path, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         env={**os.environ, "PYTHONPATH": ROOT + os.pathsep + os.environ.get("PYTHONPATH", "")})
    assert run.returncode == 0, run.stdout[-2000:]
    [tex] = [p.read_text() for p in tmp_path.rglob("*.tex")]
    assert "HF_SPplus.log: spin contamination, <S^2> = 0.8805 instead of 0.75" in run.stdout
    assert "HF_SPminus.log: spin contamination" not in run.stdout                # +0.077, shown but below the limit
    assert r"\textbf{0.8805} (cation; pure: 0.75)" in tex and "0.8266 (anion; pure: 0.75)" in tex
    [data] = [json.loads(p.read_text()) for p in tmp_path.rglob("*_results.json")]
    assert [entry["scf_s2"] for entry in data["logs"]] == [None, 0.8805, 0.8266]
    status = [s for s in data["section_status"] if s["section"] == "cdft_indices"]
    assert [(s["status"], s["log_file"]) for s in status if "spin contamination" in (s["reason"] or "")] \
        == [("approximate", "HF_SPplus.log")]
