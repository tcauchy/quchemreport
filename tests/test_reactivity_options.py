"""The two reactivity options are split by cost (review finding 1.8, Thomas Cauchy, 04/12/2026).

``CDFT_indices``: what needs no grid, global indices and condensed Fukui functions (Mulliken and
Hirshfeld tables); ``fukui_functions``: the 3D Fukui functions on a grid, and it switches
``CDFT_indices`` on. Until 04/12/2026 the condensed tables were shown under fukui_functions but
computed under CDFT_indices only: ``CDFT_indices: false, fukui_functions: true`` gave the 3D
pictures without the tables and without a message, and ``CDFT_indices: true`` alone computed the
tables without showing them.
"""
import contextlib
import io

import pytest
import yaml

from quchemreport.config.yaml_loader import load_yaml_config
from tests.helpers import report_config, run_report

LOGS = [{"path": "gaussian/h2co/OPT.log", "type": "opt", "reference": True},
        {"path": "gaussian/h2co/SPplus.log", "type": "sp"},
        {"path": "gaussian/h2co/SPminus.log", "type": "sp"}]
GLOBAL = "Conceptual DFT global indices"
# Mulliken only: these logs have no Hirshfeld charges (no Hirshfeld table in any snapshot either)
CONDENSED = ("Condensed Fukui functions based on Mulliken",)
FIGURE = "Fukui functions and dual descriptor"
NOTE = "Note: output.include.reactivity.CDFT_indices set to true because fukui_functions is true"


def options(cdft, fukui):
    return {"output.include.reactivity.CDFT_indices": cdft,
            "output.include.reactivity.fukui_functions": fukui}


@pytest.mark.parametrize("cdft, fukui, expected, note", [
    (False, True, True, True),
    (True, False, True, False),
    (False, False, False, False),
    (True, True, True, False),
])
def test_fukui_functions_switch_cdft_indices_on(tmp_path, cdft, fukui, expected, note):
    path = tmp_path / "report.yaml"
    path.write_text(yaml.safe_dump(report_config(LOGS, **options(cdft, fukui)), sort_keys=False))
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):   # warnings: stderr (step 11.2)
        config = load_yaml_config(str(path))
    assert config.output.include.reactivity.CDFT_indices is expected
    assert config.output.include.reactivity.fukui_functions is fukui
    assert (NOTE in out.getvalue()) is note


def test_cdft_indices_alone_show_the_condensed_tables():
    report = run_report(LOGS, **options(True, False))
    assert report.returncode == 0, report.output[-2000:]
    assert GLOBAL in report.tex
    assert all(t in report.tex for t in CONDENSED)              # computed but not shown before
    assert FIGURE not in report.tex


def test_fukui_functions_alone_show_the_indices_and_tables():
    report = run_report(LOGS, **options(False, True))
    assert report.returncode == 0, report.output[-2000:]
    assert NOTE in report.output
    assert all(t in report.tex for t in CONDENSED)              # missing before
    assert GLOBAL in report.tex
    assert FIGURE in report.tex
