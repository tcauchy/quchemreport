"""logging.level debug keeps the LaTeX output and auxiliary files, as docs/configuration.md says.

Finding 1.11 of the review of 28/11/2026 (validation/revue_complete_20261128/JOURNAL.md):
engine.run always passed "clean" to generate_report, so even in debug the pdflatex output went
to /dev/null and the .aux and .log files were removed; a failed compilation only printed
"Probably a LaTeX error."
"""
import os

import pytest

from tests.helpers import run_report

LOGS = [{"path": "gaussian/h2co/OPT.log", "type": "opt", "reference": True}]
OPTIONS = {"output.include.wavefunction.MO_analysis.MO_diagrams": False}


def latex_files(report):
    """Extensions of the report files (name_..._report.txt.<ext>)."""
    return {os.path.splitext(f)[1] for f in report.files if "_report.txt." in f}


@pytest.mark.slow
def test_debug_keeps_the_latex_output():
    report = run_report(LOGS, **OPTIONS, **{"logging.level": "debug"})
    assert report.returncode == 0, report.output[-3000:]
    assert {".tex", ".pdf", ".aux", ".log"} <= latex_files(report)
    assert "This is pdfTeX" in report.output


@pytest.mark.slow
def test_info_removes_the_latex_output():
    report = run_report(LOGS, **OPTIONS, **{"logging.level": "info"})
    assert report.returncode == 0, report.output[-3000:]
    files = latex_files(report)
    assert {".tex", ".pdf"} <= files and not {".aux", ".log"} & files
    assert "This is pdfTeX" not in report.output
