"""A failed LaTeX compilation stops with exit status 1 and keeps the LaTeX log.

Review finding 2.7 (validation/revue_complete_20261128/JOURNAL.md) and point 3a of the analysis
by Codex (02/12/2026): the exit status of pdflatex was ignored, so a failed compilation printed
"Probably a LateX error.", removed the .log in clean mode and exited with status 0. Fixed
04/12/2026; a non-zero status with a PDF is a failure too (Thomas Cauchy).

A fake pdflatex put first in the PATH writes the files asked for and returns the status asked
for: fast, and independent of the TeX installation (the real compilation is checked by
test_debug_latex.py and the snapshot tests).
"""
import os
import stat

import pytest
from pylatex import Document

from quchemreport.report_generator.generate_report import (
    ReportError,
    render_report_document,
)
from tests.helpers import run_report


def fake_pdflatex(bin_dir, status, pdf=True, error="! LaTeX Error: simulated.\nl.42 \\badcommand"):
    """Writes a pdflatex script in bin_dir: it creates <name>.log (with error) and <name>.aux,
    <name>.pdf when pdf, and exits with status."""
    os.makedirs(bin_dir, exist_ok=True)
    path = os.path.join(bin_dir, "pdflatex")
    with open(path, "w") as fd:
        fd.write("#!/bin/sh\n"
                 'for a; do name="$a"; done\n'              # last argument: the report name
                 f"printf '%s\\n' 'This is pdfTeX (fake)' '{error}' > \"$name.log\"\n"
                 'echo aux > "$name.aux"\n'
                 + ('echo pdf > "$name.pdf"\n' if pdf else "")
                 + f"exit {status}\n")
    os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)


def compile_in(tmp_path, mode="clean"):
    """render_report_document on a one-line document; returns the report path without extension."""
    out = tmp_path / "out"
    report = str(out / "mol_full_report.txt")
    doc = Document()
    doc.append("text")
    render_report_document(report, str(out), doc, mode)
    return report


def test_error_status_without_pdf_stops_and_keeps_the_log(tmp_path, monkeypatch):
    fake_pdflatex(tmp_path / "bin", 7, pdf=False)
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}{os.pathsep}{os.environ['PATH']}")
    with pytest.raises(ReportError) as info:
        compile_in(tmp_path)
    report = str(tmp_path / "out" / "mol_full_report.txt")
    message = str(info.value)
    assert "exit status 7" in message and "no PDF was written" in message
    assert f"LaTeX log: {report}.log" in message
    assert "! LaTeX Error: simulated. l.42 \\badcommand" in message
    assert os.path.isfile(report + ".tex") and os.path.isfile(report + ".log")   # kept in clean mode


def test_error_status_with_a_pdf_is_a_failure(tmp_path, monkeypatch):
    fake_pdflatex(tmp_path / "bin", 1, pdf=True)
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}{os.pathsep}{os.environ['PATH']}")
    with pytest.raises(ReportError, match="may be incomplete"):
        compile_in(tmp_path)
    assert os.path.isfile(str(tmp_path / "out" / "mol_full_report.txt.pdf"))


def test_missing_pdflatex_stops(tmp_path, monkeypatch):
    os.makedirs(tmp_path / "empty")
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    with pytest.raises(ReportError, match="pdflatex could not be started"):
        compile_in(tmp_path)


@pytest.mark.parametrize("mode, kept", [("clean", False), ("debug", True)])
def test_success_removes_the_auxiliary_files_in_clean_mode_only(tmp_path, monkeypatch, mode, kept):
    fake_pdflatex(tmp_path / "bin", 0, pdf=True, error="no error")
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}{os.pathsep}{os.environ['PATH']}")
    report = compile_in(tmp_path, mode)
    assert os.path.isfile(report + ".pdf") and os.path.isfile(report + ".tex")
    assert os.path.isfile(report + ".log") is kept and os.path.isfile(report + ".aux") is kept


def test_command_line_exits_with_status_1(tmp_path, monkeypatch):
    # until 04/12/2026: exit status 0, "Probably a LateX error."
    fake_pdflatex(tmp_path / "bin", 7, pdf=False)
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}{os.pathsep}{os.environ['PATH']}")
    report = run_report([{"path": "gaussian/h2co/OPT.log", "type": ["opt"], "reference": True}],
                        **{"output.verbosity": "text"})
    assert report.returncode == 1, report.output[-2000:]
    assert "pdflatex failed (exit status 7)" in report.output
    assert any(f.endswith("_report.txt.log") for f in report.files)
