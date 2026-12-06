"""How cli.py stops (review step 11, Thomas Cauchy's decisions of 06/12/2026).

An error of the input (QuchemreportError) prints "Error: <message>" on the standard error and
exits with status 1, without the traceback unless logging.level is debug; any other exception is
a bug and its traceback is always printed. Until then every exception was printed as
"engine error: <message>" on the standard output, with the traceback in debug only.
"""
import os
import subprocess
import sys

import pytest
import yaml

import cli
from quchemreport.utility_services.errors import QuchemreportError
from tests.helpers import ROOT, report_config

LOGS = [{"path": "gaussian/h2co/OPT.log", "type": ["opt"], "reference": True}]


def run_cli(monkeypatch, capsys, tmp_path, failure, level="info"):
    """(exit status, stdout, stderr) of cli.main with engine.run replaced by one raising failure."""
    path = tmp_path / "report.yaml"
    path.write_text(yaml.safe_dump(report_config(LOGS, **{"logging.level": level}), sort_keys=False))

    def run(config):
        print("progress line")
        raise failure

    monkeypatch.setattr(cli.engine, "run", run)
    monkeypatch.setattr(sys, "argv", ["cli.py", "-c", str(path)])
    with pytest.raises(SystemExit) as stop:
        cli.main()
    out, err = capsys.readouterr()
    return stop.value.code, out, err


def test_input_error_message_without_traceback(monkeypatch, capsys, tmp_path):
    status, out, err = run_cli(monkeypatch, capsys, tmp_path, QuchemreportError("the logs differ"))
    assert status == 1
    assert out == "progress line\n"
    assert err == "Error: the logs differ\n"


def test_input_error_traceback_in_debug(monkeypatch, capsys, tmp_path):
    status, _, err = run_cli(monkeypatch, capsys, tmp_path, QuchemreportError("the logs differ"), level="debug")
    assert status == 1
    assert err.startswith("Error: the logs differ\n") and "Traceback" in err


def test_bug_always_prints_the_traceback(monkeypatch, capsys, tmp_path):
    status, _, err = run_cli(monkeypatch, capsys, tmp_path, ZeroDivisionError("division by zero"))
    assert status == 1
    assert err.startswith("Unexpected error: this is a bug of QuChemReport.")
    assert "Traceback" in err and "ZeroDivisionError: division by zero" in err


def test_missing_yaml_file():
    """Real command: status 1, the message as last line of the standard error (the import of Mayavi
    may write a deprecation warning before it), nothing on the standard output."""
    proc = subprocess.run([sys.executable, os.path.join(ROOT, "cli.py"), "-c", "no_such_file.yaml"],
                          capture_output=True, text=True, check=False,
                          env={**os.environ, "PYTHONPATH": ROOT + os.pathsep + os.environ.get("PYTHONPATH", "")})
    assert proc.returncode == 1
    assert proc.stdout == ""
    assert proc.stderr.endswith("\nError: Configuration file not found: no_such_file.yaml\n")
    assert "Traceback" not in proc.stderr
