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
from quchemreport.config.yaml_loader import ConfigError, load_yaml_config, option_path
from quchemreport.utility_services.errors import QuchemreportError
from tests.helpers import ROOT, report_config

LOGS = [{"path": "gaussian/h2co/OPT.log", "type": ["opt"], "reference": True}]


def run_cli(monkeypatch, capsys, tmp_path, failure, level="info"):
    """(exit status, stdout, stderr) of cli.main with engine.run replaced by one raising failure."""
    path = tmp_path / "report.yaml"
    path.write_text(yaml.safe_dump(report_config(LOGS, **{"logging.level": level}), sort_keys=False))

    def run(config, yaml_path=None):   # same signature as engine.run (yaml_path since 06/12/2026)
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
    # in debug the Note on a documented old key of the YAML file (output.include.NMR) comes first,
    # on the standard error too since step 11.2
    assert "\nError: the logs differ\n" in err and "Traceback" in err.split("Error: the logs differ")[1]


def test_bug_always_prints_the_traceback(monkeypatch, capsys, tmp_path):
    status, _, err = run_cli(monkeypatch, capsys, tmp_path, ZeroDivisionError("division by zero"))
    assert status == 1
    assert err.startswith("Unexpected error: this is a bug of QuChemReport.")
    assert "Traceback" in err and "ZeroDivisionError: division by zero" in err


def test_missing_yaml_file():
    """Real command: status 1, the message alone on the standard error (the deprecation warning of
    Mayavi that came before it is filtered since 06/12/2026), nothing on the standard output."""
    proc = subprocess.run([sys.executable, os.path.join(ROOT, "cli.py"), "-c", "no_such_file.yaml"],
                          capture_output=True, text=True, check=False,
                          env={**os.environ, "PYTHONPATH": ROOT + os.pathsep + os.environ.get("PYTHONPATH", "")})
    assert proc.returncode == 1
    assert proc.stdout == ""
    assert proc.stderr == ("Error: The YAML file no_such_file.yaml does not exist (a relative path "
                           "starts from the folder where the command is run).\n")
    assert "Traceback" not in proc.stderr


# ------------------------------------------------------------- messages of the YAML file

def load_error(tmp_path, text):
    """Message of the ConfigError raised by load_yaml_config on a YAML file of this text."""
    path = tmp_path / "report.yaml"
    path.write_text(text)
    with pytest.raises(ConfigError) as error:
        load_yaml_config(str(path))
    return str(error.value)


def test_empty_yaml_file(tmp_path):
    # TypeError "argument after ** must be a mapping, not NoneType" until 06/12/2026
    assert "is empty or is not a list of options" in load_error(tmp_path, "")


def test_invalid_yaml(tmp_path):
    assert "is not valid YAML" in load_error(tmp_path, "output: [\n")


def test_wrong_options_one_per_line(tmp_path, capsys):
    cfg = report_config(LOGS, **{"output.layout": "short"})
    cfg["logfiles"].append({"path": "missing.log", "type": "optt"})
    text = load_error(tmp_path, yaml.safe_dump(cfg, sort_keys=False))
    lines = text.splitlines()
    # the missing log was a FileNotFoundError that pydantic let through, shown as a bug
    assert "  logfiles entry 2, path: the log file missing.log does not exist" in text
    assert any(line.startswith("  logfiles entry 2, type: ") and "optt" in line for line in lines)
    assert any(line.startswith("  output.layout: ") and "must be full or minimal" in line for line in lines)


@pytest.mark.parametrize("loc, name", [(("output", "verbosity"), "output.verbosity"),
                                       (("logfiles", 0, "path"), "logfiles entry 1, path"),
                                       (("logfiles", 2, "type", 0), "logfiles entry 3, type entry 1")])
def test_option_path(loc, name):
    assert option_path(loc) == name


def test_importing_the_program_writes_nothing_on_stderr():
    """The pkg_resources deprecation warning of Mayavi is filtered (review step 12.1, 06/12/2026):
    the users read the .err file of their Slurm jobs, where an empty file must mean no problem."""
    result = subprocess.run([sys.executable, "-c", "import cli"], cwd=ROOT, capture_output=True, text=True,
                            env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
    assert result.returncode == 0, result.stderr
    assert result.stderr == ""
