"""Conformity check of the program versions (quality_control.checks.program_version), 12/12/2026.

Real logs of acetone (PBE0/def2-SVP): ORCA 6.1 (orca6/acetone_soc, cclib package_version
'6.1.0.post0') and ORCA 7.0 (orca7/acetone, '7.0.0'), Gaussian 09 D.01 (gaussian/acetone). Before the
check, logs of ORCA 6.1 and 7.0 went through together without a message.
"""
import contextlib
import io
import tempfile

import pytest
import yaml

from quchemreport.config.config import Config
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.quality_check_engine import conformity
from tests.helpers import report_config, run_report

ORCA61 = "orca6/acetone_soc/OPT_FREQ.out"
ORCA70_TD = "orca7/acetone/TD.out"
ORCA70_SP = "orca7/acetone/SPplus.out"
TYPES = {"OPT_FREQ": ["opt", "freq"], "TD": ["td"], "SPplus": ["sp"]}
GAUSSIAN_LINK1 = "gaussian/hcn_ts/OPT_FREQ.log"   # optimization + frequencies in one file (Link1)


def models(*paths, solver="orca"):
    """Models of the logs read as a report reads them (process_logfile_list: job types from the YAML
    file); the first one is the reference."""
    entries = [{"path": p, "type": TYPES[p.rsplit("/", 1)[1].split(".")[0]], **({"reference": True} if i == 0 else {})}
               for i, p in enumerate(paths)]
    cfg = report_config(entries, solver)
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        return process_logfile_list(Config(**yaml.safe_load(yaml.safe_dump(cfg))), log_storage_path=tmp)[1]


def data(*paths, solver="orca"):
    """ExtractedData of the logs (in this order)."""
    return conformity.extract_data_models(models(*paths, solver=solver))


def output(function, *args):
    """Console output of a check (warnings on stderr since step 11.2); the exception goes through."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        function(*args)
    return out.getvalue()


def test_the_versions_are_read_as_the_report_writes_them():
    assert data(ORCA61, ORCA70_TD).program_versions == ["ORCA 6.1.0", "ORCA 7.0.0"]
    assert data("gaussian/acetone/TD.log", solver="gaussian").program_versions == ["Gaussian 09, revision D.01"]


def test_the_steps_of_a_gaussian_file_have_the_version_of_their_file():
    # Gaussian prints its version in the first step only: cclib reads none after the Link1. Until the
    # fix of 12/12/2026 (before the check was pushed) step 2 was "unknown" and the check warned of mixed
    # versions on every multi-step Gaussian file (snapshots hcn_ts and camphor_g09).
    found_models = models(GAUSSIAN_LINK1, solver="gaussian")
    assert [m.comp_details.general.package_version for m in found_models] == ["2009+D.01", None]
    found = conformity.extract_data_models(found_models)
    assert found.program_versions == ["Gaussian 09, revision D.01"] * 2
    out = output(conformity.check_program_version, found, True)
    assert "Test OK" in out and "Warning" not in out


def test_one_version_passes():
    out = output(conformity.check_program_version, data(ORCA70_TD, ORCA70_SP), True)
    assert "ORCA 7.0.0" in out and "Test OK" in out and "Warning" not in out


def test_two_versions_warn_with_the_version_of_each_log():
    out = output(conformity.check_program_version, data(ORCA61, ORCA70_TD), False)
    assert "Warning: the log files were computed with different versions of the program" in out
    assert "OPT_FREQ.out: ORCA 6.1.0" in out and "TD.out: ORCA 7.0.0" in out
    assert "program_version: true" in out


def test_two_versions_stop_when_the_check_is_on():
    with pytest.raises(conformity.ConformityError, match="checks: program_version: false"):
        output(conformity.check_program_version, data(ORCA61, ORCA70_TD), True)


def test_a_version_cclib_does_not_read_is_unknown():
    found_models = models(ORCA70_TD, ORCA70_SP)
    # a log built without a version, as when cclib reads none (assignment of None is refused: str field)
    general = found_models[1].comp_details.general
    found_models[1].comp_details.general = general.model_copy(update={"package_version": None})
    found = conformity.extract_data_models(found_models)
    assert found.program_versions == ["ORCA 7.0.0", "unknown"]
    assert "SPplus.out: unknown" in output(conformity.check_program_version, found, False)


def config(**checks):
    cfg = report_config([{"path": ORCA70_TD, "type": ["td"], "reference": True}], "orca")
    cfg["quality_control"]["checks"].update(checks)
    return cfg


def test_the_check_is_off_by_default():
    cfg = config()
    del cfg["quality_control"]["checks"]["program_version"]
    assert Config(**cfg).quality_control.checks.program_version is False


def test_run_selected_tests_warns_by_default():
    # the other checks off: the two logs are not at the same geometry (6.1 and 7.0 optimizations)
    others = dict.fromkeys(("formula", "theory", "nuclear_repulsion", "charge", "multiplicity",
                            "ground_state_optimization"), False)
    found = data(ORCA61, ORCA70_TD)
    cfg = config(**others)
    del cfg["quality_control"]["checks"]["program_version"]
    assert "different versions of the program" in output(conformity.run_selected_tests, found, Config(**cfg))


def test_command_line_stops_with_status_1():
    report = run_report([{"path": ORCA61, "type": ["opt", "freq"], "reference": True},
                         {"path": ORCA70_TD, "type": ["td"]}], "orca",
                        **{"quality_control.checks.program_version": True})
    assert report.returncode == 1
    assert "different versions of the program" in report.output and "ORCA 6.1.0" in report.output
    assert not [f for f in report.files if f.endswith(".pdf")]
