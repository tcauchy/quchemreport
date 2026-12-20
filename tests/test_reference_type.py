"""The reference must be a calculation of the optimized ground state (audit finding A1, Thomas Cauchy's decision of
20/12/2026; validation/audit_codex_20261219/AUDIT.md).

Until then only the number of references was checked. With the real Gaussian acetone logs: the cation single point
SPplus as reference gave S1 an adiabatic energy of -5.471 eV (0-0 wavelength -224 nm) instead of 3.964 eV; the S1
optimization OPT_ES1 as reference gave an adiabatic energy of 3.1216 eV, its own vertical emission. The logs are parsed
once; each case changes only the reference flag of the YAML entries.
"""
import contextlib
import io
import tempfile

import pytest

from quchemreport.config.config import Config
from quchemreport.parser_engine.scanlog import process_logfile_list
from quchemreport.quality_check_engine import conformity
from tests.helpers import report_config

A = "gaussian/acetone/"
LOGS = [(A + "OPT.log", ["opt"]), (A + "FREQ.log", ["freq"]), (A + "TD.log", ["td"]),
        (A + "OPT_ES1.log", ["opt_es"]), (A + "FREQ_ES1.log", ["freq_es"]), (A + "SPplus.log", ["sp"])]


def config(reference):
    entries = []
    for k, (path, types) in enumerate(LOGS):
        entry = dict(path=path, type=types, reference=(k == reference))
        if any(t.endswith("_es") and t != "sp_es" for t in types):
            entry["excited_state_number"] = 1
        entries.append(entry)
    return Config(**report_config(entries, "gaussian"))


@pytest.fixture(scope="module")
def models():
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        _, parsed = process_logfile_list(config(0), tmp)
        yield parsed


def run(models, reference):
    with contextlib.redirect_stdout(io.StringIO()):
        return conformity.tests(models, config(reference))


@pytest.mark.parametrize("reference", [0, 1])
def test_ground_state_reference_accepted(models, reference):
    validated = run(models, reference)
    assert models[validated.ref_log_file_idx].metadata.config_idx == reference


@pytest.mark.parametrize("reference, name, types", [(5, "SPplus.log", "sp"), (3, "OPT_ES1.log", "opt_es"),
                                                    (4, "FREQ_ES1.log", "freq_es"), (2, "TD.log", "td")])
def test_other_reference_stops(models, reference, name, types):
    with pytest.raises(conformity.ConformityError) as error:
        run(models, reference)
    text = str(error.value)
    assert f"{name}, type {types}) is not a calculation of the optimized ground state" in text
    assert "type opt or freq" in text


@pytest.mark.parametrize("types, accepted", [(["opt", "freq"], True), (["opt", "td"], True), (["freq"], True),
                                             (["sp_es"], False), (["opt", "opt_es"], False), (["nmr"], False)])
def test_reference_types(types, accepted):
    logfile = type("LogFile", (), {"type": types, "path": "x.log"})()
    if accepted:
        conformity.check_reference_type(logfile)
    else:
        with pytest.raises(conformity.ConformityError):
            conformity.check_reference_type(logfile)


def config_without_flag(logs, solver="gaussian"):
    entries = [dict(path=path, type=types, **({"excited_state_number": 1} if any(t in ("opt_es", "freq_es", "td_es")
                                                                                for t in types) else {}))
               for path, types in logs]
    return Config(**report_config(entries, solver))


@pytest.mark.parametrize("logs, expected", [
    (LOGS, 0),                                                                    # OPT (opt) before FREQ (freq)
    ([LOGS[1], LOGS[2], LOGS[0]], 2),                                             # whatever the order: opt before freq
    ([(A + "TD.log", ["td"]), (A + "FREQ.log", ["freq"])], 1),
    ([("orca7/acetone/TD.out", ["td"]), ("orca7/acetone/FREQ.out", ["freq"]),
      ("orca7/acetone/OPT_FREQ.out", ["opt", "freq"])], 2),                       # opt and freq in one log first
])
def test_reference_chosen_when_none_is_marked(logs, expected):
    """Decision D4 (Thomas Cauchy, 20/12/2026; docs/decisions/2026-12-20-reference-roles.md): the flag is optional. Without
    it, the ground-state optimization is marked: [opt, freq], then opt, then freq; the choice is flagged as automatic."""
    cfg = config_without_flag(logs, "orca" if logs[0][0].startswith("orca") else "gaussian")
    assert [entry.reference for entry in cfg.logfiles] == [k == expected for k in range(len(logs))]
    assert cfg.reference_automatic


def test_marked_reference_is_kept(models):
    assert not config(1).reference_automatic and config(1).logfiles[1].reference


def test_automatic_reference_is_said(models, capsys):
    """The report says which log is the reference (a note): the one a user would mark, OPT.log."""
    cfg = config_without_flag(LOGS)
    with contextlib.redirect_stdout(io.StringIO()) as out:
        validated = conformity.tests(models, cfg)
    assert models[validated.ref_log_file_idx].metadata.config_idx == 0
    text = out.getvalue() + capsys.readouterr().err
    assert "no log file is marked reference: true; OPT.log (type opt) is the reference" in text
