"""Programs read by cclib but not tested by QuChemReport (option a of Thomas Cauchy, 08/12/2026, audit
point D1): accepted, with a warning and a mention in the computational details."""
from types import SimpleNamespace

from quchemreport.quality_check_engine import conformity
from quchemreport.report_generator.computational_details import program_label
from quchemreport.utility_services import messages


def test_label_of_tested_and_untested_programs():
    assert program_label("gaussian", "2009+D.01") == "Gaussian 09, revision D.01"
    assert program_label("orca", "6.1.0.post0") == "ORCA 6.1.0"
    assert program_label("nwchem", "7.2.2") == "nwchem 7.2.2 (not tested with QuChemReport)"
    assert program_label("gamess", None) == "GAMESS (not tested with QuChemReport)"
    assert program_label(None, None) is None


def test_untested_program_gives_a_warning(monkeypatch):
    warnings = []
    monkeypatch.setattr(messages, "warning", lambda text: warnings.append(text))
    conformity.check_package(SimpleNamespace(packages=["nwchem", "nwchem"]), SimpleNamespace(program="nwchem"))
    assert len(warnings) == 1 and "tested with Gaussian and ORCA only" in warnings[0]
    warnings.clear()
    conformity.check_package(SimpleNamespace(packages=["orca"]), SimpleNamespace(program="orca"))
    assert warnings == []
