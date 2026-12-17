"""Level of theory of a log without a functional (audit F-SCI-2, 14/12/2026).

Until 14/12/2026 every log without a functional (HF, MP2, coupled cluster) had the same label in
check_theory, so that an MP2 and a CCSD(T) log passed together, and the ionization potential or electron
affinity could be differences between two methods. Now the method that cclib reads is compared
(log_data.level_of_theory), and a log whose level of theory is not read is left out of the report
(scanlog.process_logfile; Thomas Cauchy, 14/12/2026: what matters is not to mix heterogeneous data, so
a log file alone gives a report, another log is left out, and the reference among other files stops). MP2 and RI-MP2 are not told apart (cclib names both
MP2; 8.4e-5 hartree on H2O def2-SVP with ORCA 7.0): the report shows what is read, as for RIJCOSX or the
integration grid. Probe: studies/2026-12-06-audits/point_postscf/FINDINGS.md.
"""
import os
from types import SimpleNamespace

import pytest

from quchemreport.parser_engine import scanlog
from quchemreport.utility_services.log_data import level_of_theory
from tests.test_real_calculations import _theory_check


def general(functional=None, last_theory=None, dispersion=None):
    return SimpleNamespace(functional=functional, last_theory=last_theory, dispersion=dispersion)


def test_level_of_theory():
    assert level_of_theory(general("B3LYP", "DFT", "d3bj")) == "B3LYP + D3(BJ)"
    assert level_of_theory(general("B2PLYP", "MP2")) == "B2PLYP"          # a double hybrid: its functional
    assert level_of_theory(general(None, "MP2")) == "MP2"
    assert level_of_theory(general(None, "CCSD(T)")) == "CCSD(T)"
    assert level_of_theory(general(None, "HF", "d3bj")) == "HF + D3(BJ)"
    # not read: no functional and no method, or DFT without its functional
    assert level_of_theory(general(None, None)) is None
    assert level_of_theory(general(None, "N/A")) is None
    assert level_of_theory(general(None, "DFT")) is None


@pytest.mark.parametrize("paths, solver", [
    (["gaussian/postscf/MP2.log", "gaussian/postscf/CCSD_T.log"], "gaussian"),     # passed until 14/12/2026
    (["gaussian/postscf/HF.log", "gaussian/postscf/MP2.log"], "gaussian"),
    (["orca7/postscf/HF.out", "orca7/postscf/MP2.out"], "orca"),
    (["orca7/postscf/MP2.out", "orca7/postscf/CCSD_T.out"], "orca"),
    # ions: cclib read the functional "HF" in the unrestricted logs until 17/12/2026 (E(UHF) taken for a DFT
    # energy), so that MP2 and coupled cluster ions were "HF" and passed with a Hartree-Fock reference
    (["gaussian/postscf/HF.log", "gaussian/postscf/MP2_plus.log"], "gaussian"),
    (["gaussian/postscf/HF.log", "gaussian/postscf/CCSD_T_plus.log"], "gaussian"),
    (["gaussian/postscf/MP2.log", "gaussian/postscf/HF_plus.log"], "gaussian"),
])
def test_different_methods_stop(paths, solver, tmp_path):
    output, stopped = _theory_check(paths, tmp_path, solver=solver)
    assert stopped, output[-2000:]
    assert "method without a functional" in output


@pytest.mark.parametrize("paths, solver", [
    (["gaussian/postscf/MP2.log", "gaussian/postscf/MP2.log"], "gaussian"),
    (["orca7/postscf/CCSD_T.out", "orca7/postscf/CCSD_T.out"], "orca"),
    (["orca7/postscf/MP2.out", "orca7/postscf/RI_MP2.out"], "orca"),                # both MP2 for cclib
    # the ion is unrestricted (or restricted open-shell), the neutral restricted: same method. Until 17/12/2026
    # the MP2 and CCSD(T) pairs and the ROHF ion (functional "OHF") were refused
    (["gaussian/postscf/HF.log", "gaussian/postscf/HF_plus.log"], "gaussian"),
    (["gaussian/postscf/HF.log", "gaussian/postscf/ROHF_plus.log"], "gaussian"),
    (["gaussian/postscf/MP2.log", "gaussian/postscf/MP2_plus.log"], "gaussian"),
    (["gaussian/postscf/CCSD_T.log", "gaussian/postscf/CCSD_T_plus.log"], "gaussian"),
])
def test_same_method_passes(paths, solver, tmp_path):
    output, stopped = _theory_check(paths, tmp_path, solver=solver)
    assert not stopped, output[-2000:]


def _without_level_of_theory(monkeypatch, name):
    """logfile_to_obj as usual, but the step files of <name> read with neither functional nor method (no log
    of tests/data is such: Gaussian and ORCA always give the method)."""
    read = scanlog.logfile_to_obj

    def fake(logfile):
        model = read(logfile)
        if os.path.basename(logfile).startswith(name):
            model.comp_details.general.functional = None
            model.comp_details.general.last_theory = "N/A"      # scanlog's value when cclib gives no method
        return model
    monkeypatch.setattr(scanlog, "logfile_to_obj", fake)


def test_log_without_level_of_theory_is_left_out(monkeypatch, tmp_path, caplog):
    _without_level_of_theory(monkeypatch, "SPplus")
    output, stopped = _theory_check(["gaussian/h2co/OPT.log", "gaussian/h2co/SPplus.log"], tmp_path)
    assert not stopped, output[-2000:]
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    assert any("neither the functional nor the method of 'SPplus.log' is read" in w
               and "it is left out of the report" in w for w in warnings), warnings


def test_reference_without_level_of_theory_stops(monkeypatch, tmp_path):
    # among other log files: they cannot be checked against it (Thomas Cauchy, 14/12/2026)
    _without_level_of_theory(monkeypatch, "OPT")
    with pytest.raises(scanlog.ScanlogException, match="The reference log: neither the functional"):
        _theory_check(["gaussian/h2co/OPT.log", "gaussian/h2co/SPplus.log"], tmp_path)


def test_log_file_alone_without_level_of_theory_gives_a_report(monkeypatch, tmp_path, caplog):
    # alone in the YAML file nothing is mixed: the report is made, with a warning
    _without_level_of_theory(monkeypatch, "OPT")
    output, stopped = _theory_check(["gaussian/h2co/OPT.log"], tmp_path)
    assert not stopped, output[-2000:]
    assert "Test OK" in output
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    assert any("the report is made from this log file alone" in w for w in warnings), warnings


def test_log_without_scf_energy_alone_stops(tmp_path):
    # openCOSMO-RS of ORCA 6.1: its calculations go to other files; cclib reads no energy and no method, and the
    # coordinates of the solvent (H2 for water). Its reading stopped until 14/12/2026 (F-ENG-1); a report from
    # it alone would describe H2 without any energy (Thomas Cauchy, 14/12/2026: such a log is refused)
    with pytest.raises(scanlog.ScanlogException, match="has no SCF energy"):
        _theory_check(["orca6/solvent/SP_COSMORS.out"], tmp_path, solver="orca")


def test_log_without_scf_energy_among_others_is_left_out(tmp_path, caplog):
    output, stopped = _theory_check(["orca6/solvent/SP_CPCM.out", "orca6/solvent/SP_COSMORS.out"], tmp_path,
                                    solver="orca")
    assert not stopped, output[-2000:]
    assert any("SP_COSMORS.out' has no SCF energy" in r.getMessage() and "left out of the report" in r.getMessage()
               for r in caplog.records)


def test_method_label_in_the_computational_details():
    from quchemreport.report_generator.computational_details import method_label
    assert method_label("DFT", "PBE1PBE") == "DFT"                          # every snapshot log: unchanged
    assert method_label("MP2", "B2PLYP") == "DFT (double hybrid)"          # cclib: methods DFT, MP2
    assert method_label("MP2", None) == "MP2"
    assert method_label("CCSD-T", None) == "CCSD(T)"                        # Gaussian, as cclib names it
    assert method_label("CCSD(T)", None) == "CCSD(T)"                       # ORCA
    assert method_label("HF", None) == "HF"
    assert method_label("DFT", None) == "DFT (functional not read)"
    assert method_label("N/A", None) == "not read"
