"""The basis set of every log file is compared, printed or not (audit F-SCI-1, 14/12/2026).

Until 14/12/2026 check_theory compared the basis sets printed in the logs only (gfprint, Print[P_Basis]): a log
that does not print its basis set escaped the check, and a 5D log among 6D logs passed (cclib's gbasis does not
record pure or Cartesian functions, so their printed basis sets are equal). Now (Thomas Cauchy, 14/12/2026):
number of basis functions, printed basis set, and the name of the basis set for a pair of logs of which one at
least does not print it (conformity._basis_set_differences). Probe of every log of tests/data:
validation/audits_20261206/point_basis/FINDINGS.md.
"""
from types import SimpleNamespace

import pytest

import quchemreport.quality_check_engine.conformity as conformity
from tests.test_real_calculations import _theory_check


def model(name, basis_set_name="6-31G(d)", basis_set_size=38, basis_set="printed basis"):
    general = SimpleNamespace(job_type=["sp"], basis_set_name=basis_set_name, basis_set_size=basis_set_size,
                              basis_set=basis_set)
    return SimpleNamespace(metadata=SimpleNamespace(log_file=name), comp_details=SimpleNamespace(general=general))


def differences(*models):
    return conformity._basis_set_differences(SimpleNamespace(list_data_models=list(models)))


def test_number_of_basis_functions():
    assert differences(model("a.log", basis_set_size=62), model("b.log", basis_set_size=60)) == \
        ["different numbers of basis functions"]
    # a log without the number (never seen in the probe) is not compared
    assert differences(model("a.log", basis_set_size=None), model("b.log")) == []


def test_printed_basis_sets():
    assert differences(model("a.log", basis_set="one"), model("b.log", basis_set="two")) == \
        ["different basis sets printed in the logs"]


def test_names_only_when_a_basis_set_is_not_printed():
    # both printed: the printed basis sets decide, the names may be synonyms (ORCA keeps the keyword as typed)
    assert differences(model("a.out", basis_set_name="6-31G*"), model("b.out", basis_set_name="6-31G(d)")) == []
    # one not printed: the names are compared, in lower case
    assert differences(model("a.log", basis_set_name="SVP"),
                       model("b.log", basis_set_name="6-31G(d)", basis_set=None)) == \
        ["different basis set names (a log does not print its basis set)"]
    assert differences(model("a.out", basis_set_name="def2-SVP"),
                       model("b.out", basis_set_name="Def2-SVP", basis_set=None)) == []
    # a missing name (Gaussian Gen, pseudo=read) is not compared
    assert differences(model("a.log", basis_set_name=None, basis_set=None), model("b.log")) == []


@pytest.mark.parametrize("paths, reasons", [
    # the case of the audit: B3LYP/SVP (24 functions, printed) and B3LYP/6-31G(d) (19, not printed)
    (["gaussian/h2o/H2O_OPT_basis2.log", "gaussian/dispersion/B3LYP.log"],
     ["different numbers of basis functions", "different basis set names"]),
    # 6-31G(2df) with spherical d (5D 10F, 62 functions) and with Cartesian d (6D 7F, 60): same printed basis set
    (["gaussian/mixed/OPT_6D7F.log", "gaussian/mixed/SP_5D10F.log"], ["different numbers of basis functions"]),
])
def test_real_logs_that_mix_basis_sets_stop(paths, reasons, tmp_path):
    output, stopped = _theory_check(paths, tmp_path)
    assert stopped, output[-2000:]
    for reason in reasons:
        assert reason in output


@pytest.mark.parametrize("paths", [
    # logs without the printed basis set (no pop=full gfprint / Print[P_Basis]) next to logs that print it
    ["gaussian/h2co/OPT.log", "gaussian/h2co/OPT_noMO.log", "gaussian/h2co/TD_noMO.log", "gaussian/h2co/TD.log",
     "gaussian/h2co/SPplus.log", "gaussian/h2co/SPminus.log"],
    ["gaussian/acetone/OPT.log", "gaussian/acetone/OPT_noMO.log", "gaussian/acetone/TD.log"],
    pytest.param(["orca7/acetone/OPT_FREQ.out", "orca7/acetone/OPT_FREQ_noMO.out", "orca7/acetone/TD.out"],
                 id="orca7-acetone"),
    ["gaussian/mixed/OPT_6D7F.log", "gaussian/mixed/TD_6D7F.log"],
])
def test_real_series_with_one_basis_set_pass(paths, tmp_path):
    output, stopped = _theory_check(paths, tmp_path, solver="orca" if paths[0].startswith("orca") else "gaussian")
    assert not stopped, output[-2000:]
