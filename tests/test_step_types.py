"""Types of the YAML file given step by step and checked against what each step is (scanlog.step_types; Thomas
Cauchy, 20/12/2026, validation/step_types_20261220/PLAN.md).

Until then every step of a multi-step log got the whole list of types of its entry: the Freq step that Gaussian adds
after an optimization was also an optimization (a candidate of the energy zero), and a list with sp exempted every step
of its file from the charge check. The kinds of each step (opt, freq, td) are read through cclib: the route or keywords
of the step, its frequencies, its excited states.
"""
import contextlib
import io
import shutil
import tempfile

import pytest

from quchemreport.config.config import Config
from quchemreport.parser_engine import scanlog
from quchemreport.parser_engine.scanlog import step_types
from tests.datafiles import log
from tests.helpers import report_config


def parsed(entries, solver="gaussian"):
    """Models of the YAML entries (dicts of tests.helpers.report_config), read as the program reads them."""
    config = Config(**report_config(entries, solver))
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        return scanlog.process_logfile_list(config, tmp)[1]


# The rule, on the kinds read

def test_types_follow_the_steps():
    assert step_types(["opt", "freq"], [["opt"], ["freq"]], "x.log") == [["opt"], ["freq"]]
    assert step_types(["td_es", "sp_es"], [["td"], []], "x.log") == [["td_es"], ["sp_es"]]
    # the order of the YAML file, when it fits, is kept even if another order fits too
    assert step_types(["td", "td_es"], [["td"], ["td"]], "x.log") == [["td"], ["td_es"]]


def test_one_step_gets_every_type():
    """ORCA Opt Freq is one step."""
    assert step_types(["opt", "freq"], [["opt", "freq"]], "x.out") == [["opt", "freq"]]


def test_the_only_order_that_fits_is_taken(caplog):
    assert step_types(["freq", "opt"], [["opt"], ["freq"]], "x.log") == [["opt"], ["freq"]]
    assert any("the order read is used: [opt, freq]" in r.getMessage() for r in caplog.records)


def test_several_orders_stop():
    with pytest.raises(scanlog.ScanlogException, match=r"several orders fit them, among them \[sp, sp_es, freq\] "
                                                        r"and \[sp_es, sp, freq\]"):
        step_types(["freq", "sp", "sp_es"], [[], [], ["freq"]], "x.log")


def test_repeated_types_are_ordered_without_trying_every_permutation(caplog):
    """Twelve steps, eleven single points after a frequency job, the types in another order: 12 distinct orders, one
    fits. The permutations of the list (479 001 600) were tried one by one until 21/12/2026 (Codex review of ce581b5,
    finding F2: 1.8 s for 9 steps); the search now tries each distinct type once per step."""
    types, kinds = ["sp"] * 11 + ["freq"], [["freq"]] + [[]] * 11
    assert step_types(types, kinds, "x.log") == [["freq"]] + [["sp"]] * 11
    assert any("the order read is used: [freq, sp, sp" in r.getMessage() for r in caplog.records)
    with pytest.raises(scanlog.ScanlogException, match="no order of these types fits them"):
        step_types(["sp"] * 11 + ["opt"], kinds, "x.log")


def test_types_that_fit_no_order_stop():
    with pytest.raises(scanlog.ScanlogException, match="no order of these types fits them"):
        step_types(["opt", "td"], [["opt"], ["freq"]], "x.log")


def test_another_number_of_steps_stops():
    with pytest.raises(scanlog.ScanlogException, match=r"has 2 steps \(step 1: opt; step 2: freq\) and 1 type"):
        step_types(["opt"], [["opt"], ["freq"]], "x.log")


def test_a_single_point_is_neither_an_optimization_nor_a_frequency_job():
    with pytest.raises(scanlog.ScanlogException, match=r"does not match its type \[opt, sp\]"):
        step_types(["opt", "sp"], [["opt"]], "x.log")
    with pytest.raises(scanlog.ScanlogException, match=r"does not match its type \[sp\]"):
        step_types(["sp"], [["opt", "freq"]], "x.out")


# Real logs

def test_gaussian_opt_freq_steps():
    """camphor OPT.log (opt freq in one job, Link1 added by Gaussian): step 1 the optimization, step 2 the frequencies.
    Until 20/12/2026 both were [opt, freq], and the Freq step, which prints "Optimization completed" (cclib optdone
    true), was a candidate of the energy zero (Codex review of 71405f4, finding B1)."""
    models = parsed([{"path": "gaussian/camphor/OPT.log", "type": ["opt", "freq"], "reference": True}])
    assert [m.comp_details.general.job_type for m in models] == [["opt"], ["freq"]]
    assert [m.metadata.kinds_read for m in models] == [["opt"], ["freq"]]


def test_freq_step_is_not_the_energy_zero_when_the_optimization_failed():
    """The consequence on role E: with the optimization step of camphor OPT.log marked unconverged (parsed data), the
    Freq step became the energy zero (Codex probe of 71405f4); now no optimization remains, the zero is refused."""
    from quchemreport.data_enrichment import compute, reference_roles
    models = parsed([{"path": "gaussian/camphor/OPT.log", "type": ["opt", "freq"], "reference": True},
                     {"path": "gaussian/camphor/OPT_ES1.log", "type": ["opt_es"], "excited_state_number": 1}])
    cd = compute.init_computed_data(len(models))
    cd.metadata.ref_log_file_idx = 0
    with contextlib.redirect_stdout(io.StringIO()):
        compute.extract_simple_data(models, models[0], cd)
    cd.results.geometry.OPT_DONE[0] = False
    zero, reason = reference_roles.energy_zero(cd, [m.metadata.config_idx for m in models], len(models) - 1)
    assert zero is None
    assert reason == "the optimization of the ground state did not converge (OPT.log (step 1))"


def test_opt_freq_file_keeps_its_priority_over_an_optimization_alone(tmp_path):
    """Decision D2: among equivalent ground-state energies, [opt, freq] in one file comes before opt. With the types
    given step by step, the optimization step of camphor OPT.log is typed opt; a copy of that step typed opt and put
    first in the YAML file became the energy zero by the order of the file (Codex review of ce581b5, finding F1).
    The priority is now that of the file: step 1 of OPT.log, as before 20/12/2026."""
    from quchemreport.data_enrichment import compute, reference_roles
    with contextlib.redirect_stdout(io.StringIO()):
        steps = scanlog.split_logfile(log("gaussian/camphor/OPT.log"), "gaussian", str(tmp_path))
    alone = tmp_path / "OPT_ONLY.log"
    shutil.copy(steps[0], alone)
    entries = [{"path": str(alone), "type": ["opt"]},
               {"path": "gaussian/camphor/OPT.log", "type": ["opt", "freq"]},
               {"path": "gaussian/camphor/OPT_ES1.log", "type": ["opt_es"], "excited_state_number": 1}]
    config = Config(**report_config(entries))
    assert config.reference_automatic and config.logfiles[1].reference     # Config.choose_reference: [opt, freq]
    models = parsed(entries)
    assert [m.metadata.log_file for m in models] == ["OPT_ONLY.log", "OPT.log (step 1)", "OPT.log (step 2)",
                                                     "OPT_ES1.log"]
    cd = compute.init_computed_data(len(models))
    cd.metadata.ref_log_file_idx, cd.metadata.reference_automatic = 1, True
    with contextlib.redirect_stdout(io.StringIO()):
        compute.extract_simple_data(models, models[1], cd)
    energies = cd.results.wavefunction.total_molecular_energy
    assert energies[0] == energies[1] == energies[2]                         # equivalent by construction
    assert reference_roles.energy_zero(cd, [m.metadata.config_idx for m in models], 3) == (1, None)


def test_optimization_then_cation_in_one_file():
    """tests/data/gaussian/h2co/OPT_SPplus_LINK1 (job 65744): the optimization is checked as an optimization, the cation
    is a single point. Until 20/12/2026 both steps were [opt, sp]: both escaped the charge check."""
    models = parsed([{"path": "gaussian/h2co/OPT_SPplus_LINK1.log", "type": ["opt", "sp"], "reference": True}])
    assert [m.comp_details.general.job_type for m in models] == [["opt"], ["sp"]]
    assert [(m.molecule.charge, m.molecule.multiplicity) for m in models] == [(0, 1), (1, 2)]


def test_types_in_the_wrong_order_are_put_in_the_order_read(caplog):
    models = parsed([{"path": "gaussian/h2co/OPT_SPplus_LINK1.log", "type": ["sp", "opt"], "reference": True}])
    assert [m.comp_details.general.job_type for m in models] == [["opt"], ["sp"]]
    assert any("the order read is used: [opt, sp]" in r.getMessage() for r in caplog.records)


def test_cation_single_point_declared_as_an_optimization_stops():
    """The cation single point declared [opt, sp] or [sp, freq] became the reference (Codex review of 284d68d..f3956eb,
    finding B1: acetone S1 got an adiabatic energy of -5.471 eV)."""
    for types in (["opt", "sp"], ["sp", "freq"]):
        with pytest.raises(scanlog.ScanlogException, match=r"'SPplus.log' does not match its type .* read step 1: "
                                                            r"single point"):
            parsed([{"path": "gaussian/acetone/OPT.log", "type": ["opt"], "reference": True},
                    {"path": "gaussian/acetone/SPplus.log", "type": types}])


def test_frequency_job_declared_as_an_optimization_stops():
    with pytest.raises(scanlog.ScanlogException, match=r"'FREQ.out' does not match its type \[opt\] in the YAML "
                                                        r"file: read step 1: freq"):
        parsed([{"path": "orca7/acetone/FREQ.out", "type": ["opt"]}], solver="orca")


def test_opt_freq_file_declared_with_one_type_stops():
    with pytest.raises(scanlog.ScanlogException, match=r"'OPT_FREQ.log' has 2 steps \(step 1: opt; step 2: freq\) "
                                                        r"and 1 type\(s\) \[opt\]"):
        parsed([{"path": "gaussian/hcn_ts/OPT_FREQ.log", "type": ["opt"]}])
