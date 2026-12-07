"""Messages of the failed conformity tests (review step 11, Thomas Cauchy's decision of 06/12/2026).

Each test that stops the report raises ConformityError with the value of each log file and what to
change; until then they printed a bare Python list, "ERROR: <generic sentence>" and "Program will
exit.", then called sys.exit(1). The models are stand-ins with only the fields the tests read.
"""
from types import SimpleNamespace

import pytest

import quchemreport.quality_check_engine.conformity as conformity
from quchemreport.quality_check_engine.conformity import ConformityError


def model(name, job_type=("opt",), basis_set_name="6-31G(d)", basis_set_size=38):
    general = SimpleNamespace(job_type=list(job_type), basis_set_name=basis_set_name,
                              basis_set_size=basis_set_size)
    return SimpleNamespace(metadata=SimpleNamespace(log_file=name), comp_details=SimpleNamespace(general=general))


def data(models, **values):
    return SimpleNamespace(list_data_models=models, nb_files=len(models),
                           job_types=[m.comp_details.general.job_type for m in models], **values)


def message(test, *args):
    with pytest.raises(ConformityError) as error:
        test(*args)
    return str(error.value)


def test_programs():
    text = message(conformity.check_package,
                   data([model("OPT.log"), model("TD.out")], packages=["gaussian", "orca"]),
                   SimpleNamespace(program="gaussian"))
    assert "different programs:\n  OPT.log: gaussian\n  TD.out: orca\n" in text


def test_formulas():
    text = message(conformity.check_formula,
                   data([model("a.log"), model("b.log")], formulas_nocharges=["CH2O", "C2H4O"]))
    assert "not all of the same molecule" in text and "  b.log: C2H4O\n" in text


def test_level_of_theory():
    models = [model("OPT.log"), model("TD.log", ("td",), "6-311G(d)", 48)]
    text = message(conformity.check_theory,
                   data(models, functionals=["B3LYP + D3(BJ)", "B3LYP"], basis_sets=["b1", "b2"]))
    assert "  OPT.log: B3LYP + D3(BJ) / 6-31G(d) (38 basis functions)\n" in text
    assert "  TD.log: B3LYP / 6-311G(d) (48 basis functions)\n" in text


def test_level_of_theory_without_names():
    models = [model("a.log", basis_set_name=None, basis_set_size=None), model("b.log")]
    text = message(conformity.check_theory,
                   data(models, functionals=["ERROR reading functionals", "PBE0"], basis_sets=["b1", "b2"]))
    assert "  a.log: functional not found in the log / basis set name not found in the log\n" in text


def test_geometry():
    models = [model("OPT.log"), model("SP.log", ("sp",)), model("OPT_ES1.log", ("opt_es",))]
    nres = [31.30729, 31.40729, 29.75908]
    text = message(conformity.check_nuclear_repulsion, data(models, nres=nres, nres_noES=nres[:2]))
    assert "  SP.log: 31.407290\n" in text
    assert "  OPT_ES1.log: 29.759080 (optimized excited state, not compared)\n" in text


def test_charge():
    models = [model("OPT.log"), model("FREQ.log", ("freq",))]
    text = message(conformity.check_charge, data(models, charges=[0, 1], charges_noSP=[0, 1]))
    assert "  FREQ.log: charge 1, type freq\n" in text and "type: sp" in text


def test_multiplicity():
    models = [model("OPT.log"), model("FREQ.log", ("freq",))]
    text = message(conformity.check_multiplicity,
                   data(models, multiplicities=[1, 3], multiplicities_noSP=[1, 3]))
    assert "  FREQ.log: multiplicity 3, type freq\n" in text


def test_single_points_only():
    models = [model("SPplus.log", ("sp",))]
    text = message(conformity.check_charge, data(models, charges=[1], charges_noSP=[]))
    assert text.startswith("All the log files are single points")


def test_no_ground_state():
    text = message(conformity.check_ground_state_presence, data([model("TD.log", ("td",))]))
    assert "reference: true" in text


@pytest.mark.parametrize("marks, expected", [((False, False), "No log file is marked as reference"),
                                             ((True, True), "(a.log, b.log)")])
def test_reference(marks, expected):
    config = SimpleNamespace(logfiles=[SimpleNamespace(path=name, reference=mark)
                                       for name, mark in zip(["a.log", "b.log"], marks)])
    assert expected in message(conformity.select_reference_log, None, config)


def test_reference_without_data():
    text = message(conformity.reference_model_index,
                   SimpleNamespace(list_data_models=[SimpleNamespace(metadata=SimpleNamespace(config_idx=0))]), 1)
    assert "entry 2 of logfiles" in text


# Stops and warnings that no test reached (coverage of 06/12/2026, audit point E4, point 6),
# on the same stand-ins.

def test_single_points_only_in_the_multiplicity_check():
    models = [model("SPplus.log", ("sp",))]
    text = message(conformity.check_multiplicity, data(models, multiplicities=[2], multiplicities_noSP=[]))
    assert text.startswith("All the log files are single points")


def test_no_formula_read():
    text = message(conformity.check_formula, data([model("a.log")], formulas_nocharges=[]))
    assert text.startswith("No molecular formula could be read from the log files")


def test_program_of_the_yaml_differs_from_the_logs():
    """Only a warning: the logs are read with the program that wrote them."""
    import contextlib, io
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        conformity.check_package(data([model("OPT.out")], packages=["orca"]), SimpleNamespace(program="gaussian"))
    assert "the log files were computed with orca, but the YAML file says program: gaussian" in out.getvalue()


def test_basis_set_not_recognized_stops():
    """d functions named neither in the Cartesian (XX) nor in the spherical (+) way of Gaussian."""
    log_model = SimpleNamespace(metadata=SimpleNamespace(log_file="OPT.log"))
    reference = conformity.ReferenceData(charge_ref=0, multiplicity_ref=1, MO_coeff_ref=[[[1.0]]],
                                         basis_sets_ref="basis", ao_names_ref=["C1_1S", "C1_3D0"],
                                         package_ref="gaussian", data_for_discretization=log_model)
    text = message(conformity.check_basis_and_MO_coefficients, reference)
    assert "The basis set of OPT.log could not be recognized as Cartesian, spherical or mixed" in text
