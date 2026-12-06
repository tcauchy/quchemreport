"""A medium that cclib does not read is unknown, not gas phase (audit point A1, 06/12/2026).

scanlog.solvent_description reads the solvation request in the input echo that cclib stores
(metadata keywords, input_file_contents) when cclib reads no solvent model. Real logs of water
(tests/data, measured in validation point_A1, job 61846): the Onsager model of Gaussian 09
(scrf=dipole, 4.3 kcal/mol from the gas phase) and openCOSMO-RS of ORCA 6.1 were reported as gas
phase before; ORCA 6.1 accepts DDCOSMO(water) but ignores it, which the log cannot tell: unknown.
The maintainer's decision: a warning and "unknown" in the report, no stop by itself.
"""
import contextlib
import io
import logging

import cclib
import pytest

from quchemreport.parser_engine.scanlog import solvation_request, solvent_description
from quchemreport.quality_check_engine import conformity
from tests.datafiles import log
from tests.helpers import read_steps

UNKNOWN_GAUSSIAN = "unknown (the input asks for scrf=(dipole,solvent=water,read), model not read)"


@pytest.mark.parametrize("route, expected", [
    ("#p B3LYP/6-31G(d) scrf=(smd,solvent=water)", "scrf=(smd,solvent=water)"),
    ("#p B3LYP/6-31G(d) SCRF", "SCRF"),                       # bare SCRF: PCM in water
    ("#p B3LYP/6-31G(d) SCRF=PCM opt", "SCRF=PCM"),
    ("#p B3LYP/6-31G(d) scrf(cpcm,solvent=toluene)", "scrf(cpcm,solvent=toluene)"),
    ("#P Geom=AllCheck Guess=TCheck SCRF=Check GenChk RB3LYP/6-31G(d) Freq", None),
    ("#p B3LYP/6-31G(d) scrf=(check) freq", None),
    ("#p B3LYP/6-31G(d) opt freq", None),
])
def test_gaussian_request_is_read_from_the_route(route, expected):
    assert solvation_request({"package": "Gaussian", "keywords": [route]}) == expected


@pytest.mark.parametrize("keywords, contents, expected", [
    (["PBE0", "def2-SVP", "CPCM(water)"], "", "CPCM(water)"),
    (["PBE0", "def2-SVP", "CPCMC(water)"], "", "CPCMC(water)"),
    (["PBE0", "def2-SVP", "SMD(water)"], "", "SMD(water)"),
    (["PBE0", "def2-SVP", "COSMORS(water)"], "", "COSMORS(water)"),
    (["XTB2", "ALPB(water)"], "", "ALPB(water)"),
    (["PBE0", "def2-SVP"], "! PBE0 def2-SVP\n%cpcm\n  epsilon 9.0\nend\n", "%cpcm block"),
    (["PBE0", "def2-SVP"], "! PBE0 def2-SVP\n%scf maxiter 200 end\n", None),
])
def test_orca_request_is_read_from_the_keywords_and_blocks(keywords, contents, expected):
    metadata = {"package": "ORCA", "keywords": keywords, "input_file_contents": contents}
    assert solvation_request(metadata) == expected


def test_a_read_model_wins_over_the_request():
    metadata = {"package": "Gaussian", "keywords": ["#p scrf=(smd,solvent=water)"],
                "solvent_model": "SMD-IEFPCM", "solvent_name": "water", "solvent_params": {"epsilon": 78.3553}}
    assert solvent_description(metadata) == ("water (SMD-IEFPCM, dielectric constant 78.36)", "SMD-IEFPCM")


@pytest.mark.parametrize("path, solver, solvent, model", [
    ("gaussian/solvent/SP_Onsager.log", "gaussian", UNKNOWN_GAUSSIAN, "unknown"),
    ("orca6/solvent/SP_DDCOSMO.out", "orca",
     "unknown (the input asks for DDCOSMO(water), model not read)", "unknown"),
    ("gaussian/solvent/SP_SMD.log", "gaussian", "water (SMD-IEFPCM, dielectric constant 78.36)", "SMD-IEFPCM"),
    ("orca6/solvent/SP_CPCM.out", "orca", "water (CPCM, dielectric constant 80.15)", "CPCM"),
    ("gaussian/dispersion/B3LYP.log", "gaussian", "none (gas phase)", None),
])
def test_medium_of_real_logs(path, solver, solvent, model):
    general = read_steps(path, solver)[0].comp_details.general
    assert (general.solvent, general.solvent_reaction_field) == (solvent, model)


def test_medium_of_an_opencosmors_log():
    # read through cclib only: the report cannot read this log (no functional found, the
    # openCOSMO-RS workflow runs its own level of theory), found with audit point A1
    with open(log("orca6/solvent/SP_COSMORS.out")) as fd:
        metadata = cclib.io.ccread(io.StringIO(fd.read()), loglevel=logging.ERROR).metadata
    assert solvent_description(metadata) == (
        "unknown (the input asks for COSMORS(water), model not read)", "unknown")


@pytest.mark.parametrize("path", ["gaussian/hcn_ts/OPT_FREQ.log", "gaussian/small/NH3_plan.log"])
def test_scrf_check_of_a_chained_step_stays_gas_phase(path):
    # Gaussian writes SCRF=Check in the route of the Freq step of "opt freq", in the gas phase too
    assert {step.comp_details.general.solvent for step in read_steps(path)} == {"none (gas phase)"}


def single_points(*paths):
    """Models of single-point logs, with the job type that the YAML file would give."""
    models = [model for path in paths for model in read_steps(path)]
    for model in models:
        model.comp_details.general.job_type = ["sp"]
    return models


def check_output(models, enabled=True):
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):   # warnings: stderr
        conformity.check_solvent(conformity.extract_data_models(models), enabled)
    return out.getvalue()


def test_unknown_medium_warns_and_does_not_stop():
    out = check_output(single_points("gaussian/solvent/SP_Onsager.log"))
    assert "Warning: the medium of" in out and UNKNOWN_GAUSSIAN in out


def test_unknown_medium_differs_from_gas_phase():
    # compared like any medium: with the check on, unknown + gas phase is a mixture and stops
    models = single_points("gaussian/solvent/SP_Onsager.log", "gaussian/dispersion/B3LYP.log")
    with pytest.raises(conformity.ConformityError, match="different media"):
        check_output(models)


def test_known_media_give_no_unknown_warning():
    assert "unknown" not in check_output(single_points("gaussian/solvent/SP_SMD.log"))
