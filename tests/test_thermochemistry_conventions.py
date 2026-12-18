"""Conventions of the thermochemistry under its table and in the JSON file (audit finding F-SCI-5, 18/12/2026).

The expected values are read in the text of the logs, not through cclib: Gaussian "Temperature ... Pressure ... Atm."
and "Rotational symmetry number"; ORCA "Pressure ... atm", "Point Group: ..., Symmetry Number: ..." and its quasi-RRHO
line. The change of standard state to 1 mol/L is checked against R T ln(R T / P) with R in its usual units, written
independently of utility_services.units.
"""
import contextlib
import gzip
import io
import math
import os
import re

import pytest

from quchemreport.data_enrichment import compute
from quchemreport.data_enrichment.thermochemistry import (compute_thermochemistry_conventions,
                                                         solution_standard_state_correction)
from quchemreport.report_generator import export_json
from quchemreport.report_generator.frequencies import thermochemistry_conventions
from quchemreport.utility_services.computed_data import init_computed_data
from quchemreport.utility_services.units import KCAL_MOL_PER_HARTREE
from tests.datafiles import DATA
from tests.helpers import read_steps

# gas constant in kcal mol-1 K-1 and in L atm mol-1 K-1 (CODATA: 8.314462618 J mol-1 K-1, 4184 J/kcal, 101.325 J/(L atm))
R_KCAL = 8.314462618 / 4184
R_L_ATM = 8.314462618 / 101.325


def text(relpath):
    with gzip.open(os.path.join(DATA, relpath + ".gz"), "rt") as fd:
        return fd.read()


def computed(relpath):
    """ComputedData of the last step of one frequency log, with the conventions."""
    program = "gaussian" if relpath.startswith("gaussian") else "orca"
    model = read_steps(relpath, program)[-1]
    model.metadata.log_file = os.path.basename(relpath)
    cd = init_computed_data(1)
    cd.metadata.log_files = [model.metadata.log_file]
    with contextlib.redirect_stdout(io.StringIO()):
        compute.extract_simple_data([model], model, cd)
        compute_thermochemistry_conventions(cd)
    return cd


def test_change_of_standard_state_to_one_molar():
    """1.89 kcal/mol at 298.15 K and 1 atm (R T ln 24.47), and its dependence on T and P."""
    for temperature, pressure in ((298.15, 1.0), (350.0, 1.0), (298.15, 2.0)):
        expected = R_KCAL * temperature * math.log(R_L_ATM * temperature / pressure)
        value = solution_standard_state_correction(temperature, pressure) * KCAL_MOL_PER_HARTREE
        assert value == pytest.approx(expected, abs=1e-6)
    assert solution_standard_state_correction(298.15, 1.0) * KCAL_MOL_PER_HARTREE == pytest.approx(1.894, abs=1e-3)
    assert solution_standard_state_correction(None, 1.0) is None
    assert solution_standard_state_correction(298.15, None) is None


def test_gaussian_harmonic_symmetry_number_from_the_log():
    relpath = "gaussian/h2co/FREQ.log"
    log = text(relpath)
    temperature, pressure = map(float, re.findall(r"Temperature\s+(\S+) Kelvin\.\s+Pressure\s+(\S+) Atm\.", log)[-1])
    sigma = int(float(re.findall(r"Rotational symmetry number\s+(\S+)", log)[-1]))
    cd = computed(relpath)
    freq = cd.comp_details.freq
    assert (freq.temperature[0], freq.pressure[0], freq.rotational_symmetry_number[0]) == (temperature, pressure, sigma) == (298.15, 1.0, 2)
    assert freq.point_group[0] == "c2v"
    assert cd.derived.thermochemistry.vibrational_entropy_model[0] == "harmonic"
    assert cd.derived.thermochemistry.solution_standard_state_correction[0] is None
    sentence = thermochemistry_conventions(cd, 0)
    assert "ideal gas at 298.15 K and 1.00 atm, rigid rotor, harmonic oscillator for every mode" in sentence
    assert "rotational symmetry number 2 (point group C2v found by the program)" in sentence
    assert sentence.endswith("frequencies not scaled.")


@pytest.mark.parametrize("relpath", ["orca7/acetone/OPT_FREQ.out", "orca6/h2co/OPT_FREQ.out"])
def test_orca_quasi_rrho_and_its_point_group(relpath):
    log = text(relpath)
    pressure = float(re.findall(r"Pressure\s+\.\.\.\s+(\S+) atm", log)[-1])
    group, sigma = re.findall(r"Point Group:\s+([^,\s]+),\s+Symmetry Number:\s+(\d+)", log)[-1]
    reference = float(re.findall(r"reference frequency of\s+(\S+) cm-1", log)[-1])
    cd = computed(relpath)
    freq = cd.comp_details.freq
    assert (freq.pressure[0], freq.rotational_symmetry_number[0], freq.point_group[0]) == (pressure, int(sigma), group.lower())
    assert freq.vibrational_entropy_reference_frequency[0] == reference == 100.0
    assert cd.derived.thermochemistry.vibrational_entropy_model[0] == "QRRHO"
    sentence = thermochemistry_conventions(cd, 0)
    assert "vibrational entropy from the quasi-RRHO model of Grimme (Chem. Eur. J. 2012, 18, 9955, reference frequency 100 cm-1)" in sentence
    assert f"rotational symmetry number {sigma} (point group {group} found by the program)" in sentence


def test_acetone_symmetry_number_is_the_one_of_the_program():
    """Acetone (C2v) was optimized slightly off its symmetry: Gaussian and ORCA found C1 and used 1. The report
    shows what the program used (the warning on the symmetry of the geometry is another change)."""
    for relpath in ("gaussian/acetone/FREQ.log", "orca7/acetone/OPT_FREQ.out"):
        cd = computed(relpath)
        assert (cd.comp_details.freq.rotational_symmetry_number[0], cd.comp_details.freq.point_group[0]) == (1, "c1")


def test_implicit_solvent_gives_the_change_to_one_molar():
    relpath = "gaussian/acetaldehyde_ethanol/OPT_FREQ.log"
    cd = computed(relpath)
    assert "ethanol" in cd.comp_details.general.solvent[0]
    correction = cd.derived.thermochemistry.solution_standard_state_correction[0]
    assert correction * KCAL_MOL_PER_HARTREE == pytest.approx(R_KCAL * 298.15 * math.log(R_L_ATM * 298.15), abs=1e-6)
    sentence = thermochemistry_conventions(cd, 0)
    assert "for a solution at 1 mol/L, add RT ln(cRT/P) = 1.89 kcal/mol (0.00302 hartree), not added here." in sentence


def test_json_has_the_conventions():
    entry = export_json.results(computed("orca7/acetone/OPT_FREQ.out"))["logs"][0]
    assert (entry["pressure_atm"], entry["rotational_symmetry_number"], entry["thermochemistry_point_group"]) == (1.0, 1, "c1")
    assert (entry["vibrational_entropy_model"], entry["vibrational_entropy_reference_frequency_cm1"]) == ("QRRHO", 100.0)
    assert entry["frequencies_scaled"] is False and entry["solution_standard_state_correction_hartree"] is None


def test_no_sentence_without_thermochemistry():
    cd = computed("gaussian/h2co/TD.log")
    assert cd.comp_details.freq.temperature[0] is None
    assert thermochemistry_conventions(cd, 0) == ""
    assert export_json.results(cd)["logs"][0]["frequencies_scaled"] is None
