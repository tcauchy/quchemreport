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

import numpy as np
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
    assert (freq.thermochemistry_frequency_scale_factor[0], freq.vibfreqs_scale_factor[0]) == (1.0, 1.0)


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
    assert (entry["thermochemistry_frequency_scale_factor"], entry["frequencies_scale_factor"]) == (1.0, 1.0)
    assert entry["solution_standard_state_correction_hartree"] is None


def test_no_sentence_without_thermochemistry():
    cd = computed("gaussian/h2co/TD.log")
    assert cd.comp_details.freq.temperature[0] is None
    assert thermochemistry_conventions(cd, 0) == ""
    entry = export_json.results(cd)["logs"][0]
    assert entry["thermochemistry_frequency_scale_factor"] is None and entry["frequencies_scale_factor"] is None


# Symmetry number of the geometry and low frequencies (commit B of F-SCI-5)

from quchemreport.data_enrichment.thermochemistry import geometry_symmetry_number
from quchemreport.report_generator.frequencies import thermochemistry_warnings


def _regular(n, radius, z):
    return [[radius * math.cos(2 * math.pi * k / n), radius * math.sin(2 * math.pi * k / n), z] for k in range(n)]


def _symmetric_molecules():
    """Ideal geometries and the symmetry numbers of their point groups (textbook values: C3v 3, D3d 6, Td 12,
    D6h 12, Oh 24, C2v 2, D-inf-h 2, C-inf-v 1)."""
    a = 1.09 / math.sqrt(3)
    yield "NH3 C3v", [[0, 0, 0.12]] + _regular(3, 0.94, -0.27), [7, 1, 1, 1], 3
    yield "CH4 Td", [[0, 0, 0], [a, a, a], [a, -a, -a], [-a, a, -a], [-a, -a, a]], [6, 1, 1, 1, 1], 12
    yield "benzene D6h", _regular(6, 1.39, 0) + _regular(6, 2.48, 0), [6] * 6 + [1] * 6, 12
    yield ("SF6 Oh", [[0, 0, 0], [1.56, 0, 0], [-1.56, 0, 0], [0, 1.56, 0], [0, -1.56, 0], [0, 0, 1.56], [0, 0, -1.56]],
           [16] + [9] * 6, 24)
    staggered = _regular(3, 1.02, 1.16)
    eclipsed_down = [[x * math.cos(math.pi / 3) - y * math.sin(math.pi / 3), x * math.sin(math.pi / 3) + y * math.cos(math.pi / 3), -z]
                     for x, y, z in staggered]
    yield "ethane D3d", [[0, 0, 0.77], [0, 0, -0.77]] + staggered + eclipsed_down, [6, 6] + [1] * 6, 6
    yield "H2O C2v", [[0, 0, 0.12], [0.76, 0, -0.47], [-0.76, 0, -0.47]], [8, 1, 1], 2
    yield "CO2 D-inf-h", [[0, 0, 0], [0, 0, 1.16], [0, 0, -1.16]], [6, 8, 8], 2
    yield "HCN C-inf-v", [[0, 0, -1.07], [0, 0, 0], [0, 0, 1.15]], [1, 6, 7], 1


@pytest.mark.parametrize("name,xyz,z,sigma", list(_symmetric_molecules()), ids=lambda v: v if isinstance(v, str) else "")
def test_symmetry_number_of_ideal_geometries(name, xyz, z, sigma):
    assert geometry_symmetry_number(sum(xyz, []), z) == sigma
    # slightly distorted (1e-3 A, as an optimization without symmetry), it keeps its symmetry number
    noise = np.random.default_rng(0).normal(scale=1e-3, size=(len(z), 3))
    assert geometry_symmetry_number((np.array(xyz) + noise).ravel(), z) == sigma


@pytest.mark.parametrize("relpath,sigma", [("gaussian/acetone/FREQ.log", 2), ("orca7/acetone/OPT_FREQ.out", 2),
                                           ("gaussian/biphenyl/OPT.log", 4), ("orca6/nh3_plan/OPT_FREQ.out", 6),
                                           ("gaussian/h2co/FREQ.log", 2), ("gaussian/camphor/OPT.log", 1),
                                           ("gaussian/hcfclbr/FREQ.log", 1), ("gaussian/hcn_ts/OPT_FREQ.log", 1)])
def test_symmetry_number_of_the_logs(relpath, sigma):
    """Acetone (C2v), twisted biphenyl (D2) and planar NH3 (D3h) were found less symmetric by the program; the others agree."""
    cd = computed(relpath)
    assert cd.derived.thermochemistry.geometry_symmetry_number[0] == sigma
    used = cd.comp_details.freq.rotational_symmetry_number[0]
    shift = cd.derived.thermochemistry.symmetry_free_energy_shift[0]
    if sigma > used:
        assert shift * KCAL_MOL_PER_HARTREE == pytest.approx(R_KCAL * 298.15 * math.log(sigma / used), abs=1e-6)
    else:
        assert shift is None


def test_acetone_warnings():
    """Gaussian acetone: sigma 1 used for a C2v geometry (G 0.41 kcal/mol too low), and the methyl torsion at 24.9 cm-1."""
    relpath = "gaussian/acetone/FREQ.log"
    frequencies = [float(f) for line in re.findall(r"Frequencies --(.*)", text(relpath)) for f in line.split()]
    low = [f for f in frequencies if 0 < f < 100]
    cd = computed(relpath)
    assert cd.derived.thermochemistry.low_frequencies[0] == pytest.approx(low) and len(low) == 1
    symmetry, frequencies_line = thermochemistry_warnings(cd, 0)
    assert symmetry.startswith("Symmetry: the geometry has the rotational symmetry number 2 (rotations within 0.05 A),"
                               " the program used 1: its entropy is too large by R ln(2/1) and its free energy too low by 0.41 kcal/mol")
    assert frequencies_line == (f"Real frequencies below 100 cm-1: {low[0]:.1f} cm-1. The harmonic entropy of such modes (torsions,"
                                " hindered rotations) is unreliable (treated as harmonic oscillators by the program).")
    entry = export_json.results(cd)["logs"][0]
    assert entry["geometry_rotational_symmetry_number"] == 2 and entry["low_frequencies_cm1"] == pytest.approx(low)


def test_no_warning_for_a_symmetric_molecule_without_low_modes():
    cd = computed("gaussian/h2co/FREQ.log")
    assert thermochemistry_warnings(cd, 0) == [] and cd.derived.thermochemistry.low_frequencies[0] == []


# Frequency scale factors applied by the program (F-SCI-5, 19/12/2026). Acetone at the geometry of the test series, frequencies
# scaled by 0.97 by Gaussian 09 (Freq=ReadIsotopes: thermochemistry only) and ORCA 7.0 (ScalFreq: frequencies and
# thermochemistry). Before, the line said "frequencies not scaled" and the JSON "frequencies_scaled": false for both.

from pylatex import Section
from quchemreport.report_generator.frequencies import render_IR_spectrum
from quchemreport.report_generator.layout import frequency_scaling
from quchemreport.report_generator.optimized_excited_states import relaxed_states_note
from quchemreport.utility_services.computed_data import RelaxedState


def test_gaussian_scales_the_thermochemistry_only():
    relpath = "gaussian/acetone/FREQ_scaled097.log"
    log = text(relpath)
    factor = float(re.findall(r"Thermochemistry will use frequencies scaled by (\S+)\.", log)[-1])
    printed = [float(f) for line in re.findall(r"Frequencies --(.*)", log) for f in line.split()]
    unscaled = [float(f) for line in re.findall(r"Frequencies --(.*)", text("gaussian/acetone/FREQ.log")) for f in line.split()]
    assert factor == 0.97 and printed == pytest.approx(unscaled, abs=0.01)   # printed frequencies not scaled
    cd = computed(relpath)
    freq = cd.comp_details.freq
    assert (freq.thermochemistry_frequency_scale_factor[0], freq.vibfreqs_scale_factor[0]) == (0.97, 1.0)
    assert thermochemistry_conventions(cd, 0).endswith(
        "; frequencies scaled by 0.97 by the program for the thermochemistry (the frequencies printed are not scaled).")
    entry = export_json.results(cd)["logs"][0]
    assert (entry["thermochemistry_frequency_scale_factor"], entry["frequencies_scale_factor"]) == (0.97, 1.0)
    section = Section("FREQUENCIES")
    render_IR_spectrum(section, cd)
    assert "scaled by" not in section.dumps()


def test_orca_scales_the_printed_frequencies_too():
    relpath = "orca7/acetone/FREQ_scaled097.out"
    log = text(relpath)
    factor = float(re.findall(r"Scaling factor for frequencies =\s+(\S+)", log)[-1])
    assert factor == 0.97
    cd = computed(relpath)
    freq = cd.comp_details.freq
    assert (freq.thermochemistry_frequency_scale_factor[0], freq.vibfreqs_scale_factor[0]) == (0.97, 0.97)
    assert thermochemistry_conventions(cd, 0).endswith(
        "; frequencies scaled by 0.97 by the program, in the thermochemistry and in the frequencies printed.")
    entry = export_json.results(cd)["logs"][0]
    assert (entry["thermochemistry_frequency_scale_factor"], entry["frequencies_scale_factor"]) == (0.97, 0.97)
    section = Section("FREQUENCIES")
    render_IR_spectrum(section, cd)
    assert "Frequencies scaled by 0.97 by the program." in section.dumps()


def test_ir_table_says_nothing_for_unscaled_frequencies():
    cd = computed("orca7/acetone/OPT_FREQ.out")
    section = Section("FREQUENCIES")
    render_IR_spectrum(section, cd)
    assert "scale" not in section.dumps().lower()


def test_wording_of_the_scale_factors():
    assert frequency_scaling(1.0, 1.0) == "frequencies not scaled"
    assert frequency_scaling(None, None) == "frequency scale factor not printed by the program"
    assert frequency_scaling(0.97, None) == "frequencies scaled by 0.97 by the program for the thermochemistry"
    assert frequency_scaling(0.97, 0.95) == ("frequencies scaled by 0.97 by the program for the thermochemistry and by 0.95 "
                                             "in the frequencies printed")


def test_zero_zero_caption_gives_the_scale_factors():
    """Unchanged text when every 0-0 energy comes from unscaled frequencies (the reports of tests/snapshots)."""
    def state(name, factors):
        return RelaxedState(state=name, log_file="OPT_ES1.log", method="TD-DFT", solvent=None, zero_zero_scale_factors=factors)
    unscaled = relaxed_states_note([state("S1", (1.0, 1.0)), state("T1", None)])
    assert "difference of the harmonic zero{-}point energies (not scaled). Stokes shift" in unscaled
    scaled = relaxed_states_note([state("S1", (0.97, 0.97)), state("T1", (0.97, None))])
    assert ("energies (frequency scale factors of the programs: S1, 0.97 for the ground state and 0.97 for S1; T1, 0.97 for "
            "the ground state and not printed for T1). Stokes shift") in scaled


# Frequency scale factors of the user (commit C of F-SCI-5)

from types import SimpleNamespace

from pylatex import Section

from quchemreport.config.config import FrequenciesInclude
from quchemreport.data_enrichment.thermochemistry import harmonic_vibrations, mean_moment_of_inertia, scaled_thermochemistry
from quchemreport.report_generator.frequencies import render_IR_spectrum, render_thermo_data


def scaled_computed(relpath, thermochemistry=None, ir=None):
    cd = computed(relpath)
    scaled_thermochemistry(cd, thermochemistry, ir)
    return cd


@pytest.mark.parametrize("relpath", ["gaussian/acetone/FREQ.log", "gaussian/camphor/OPT.log", "gaussian/biphenyl/OPT.log"])
def test_harmonic_parts_are_those_printed_by_gaussian(relpath):
    """Vibrational row of Gaussian's E (Thermal) / CV / S table (kcal/mol, cal/mol/K, 3 decimals) and the zero-point correction."""
    log = text(relpath)
    e_vib, _, s_vib = map(float, re.findall(r"Vibrational\s+(\S+)\s+(\S+)\s+(\S+)", log)[-1])
    zpe_log = float(re.findall(r"Zero-point correction=\s+(\S+)", log)[-1])
    cd = computed(relpath)
    zpe, thermal, entropy = harmonic_vibrations(cd.results.freq.vibrational_freq[0], 298.15)
    assert zpe == pytest.approx(zpe_log, abs=5e-7)
    assert (zpe + thermal) * KCAL_MOL_PER_HARTREE == pytest.approx(e_vib, abs=6e-4)
    assert entropy * KCAL_MOL_PER_HARTREE * 1000 == pytest.approx(s_vib, abs=6e-4)


@pytest.mark.parametrize("relpath", ["orca7/acetone/OPT_FREQ.out", "orca6/camphor/OPT_FREQ.out"])
def test_harmonic_parts_are_those_printed_by_orca(relpath):
    log = text(relpath)
    zpe_log = float(re.findall(r"Zero point energy\s+\.\.\.\s+(\S+) Eh", log)[-1])
    thermal_log = float(re.findall(r"Thermal vibrational correction\s+\.\.\.\s+(\S+) Eh", log)[-1])
    zpe, thermal, _ = harmonic_vibrations(computed(relpath).results.freq.vibrational_freq[0], 298.15)
    assert zpe == pytest.approx(zpe_log, abs=1e-7) and thermal == pytest.approx(thermal_log, abs=5e-7)


def test_factor_one_gives_the_values_of_the_program():
    cd = scaled_computed("gaussian/acetone/FREQ.log", 1.0, 1.0)
    th, f = cd.derived.thermochemistry, cd.results.freq
    for scaled, program in ((th.scaled_zero_point_energy, f.zero_point_energy), (th.scaled_electronic_thermal_energy, f.electronic_thermal_energy),
                            (th.scaled_enthalpy, f.enthalpy), (th.scaled_entropy, f.entropy), (th.scaled_free_energy, f.free_energy)):
        assert scaled[0] == pytest.approx(program[0], abs=1e-12)
    assert th.scaled_frequencies[0] == pytest.approx(f.vibrational_freq[0])


def test_gaussian_scaled_thermochemistry():
    """Zero-point energy proportional to the factor; lower frequencies: more entropy, lower G; G = H - TS kept."""
    cd = scaled_computed("gaussian/acetone/FREQ.log", 0.97)
    th, f = cd.derived.thermochemistry, cd.results.freq
    assert th.scaled_zero_point_energy[0] == pytest.approx(0.97 * f.zero_point_energy[0], abs=1e-6)
    assert th.scaled_entropy[0] > f.entropy[0] and th.scaled_free_energy[0] < f.free_energy[0]
    assert (th.scaled_enthalpy[0] - th.scaled_free_energy[0]) - (f.enthalpy[0] - f.free_energy[0]) == pytest.approx(
        298.15 * (th.scaled_entropy[0] - f.entropy[0]), abs=1e-10)
    assert th.scaled_frequencies[0] is None                 # no IR factor given
    sentence = thermochemistry_conventions(cd, 0)
    assert ("Third column: frequencies multiplied by 0.97, a factor given by the user (its value and source are not checked"
            " by QuChemReport)") in sentence and "Only the zero-point energy" not in sentence
    section = Section("x")
    assert render_thermo_data(section, cd, SimpleNamespace())
    assert "frequencies x 0.97 (user)" in section.dumps()


# The programs' own scaling at 0.97 (job 64666, validation/fsci5_20261218/scale/calcs), read in the text of the logs: the
# factor of the user applied to the unscaled log must give them. Gaussian prints 6 decimals (hartree) and S in cal/(mol K)
# with 3; ORCA 8 decimals. The unscaled ORCA log is a frequency job at the last geometry of OPT_FREQ.out: the frequencies of
# OPT_FREQ.out itself differ by up to 1.4 cm-1 (its SCF is 5e-5 hartree higher), which gave 5e-5 hartree.

def gaussian_thermo(relpath):
    log = text(relpath)
    def last(pattern):
        return float(re.findall(pattern, log)[-1])
    return {"zpe": last(r"Zero-point correction=\s+(\S+)"), "thermal": last(r"Sum of electronic and thermal Energies=\s+(\S+)"),
            "enthalpy": last(r"Sum of electronic and thermal Enthalpies=\s+(\S+)"),
            "free": last(r"Sum of electronic and thermal Free Energies=\s+(\S+)"),
            "entropy_cal": float(re.findall(r"^ Total\s+\S+\s+\S+\s+(\S+)\s*$", log, re.M)[-1])}   # E (Thermal), CV, S table


def orca_thermo(relpath):
    log = text(relpath)
    def last(pattern):
        return float(re.findall(pattern, log)[-1])
    return {"zpe": last(r"Zero point energy\s+\.\.\.\s+(\S+) Eh"), "thermal": last(r"Total thermal energy\s+(\S+) Eh"),
            "enthalpy": last(r"Total Enthalpy\s+\.\.\.\s+(\S+) Eh"), "ts": last(r"Final entropy term\s+\.\.\.\s+(\S+) Eh"),
            "free": last(r"Final Gibbs free energy\s+\.\.\.\s+(\S+) Eh")}


def test_gaussian_scaling_of_the_user_gives_the_scaling_of_gaussian():
    program = gaussian_thermo("gaussian/acetone/FREQ_scaled097.log")
    th = scaled_computed("gaussian/acetone/FREQ.log", 0.97).derived.thermochemistry
    assert th.scaled_zero_point_energy[0] == pytest.approx(program["zpe"], abs=6e-7)
    assert th.scaled_electronic_thermal_energy[0] == pytest.approx(program["thermal"], abs=6e-7)
    assert th.scaled_enthalpy[0] == pytest.approx(program["enthalpy"], abs=6e-7)
    assert th.scaled_free_energy[0] == pytest.approx(program["free"], abs=6e-7)
    # cclib takes the entropy of Gaussian as (H - G) / T, H and G printed with 6 decimals: T S is known within 1e-6 hartree
    # (0.002 cal/(mol K)), already at the factor 1 (74.3436 for the 74.344 printed in FREQ.log)
    assert th.scaled_entropy[0] * 298.15 == pytest.approx(program["enthalpy"] - program["free"], abs=1.5e-6)
    assert th.scaled_entropy[0] * KCAL_MOL_PER_HARTREE * 1000 == pytest.approx(program["entropy_cal"], abs=2.5e-3)


def test_orca_scaling_of_the_user_gives_the_scaling_of_orca():
    """Option 3 (19/12/2026): ZPE, energies, quasi-RRHO entropy and G within 1e-6 hartree (measured: 4e-8)."""
    program = orca_thermo("orca7/acetone/FREQ_scaled097.out")
    cd = scaled_computed("orca7/acetone/FREQ.out", 0.97)
    th = cd.derived.thermochemistry
    assert th.vibrational_entropy_model[0] == "QRRHO" and th.entropy_not_scaled[0] is None
    assert th.scaled_zero_point_energy[0] == pytest.approx(program["zpe"], abs=1e-6)
    assert th.scaled_electronic_thermal_energy[0] == pytest.approx(program["thermal"], abs=1e-6)
    assert th.scaled_enthalpy[0] == pytest.approx(program["enthalpy"], abs=1e-6)
    assert th.scaled_entropy[0] * cd.comp_details.freq.temperature[0] == pytest.approx(program["ts"], abs=1e-6)
    assert th.scaled_free_energy[0] == pytest.approx(program["free"], abs=1e-6)
    assert "the entropy with the quasi-RRHO of the program" in thermochemistry_conventions(cd, 0)


def test_mean_moment_of_inertia():
    """Two masses of 1 u at +-1 A on x: moments 0, 2, 2 u A2; in any atom order."""
    u_a2 = 1.66053906892e-27 * 1e-20
    assert mean_moment_of_inertia([1, 0, 0, -1, 0, 0], [1.0, 1.0]) == pytest.approx(4 / 3 * u_a2, rel=1e-12)
    cd = computed("orca7/acetone/FREQ.out")
    xyz, masses = np.reshape(cd.results.geometry.elements_3D_coords[0], (-1, 3)), cd.molecule.atoms_masses[0]
    assert masses[:3] == [12.011, 12.011, 15.999]
    order = [3, 1, 0, 2] + list(range(4, len(masses)))
    assert mean_moment_of_inertia(xyz[order].ravel(), [masses[k] for k in order]) == pytest.approx(
        mean_moment_of_inertia(xyz.ravel(), masses), rel=1e-12)


def test_factor_of_the_user_not_applied_to_a_log_the_program_scaled(caplog):
    """Rule (i) (19/12/2026): never a factor on top of another."""
    cd = scaled_computed("orca7/acetone/FREQ_scaled097.out", 0.97, 0.96)
    th = cd.derived.thermochemistry
    assert th.scaled_zero_point_energy[0] is th.scaled_free_energy[0] is th.scaled_frequencies[0] is None
    assert th.scale_factor_not_applied[0] == "the program already scaled its thermochemistry by 0.97"
    assert th.IR_scale_factor_not_applied[0] == "the program already scaled its printed frequencies by 0.97"
    # said once (until the presentation commit after 347eef4: "...by 0.97: the factor of the user is not applied.")
    assert thermochemistry_conventions(cd, 0).endswith(
        "Scale factor of the user (0.97) not applied: the program already scaled its thermochemistry by 0.97.")
    section = Section("x")
    assert render_IR_spectrum(section, cd)
    assert "Scale factor of the user (0.96) not applied: the program already scaled its printed frequencies by 0.97." \
        in section.dumps()
    entry = export_json.results(cd)["logs"][0]
    assert entry["scale_factor_not_applied"] == th.scale_factor_not_applied[0]
    # Gaussian scaled its thermochemistry only: the IR factor of the user applies to its unscaled printed frequencies
    cd = scaled_computed("gaussian/acetone/FREQ_scaled097.log", 0.97, 0.96)
    th = cd.derived.thermochemistry
    assert th.scaled_zero_point_energy[0] is None and th.scaled_frequencies[0] is not None
    assert th.IR_scale_factor_not_applied[0] is None


def test_factor_of_the_user_needs_the_factor_of_the_program():
    def unknown(cd):
        cd.comp_details.freq.thermochemistry_frequency_scale_factor[0] = None
        return cd
    cd = computed("gaussian/acetone/FREQ.log")
    unknown(cd)
    scaled_thermochemistry(cd, 0.97, None)
    assert cd.derived.thermochemistry.scaled_zero_point_energy[0] is None
    assert cd.derived.thermochemistry.scale_factor_not_applied[0] == (
        "the program does not print the scale factor of its thermochemistry")


def test_orca_entropy_not_recomputed_without_the_reference_frequency():
    cd = computed("orca7/acetone/FREQ.out")
    cd.comp_details.freq.vibrational_entropy_reference_frequency[0] = None
    scaled_thermochemistry(cd, 0.97, None)
    th = cd.derived.thermochemistry
    assert th.scaled_enthalpy[0] is not None and th.scaled_entropy[0] is th.scaled_free_energy[0] is None
    assert "entropy and free energy not recomputed: the reference frequency of the quasi-RRHO entropy is not printed" \
        in thermochemistry_conventions(cd, 0)


def test_ir_scale_factor_is_separate():
    cd = scaled_computed("gaussian/acetone/FREQ.log", None, 0.96)
    th, f = cd.derived.thermochemistry, cd.results.freq
    assert th.scaled_frequencies[0] == pytest.approx([0.96 * x for x in f.vibrational_freq[0]])
    assert th.scaled_zero_point_energy[0] is None and "Third column" not in thermochemistry_conventions(cd, 0)
    section = Section("x")
    assert render_IR_spectrum(section, cd)
    tex = section.dumps()
    assert r"$\times$ 0.96 (user)" in tex and "wavenumbers multiplied by 0.96, a factor given by the user" in tex
    entry = export_json.results(cd)["logs"][0]
    assert entry["ir_scale_factor_user"] == 0.96 and entry["thermochemistry_scale_factor_user"] is None


def test_scale_factor_keys():
    assert FrequenciesInclude(thermo_data=True, IR_spectrum=True).thermochemistry_scale_factor is None
    FrequenciesInclude(thermo_data=True, IR_spectrum=True, thermochemistry_scale_factor=0.97, IR_scale_factor=0.96)
    with pytest.raises(ValueError):
        FrequenciesInclude(thermo_data=True, IR_spectrum=True, IR_scale_factor=96)
