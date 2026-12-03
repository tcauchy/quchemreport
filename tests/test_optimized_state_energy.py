"""Energy of the optimized excited state of the opt_es / freq_es logs (review finding 1.2, 03/12/2026).

The total energy of these logs is cclib's last SCF energy: the ground state at the excited-state
geometry, E_S0(R_Sn). compute.optimized_state_energy adds the excitation energy of the optimized
state, E_Sn(R_Sn). The expected values are read in the logs themselves, not through cclib: the
last "Total Energy, E(TD-HF/TD-KS)" (or E(CIS)) of Gaussian 09 and the last FINAL SINGLE POINT
ENERGY of ORCA 6.1 (the energy of the IRoot state in a TD job).
"""
import contextlib
import gzip
import io
import os
import re
from types import SimpleNamespace

import pytest
from pylatex import Section

from quchemreport.data_enrichment import compute
from quchemreport.report_generator import generate_report as gr
from quchemreport.utility_services.computed_data import init_computed_data
from tests.datafiles import DATA
from tests.helpers import read_steps

ES_LOGS = ["gaussian/h2co/OPT_ES1.log", "gaussian/h2co/OPT_ET1.log", "gaussian/h2co/FREQ_ES1.log",
           "gaussian/h2co/OPT_FREQ_ES1.log", "gaussian/o2/OPT_ES1_TDA.log",
           "orca6/h2co/OPT_ES1.out", "orca6/h2co/OPT_ET1.out", "orca6/h2co/FREQ_ES1.out",
           "orca6/h2co/OPT_FREQ_ES1.out", "orca6/o2/OPT_ES1.out",
           "orca6/acetone_soc/OPT_ES1.out", "orca6/acetone_soc/OPT_ET1_SOC.out"]


def log_text(relpath):
    with gzip.open(os.path.join(DATA, relpath + ".gz"), "rt") as fd:
        return fd.read()


def printed_state_energy(relpath):
    """Energy of the optimized state printed by the program at the end of tests/data/<relpath>."""
    pattern = (r"Total Energy, E\((?:TD-HF/TD-KS|CIS)\) =\s+(-?\d+\.\d+)" if relpath.startswith("gaussian")
               else r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
    return float(re.findall(pattern, log_text(relpath))[-1])


def last_model(relpath):
    return read_steps(relpath, "gaussian" if relpath.startswith("gaussian") else "orca")[-1]


@pytest.mark.parametrize("relpath", ES_LOGS)
def test_energy_of_the_optimized_state_is_the_program_one(relpath):
    model = last_model(relpath)
    wavefunction = model.results.wavefunction
    et_energies = compute.normalize_et_energies_format(model.results.excited_states.et_energies)
    energy, reason = compute.optimized_state_energy(wavefunction.total_molecular_energy,
                                                    wavefunction.total_energy_method, et_energies, 1)
    assert reason is None
    # Gaussian prints the excitation energies in eV with 4 decimals: 1.5e-6 hartree measured
    assert energy == pytest.approx(printed_state_energy(relpath), abs=2e-6)
    # the old value, the ground state at that geometry, is 0.1 hartree away
    assert abs(wavefunction.total_molecular_energy - energy) > 0.05


def test_no_energy_without_an_scf_ground_state_or_the_state():
    assert compute.optimized_state_energy(-76.3, "MP2", [30000.0], 1) == (
        None, "the ground-state energy is a MP2 energy, not an SCF energy")
    assert compute.optimized_state_energy(-76.3, "SCF", [30000.0], 2) == (None, "the log has no excited state 2")
    assert compute.optimized_state_energy(-76.3, "SCF", None, 1) == (None, "the log has no excited state 1")


def thermo_text(cd):
    """LaTeX of the thermochemistry tables, with pylatex's escaped hyphens ({-}) put back."""
    section = Section("x")
    gr.render_thermo_data(section, cd)
    return section.dumps().replace("{-}", "-")


def freq_es_computed_data(relpath):
    """ComputedData of a ground-state optimization (reference) and a freq_es log of h2co."""
    folder, solver = os.path.dirname(relpath), "gaussian" if relpath.startswith("gaussian") else "orca"
    ref_name = "OPT.log" if solver == "gaussian" else "OPT_FREQ.out"
    models = [read_steps(f"{folder}/{ref_name}", solver)[-1], last_model(relpath)]
    models[0].comp_details.general.job_type = ["opt"]
    models[1].comp_details.general.job_type = ["freq_es"]
    for k, model in enumerate(models):
        model.metadata.config_idx = k
    config = SimpleNamespace(logfiles=[SimpleNamespace(excited_state_number=None),
                                       SimpleNamespace(excited_state_number=1)])
    cd = init_computed_data(2)
    cd.metadata.log_files = [ref_name, os.path.basename(relpath)]
    cd.metadata.ref_log_file_idx = 0
    with contextlib.redirect_stdout(io.StringIO()):
        compute.extract_simple_data(models, models[0], cd)
        compute.compute_optimized_state_energies(cd, models, config)
    return cd


def test_only_the_es_models_get_an_optimized_state_energy():
    cd = freq_es_computed_data("gaussian/h2co/FREQ_ES1.log")
    energies = cd.results.wavefunction.optimized_state_energy
    assert energies[0] is None
    assert energies[1] == pytest.approx(printed_state_energy("gaussian/h2co/FREQ_ES1.log"), abs=2e-6)


@pytest.mark.parametrize("relpath", ["gaussian/h2co/FREQ_ES1.log", "gaussian/h2co/OPT_FREQ_ES1.log"])
def test_zero_point_sum_of_an_excited_state_is_gaussian_one(relpath):
    """Gaussian's "Sum of electronic and zero-point Energies" of a TD frequency job uses E(TD)."""
    cd = freq_es_computed_data(relpath)
    tex = thermo_text(cd)
    printed = float(re.findall(r"Sum of electronic and zero-point Energies=\s+(-?\d+\.\d+)",
                               log_text(relpath))[-1])
    assert "%.5f Hartrees" % printed in tex                            # -114.20571
    old = cd.results.wavefunction.total_molecular_energy[1] + cd.results.freq.zero_point_energy[1]
    assert "%.5f Hartrees" % old not in tex                            # -114.33208 before 03/12/2026


@pytest.mark.parametrize("relpath", ["orca6/h2co/FREQ_ES1.out", "orca6/h2co/OPT_FREQ_ES1.out"])
def test_zero_point_sum_of_an_excited_state_is_orca_one(relpath):
    """ORCA's thermochemistry of a TD frequency job starts from the "Electronic energy" of the
    IRoot state; it prints no sum with the zero-point energy alone."""
    cd = freq_es_computed_data(relpath)
    tex = thermo_text(cd)
    text = log_text(relpath)
    electronic = float(re.findall(r"Electronic energy\s+\.\.\.\s+(-?\d+\.\d+)", text)[-1])
    sums = re.findall(r"Sum of electronic and zero-point energies\s*&\s*(-?\d+\.\d+) Hartrees", tex)
    assert len(sums) == 2              # the reference OPT_FREQ first, then the freq_es log
    ours = float(sums[1])
    # OPT_FREQ_ES1: ORCA's "Electronic energy" is 2.6e-6 from its last FINAL SINGLE POINT ENERGY
    assert ours == pytest.approx(electronic + cd.results.freq.zero_point_energy[1], abs=1e-5)


def test_unknown_state_energy_gives_no_zero_point_sum():
    cd = freq_es_computed_data("gaussian/h2co/FREQ_ES1.log")
    cd.results.wavefunction.optimized_state_energy[1] = None
    tex = thermo_text(cd)
    # the reference (gaussian/h2co/OPT.log) has no frequencies: one table, the freq_es one
    assert tex.count("Zero-point correction") == 1
    assert "Sum of electronic and zero-point energies" not in tex
