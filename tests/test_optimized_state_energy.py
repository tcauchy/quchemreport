"""Energy of the optimized excited state of the opt_es / freq_es logs (review finding 1.2, 03/12/2026).

The total energy of these logs is cclib's last SCF energy: the ground state at the excited-state
geometry, E_S0(R_Sn). data_enrichment.optimized_excited_states.optimized_state_energy adds the
excitation energy of the optimized state, E_Sn(R_Sn). The expected values are read in the logs
themselves, not through cclib: the last "Total Energy, E(TD-HF/TD-KS)" (or E(CIS)) of Gaussian 09
and the last FINAL SINGLE POINT ENERGY of ORCA 6.1 (the energy of the IRoot state in a TD job).
"""
import contextlib
import gzip
import io
import os
import re
from types import SimpleNamespace

import pytest
from pylatex import Section

from quchemreport.data_enrichment import compute, optimized_excited_states
from quchemreport.report_generator import frequencies, wavefunction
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
    energy, reason = optimized_excited_states.optimized_state_energy(wavefunction.total_molecular_energy,
                                                    wavefunction.total_energy_method, et_energies, 1)
    assert reason is None
    # Gaussian prints the excitation energies in eV with 4 decimals: 1.5e-6 hartree measured
    assert energy == pytest.approx(printed_state_energy(relpath), abs=2e-6)
    # the old value, the ground state at that geometry, is 0.1 hartree away
    assert abs(wavefunction.total_molecular_energy - energy) > 0.05


def test_no_energy_without_an_scf_ground_state_or_the_state():
    assert optimized_excited_states.optimized_state_energy(-76.3, "MP2", [30000.0], 1) == (
        None, "the ground-state energy is a MP2 energy, not an SCF energy")
    assert optimized_excited_states.optimized_state_energy(-76.3, "SCF", [30000.0], 2) == (None, "the log has no excited state 2")
    assert optimized_excited_states.optimized_state_energy(-76.3, "SCF", None, 1) == (None, "the log has no excited state 1")


def thermo_text(cd, config):
    """LaTeX of the thermochemistry tables, with pylatex's escaped hyphens ({-}) put back."""
    section = Section("x")
    frequencies.render_thermo_data(section, cd, config)
    return section.dumps().replace("{-}", "-")


def freq_es_computed_data(relpath):
    """ComputedData and YAML entries of a ground-state optimization (reference) and a freq_es log of h2co."""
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
        optimized_excited_states.compute_optimized_state_energies(cd, models, config)
    return cd, config


def test_only_the_es_models_get_an_optimized_state_energy():
    cd, _ = freq_es_computed_data("gaussian/h2co/FREQ_ES1.log")
    energies = cd.results.wavefunction.optimized_state_energy
    assert energies[0] is None
    assert energies[1] == pytest.approx(printed_state_energy("gaussian/h2co/FREQ_ES1.log"), abs=2e-6)


@pytest.mark.parametrize("relpath", ["gaussian/h2co/FREQ_ES1.log", "gaussian/h2co/OPT_FREQ_ES1.log"])
def test_zero_point_sum_of_an_excited_state_is_gaussian_one(relpath):
    """Gaussian's "Sum of electronic and zero-point Energies" of a TD frequency job uses E(TD)."""
    cd, config = freq_es_computed_data(relpath)
    tex = thermo_text(cd, config)
    printed = float(re.findall(r"Sum of electronic and zero-point Energies=\s+(-?\d+\.\d+)",
                               log_text(relpath))[-1])
    assert "Sum of electronic (S1) and zero-point energies&%.5f Hartrees" % printed in tex   # -114.20571
    old = cd.results.wavefunction.total_molecular_energy[1] + cd.results.freq.zero_point_energy[1]
    assert "%.5f Hartrees" % old not in tex                            # -114.33208 before 03/12/2026


@pytest.mark.parametrize("relpath", ["orca6/h2co/FREQ_ES1.out", "orca6/h2co/OPT_FREQ_ES1.out"])
def test_zero_point_sum_of_an_excited_state_is_orca_one(relpath):
    """ORCA's thermochemistry of a TD frequency job starts from the "Electronic energy" of the
    IRoot state; it prints no sum with the zero-point energy alone."""
    cd, config = freq_es_computed_data(relpath)
    tex = thermo_text(cd, config)
    text = log_text(relpath)
    electronic = float(re.findall(r"Electronic energy\s+\.\.\.\s+(-?\d+\.\d+)", text)[-1])
    assert len(re.findall(r"Sum of electronic and zero-point energies&", tex)) == 1   # the reference
    ours = float(re.findall(r"Sum of electronic \(S1\) and zero-point energies&(-?\d+\.\d+) Hartrees", tex)[0])
    # OPT_FREQ_ES1: ORCA's "Electronic energy" is 2.6e-6 from its last FINAL SINGLE POINT ENERGY
    assert ours == pytest.approx(electronic + cd.results.freq.zero_point_energy[1], abs=1e-5)


def test_unknown_state_energy_gives_no_zero_point_sum():
    cd, config = freq_es_computed_data("gaussian/h2co/FREQ_ES1.log")
    cd.results.wavefunction.optimized_state_energy[1] = None
    tex = thermo_text(cd, config)
    # the reference (gaussian/h2co/OPT.log) has no frequencies: one table, the freq_es one
    assert tex.count("Zero-point correction") == 1
    assert "zero-point energies" not in tex


def energy_table_data(job_types, et_sym, optimized):
    """ComputedData of 3 restricted models with the HOMO and LUMO energies, for the energy table;
    the first one is the reference."""
    cd = init_computed_data(3)
    cd.metadata.log_files = ["OPT.log", "OPT_ES1.log", "OPT_ET1.log"]
    cd.metadata.ref_log_file_idx = 0
    cd.comp_details.general.job_type = job_types
    cd.molecule.multiplicity = [1, 1, 1]
    wavefunction = cd.results.wavefunction
    wavefunction.total_molecular_energy = [-114.36803, -114.35487, -114.35252]
    wavefunction.total_energy_method = ["SCF"] * 3
    wavefunction.optimized_state_energy = optimized
    wavefunction.homo_indexes = [[7]] * 3
    wavefunction.MO_energies = [[[-7.57 - k, -0.86 - k]] for k in range(3)]
    cd.derived.wavefunction.MO_analysis.MO_labels = [[["HOMO", "LUMO"]]] * 3
    cd.derived.wavefunction.MO_analysis.MO_indexes = [[[0, 1]]] * 3
    cd.results.excited_states.et_sym = et_sym
    config = SimpleNamespace(logfiles=[SimpleNamespace(excited_state_number=n) for n in (None, 1, 1)])
    return cd, config


def energy_table_text(cd, config):
    section = Section("x")
    assert wavefunction.render_energies(section, cd, config)
    return section.dumps().replace("{-}", "-")


def test_energy_table_shows_the_optimized_states():
    """Review finding 1.2 (03/12/2026): the Energy of OPT_ES1 is the ground state at the S1
    geometry; the energy of S1 there gets the column "Optimized state" and a note."""
    singlets, triplets = ["Singlet-A2"] * 5, ["Triplet-A2"] * 5
    cd, config = energy_table_data([["opt"], ["opt_es"], ["opt_es"]], [None, singlets, triplets],
                                   [None, -114.228510, -114.259920])
    tex = energy_table_text(cd, config)
    assert "Models&Calculation&Energy&Optimized state&HOMO no.&HOMO&LUMO" in tex
    assert "OPT.log&restricted&-114.36803&&8&" in tex
    assert "OPT\\_ES1.log&restricted&-114.35487&-114.22851 (S1)&8&" in tex
    assert "OPT\\_ET1.log&restricted&-114.35252&-114.25992 (T1)&8&" in tex
    assert "multicolumn{7}" in tex
    assert wavefunction.OPTIMIZED_STATE_NOTE.split(";")[0] in tex


def test_energy_table_unchanged_without_optimized_states():
    cd, config = energy_table_data([["opt"], ["sp"], ["sp"]], [None] * 3, [None] * 3)
    tex = energy_table_text(cd, config)
    assert "Models&Calculation&Energy&HOMO no.&HOMO&LUMO" in tex
    assert "Optimized state" not in tex and "multicolumn{6}" in tex
    assert "excited-state optimizations" not in tex


def test_energy_table_empty_cell_when_the_state_energy_is_unknown():
    cd, config = energy_table_data([["opt"], ["opt_es"], ["sp"]], [None, ["Singlet-A2"] * 5, None],
                                   [None, None, None])
    tex = energy_table_text(cd, config)
    assert "OPT\\_ES1.log&restricted&-114.35487&&8&" in tex
    assert "Optimized state" in tex
